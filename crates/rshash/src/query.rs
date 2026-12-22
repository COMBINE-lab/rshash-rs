//! Queries: point lookup/locate (port of `lookup1..3` / `locate1..3`),
//! streaming lookup (`streaming_lookup1..3`) and streaming locate
//! (`streaming_locate1..3`).
//!
//! A query window `W` of `L` bases is present if some text window `T` lying
//! in one input sequence matches `W` or its reverse complement: exactly for
//! contiguous k-mers. For gapped k-mers, `T` must agree with `W` on the care
//! positions of the forward placement of some shape, or with `rc(W)` on those
//! of its reverse placement (the bit-reversed shape), and the placement's
//! span must lie in one sequence (see [`crate::shape`]). Near the ends of a
//! query only the placements lying within the query are used.
//!
//! Hits are anchored at the kernel: [`Hit::pos`] is the text position of the
//! first base of the kernel of the matching window (the window start for
//! contiguous k-mers).

use crate::alphabet;
use crate::core_map::Found;
use crate::index::{Level, RsHash};
use crate::minimizer::MinState;
use crate::text::TEXT_START;
use crate::word::{KmerWord, Windows, canonical};

/// Maximum number of shapes per index.
pub const MAX_SHAPES: usize = 8;

/// A located occurrence: the text window whose kernel starts at global
/// position `pos` matches the query forward (`forward`) or reverse-complemented.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Hit {
    /// Global text position of the kernel start (C++ `window_pos + overlap`).
    pub pos: u64,
    pub forward: bool,
    /// Bit `i` is set if shape `i` matches in this orientation (always 1 for
    /// contiguous k-mers). Upstream counts one position per set bit.
    pub shapes: u8,
}

/// A query window with everything derived from it.
#[derive(Clone, Copy, Debug)]
pub struct QueryKeys<W: KmerWord> {
    pub v: W,
    pub rc: W,
    pub kernel: W,
    pub kernel_rc: W,
    /// Placements lying within the query (bit `2i`: forward placement of
    /// shape `i`, bit `2i + 1`: reverse); the others must not match.
    pub active: u32,
}

impl<W: KmerWord> QueryKeys<W> {
    pub fn empty() -> Self {
        Self { v: W::ZERO, rc: W::ZERO, kernel: W::ZERO, kernel_rc: W::ZERO, active: u32::MAX }
    }
}

impl<W: KmerWord> RsHash<W> {
    #[inline(always)]
    pub fn query_keys(&self, v: W, rc: W) -> QueryKeys<W> {
        let mut q = QueryKeys::empty();
        self.fill_query_keys(v, rc, &mut q);
        q
    }

    /// Fill `q` in place (avoids re-initialising the per-shape arrays).
    #[inline(always)]
    pub fn fill_query_keys(&self, v: W, rc: W, q: &mut QueryKeys<W>) {
        let (kernel, kernel_rc) = self.kernel_of(v, rc);
        q.v = v;
        q.rc = rc;
        q.kernel = kernel;
        q.kernel_rc = kernel_rc;
        q.active = self.borders.all;
    }

    /// The last-level keys of shape `sh` for the query window: forward
    /// `pext(v, w_mask)` and reverse `pext(rc, w_mask_rev)`. Levels 1-3
    /// compare masked windows instead and never need them.
    #[inline(always)]
    fn last_keys(&self, sh: &crate::index::ShapeW<W>, q: &QueryKeys<W>) -> (W, W) {
        (q.v.pext(sh.w_mask), q.rc.pext(sh.w_mask_rev))
    }

    /// Whether a span of the text lies within one sequence.
    #[inline(always)]
    fn in_text(&self) -> impl Fn(i64, u64) -> bool + '_ {
        move |s, len| s >= TEXT_START as i64 && self.text.within_one_sequence(s as u64, len)
    }

    /// The shapes (bit `i`) with a placement in the given orientation that is
    /// active in the query window and matches the text window `win` starting
    /// at `p`. `in_seq(start, len)` tells whether a text span lies in one
    /// sequence. Contiguous k-mers: bit 0.
    #[inline(always)]
    fn shape_hits(&self, win: W, p: i64, forward: bool, q: &QueryKeys<W>, in_seq: impl Fn(i64, u64) -> bool) -> u8 {
        if self.shapes.is_empty() {
            let target = if forward { q.v } else { q.rc };
            return (win == target && in_seq(p, self.geo.window as u64)) as u8;
        }
        let mut hits = 0u8;
        let target = if forward { q.v } else { q.rc };
        for (i, sh) in self.shapes.iter().enumerate() {
            let (mask, start, len) = sh.placement(forward);
            if (q.active >> (2 * i + !forward as usize)) & 1 == 1
                && (win ^ target) & mask == W::ZERO
                && in_seq(p + start as i64, len as u64)
            {
                hits |= 1 << i;
            }
        }
        hits
    }

    /// [`Self::shape_hits`] for several shapes.
    #[inline(always)]
    fn shape_hits_multi(
        &self,
        win: W,
        p: i64,
        forward: bool,
        q: &QueryKeys<W>,
        in_seq: impl Fn(i64, u64) -> bool,
    ) -> u8 {
        // the shapes whose care bases match; the sequence bounds (a lookup in
        // the text) are only checked for those, and once for all of them if
        // the whole window lies in one sequence
        let diff = win ^ (if forward { q.v } else { q.rc });
        let mut hits = 0u8;
        for (i, sh) in self.shapes.iter().enumerate() {
            let (mask, _, _) = sh.placement(forward);
            if (q.active >> (2 * i + !forward as usize)) & 1 == 1 && diff & mask == W::ZERO {
                hits |= 1 << i;
            }
        }
        if hits == 0 || (hits & (hits - 1) != 0 && in_seq(p, self.geo.window as u64)) {
            return hits;
        }
        let mut m = hits;
        while m != 0 {
            let i = m.trailing_zeros() as usize;
            m &= m - 1;
            let (_, start, len) = self.shapes[i].placement(forward);
            if !in_seq(p + start as i64, len as u64) {
                hits &= !(1 << i);
            }
        }
        hits
    }

    /// Check a text window `win` starting at `p` against the query, in the
    /// given orientation. Returns the bounds of the sequence of the match.
    #[inline(always)]
    fn match_window(&self, win: W, p: i64, forward: bool, q: &QueryKeys<W>) -> Option<(usize, u64, u64)> {
        if self.shapes.is_empty() {
            let target = if forward { q.v } else { q.rc };
            if win == target && p >= TEXT_START as i64 {
                let p = p as u64;
                let l = self.geo.window as u64;
                if p + l <= self.text.end() {
                    let (id, s, e) = self.text.locate(p);
                    if p + l <= e {
                        return Some((id, s, e));
                    }
                }
            }
            None
        } else {
            let target = if forward { q.v } else { q.rc };
            for (i, sh) in self.shapes.iter().enumerate() {
                let (mask, start, len) = sh.placement(forward);
                if (q.active >> (2 * i + !forward as usize)) & 1 == 1 && (win ^ target) & mask == W::ZERO {
                    let s = p + start as i64;
                    let len = len as u64;
                    if s >= TEXT_START as i64 && (s as u64) + len <= self.text.end() {
                        let (id, ss, se) = self.text.locate(s as u64);
                        if s as u64 + len <= se {
                            return Some((id, ss, se));
                        }
                    }
                }
            }
            None
        }
    }

    /// Read the window whose kernel starts at `q` (if readable).
    #[inline(always)]
    fn window_at_kernel(&self, q: i64) -> Option<(W, i64)> {
        if q < TEXT_START as i64 || q as u64 + self.geo.kernel as u64 > self.text.end() {
            return None;
        }
        let p = q - self.geo.overlap as i64;
        Some((self.text.window(p as u64, self.geo.window), p))
    }

    /// Candidate kernel starts `(q, forward)` for the minimiser occurrence at
    /// `o`, in C++ check order: left fwd, left rc, [right fwd, right rc].
    #[inline(always)]
    fn candidates(&self, level: &Level, o: u64, st: &MinState) -> ([(i64, bool); 4], usize) {
        let km = (self.geo.kernel - level.mp.m) as i64;
        let o = o as i64;
        let offset = o - km; // offsets[i] = stored + 1 - span
        let mut c = [(0i64, true); 4];
        c[0] = (offset + km - st.left as i64, true);
        c[1] = (offset + st.left as i64, false);
        if st.has_tie(self.geo.kernel, level.mp.m) {
            c[2] = (offset + st.right as i64, true);
            c[3] = (offset + km - st.right as i64, false);
            (c, 4)
        } else {
            (c, 2)
        }
    }

    /// Last level membership (`lookup_last_level`).
    #[inline]
    pub(crate) fn last_contains(&self, q: &QueryKeys<W>) -> bool {
        if self.shapes.is_empty() {
            self.last[0].contains(canonical(q.v, q.rc))
        } else {
            if let Some(core) = &self.core {
                let (k, k_rc) = (q.kernel.low_u64(), q.kernel_rc.low_u64());
                match core.query(q.v, q.rc, k, k_rc, q.active, true, |_, _, _| {}) {
                    Found::Found => return true,
                    Found::Absent => return false,
                    Found::InTables => {}
                }
            }
            self.shapes.iter().enumerate().any(|(i, sh)| {
                let active = (q.active >> (2 * i)) & 3;
                let (fwd, rev) = self.last_keys(sh, q);
                if sh.canonical {
                    // both placements cover the same query bases
                    active != 0 && self.last[sh.table].contains(canonical(fwd, rev))
                } else {
                    (active & 1 != 0 && self.last[sh.table].contains(fwd))
                        || (active & 2 != 0 && self.last[sh.table + 1].contains(rev))
                }
            })
        }
    }

    /// Point lookup of one window (`lookup` for a single k-mer).
    pub fn lookup(&self, v: W) -> bool {
        debug_assert!(self.has_lookup(), "an index with a k-mer/shape threshold only supports locate");
        let v = v & self.window_mask;
        let q = self.query_keys(v, v.rc(self.geo.window));
        self.lookup_keys(&q)
    }

    pub fn lookup_keys(&self, q: &QueryKeys<W>) -> bool {
        let mut deepest = 0;
        for level in &self.levels {
            let st = min_find(&level.mp, q.kernel, q.kernel_rc);
            if let Some(rank) = level.r.contains(st.value) {
                let (s, e) = level.bucket(rank);
                return (s..e).any(|i| self.check_occurrence(level, level.offsets.get(i), &st, q));
            }
            deepest = st.value;
        }
        self.last_may_hold(deepest) && self.last_contains(q)
    }

    /// `check<level>` for one occurrence (with the sequence-boundary check).
    #[inline]
    fn check_occurrence(&self, level: &Level, o: u64, st: &MinState, q: &QueryKeys<W>) -> bool {
        let (cands, n) = self.candidates(level, o, st);
        cands[..n]
            .iter()
            .any(|&(kq, fwd)| self.window_at_kernel(kq).is_some_and(|(win, p)| self.matches(win, p, fwd, q)))
    }

    /// Like [`Self::match_window`] without computing the sequence bounds.
    #[inline(always)]
    fn matches(&self, win: W, p: i64, forward: bool, q: &QueryKeys<W>) -> bool {
        if self.shapes.is_empty() {
            let target = if forward { q.v } else { q.rc };
            win == target && p >= TEXT_START as i64 && self.text.within_one_sequence(p as u64, self.geo.window as u64)
        } else {
            self.shapes.iter().enumerate().any(|(i, sh)| {
                let (mask, start, len) = sh.placement(forward);
                let target = if forward { q.v } else { q.rc };
                let s = p + start as i64;
                (q.active >> (2 * i + !forward as usize)) & 1 == 1
                    && (win ^ target) & mask == W::ZERO
                    && s >= TEXT_START as i64
                    && self.text.within_one_sequence(s as u64, len as u64)
            })
        }
    }

    /// Count the windows of `kmers` present in the index (`lookup(vector)`).
    pub fn lookup_many(&self, kmers: &[W]) -> u64 {
        kmers.iter().map(|&v| self.lookup(v) as u64).sum()
    }

    /// All occurrences of a window (`locate` for a single k-mer).
    pub fn locate(&self, v: W, out: &mut Vec<Hit>) {
        let v = v & self.window_mask;
        let q = self.query_keys(v, v.rc(self.geo.window));
        let start = out.len();
        let mut done = false;
        let mut deepest = 0;
        // hits are distinct unless a producer says otherwise
        let mut merge = false;
        for level in &self.levels {
            let st = min_find(&level.mp, q.kernel, q.kernel_rc);
            if let Some(rank) = level.r.contains(st.value) {
                self.locate_bucket(level, rank, &st, &q, out);
                merge = st.has_tie(self.geo.kernel, level.mp.m);
                done = true;
                break;
            }
            deepest = st.value;
        }
        if !done && self.last_may_hold(deepest) {
            self.locate_last(&q, out, &mut LastScratch::default());
        }
        if merge {
            merge_hits(out, start);
        }
    }

    fn locate_bucket(&self, level: &Level, rank: usize, st: &MinState, q: &QueryKeys<W>, out: &mut Vec<Hit>) {
        let (s, e) = level.bucket(rank);
        for i in s..e {
            let (cands, n) = self.candidates(level, level.offsets.get(i), st);
            for &(kq, fwd) in &cands[..n] {
                if let Some((win, p)) = self.window_at_kernel(kq) {
                    let shapes = self.shape_hits(win, p, fwd, q, self.in_text());
                    if shapes != 0 {
                        out.push(Hit { pos: kq as u64, forward: fwd, shapes });
                    }
                }
            }
        }
    }

    /// Last-level occurrences of the active placements, merged per position
    /// and strand. No text is read with shapes: a forward or reverse table
    /// holds exactly the kernel positions where its placement matches within
    /// one sequence, and the positions of a canonical table carry the strand
    /// (see `CANON_FWD` in [`crate::index`]).
    /// The number of (position, shape) hits of the query on the last level,
    /// reading every position without storing a hit: the list of a k-mer, or
    /// the core list of a shape set. `None` if the hits have to be collected
    /// (shapes without a core map, or a core kept in the shape tables).
    #[inline(never)]
    fn count_last(&self, q: &QueryKeys<W>) -> Option<u64> {
        if self.shapes.is_empty() {
            let n = self.last[0].count_positions(canonical(q.v, q.rc));
            // a k-mer equal to its reverse complement is at each position on both strands
            return Some(if q.v == q.rc { 2 * n } else { n });
        }
        let mut n = 0;
        if let Some(core) = &self.core {
            let res = core.count(q.v, q.rc, q.kernel.low_u64(), q.kernel_rc.low_u64(), q.active, &mut n);
            if res != Found::InTables {
                return Some(n);
            }
        }
        Some(n + self.count_tables(q))
    }

    /// Counting locate in the shape tables: every position of every shape
    /// and strand is read and counted, without collecting the hits and
    /// joining the shapes of one position (a position with two matching
    /// shapes counts twice either way).
    #[inline(never)]
    fn count_tables(&self, q: &QueryKeys<W>) -> u64 {
        use crate::index::{CANON_FWD, CANON_FWD_MIN, CANON_REV, CANON_REV_MIN};
        // (table, key, canonical, key is the smaller one, ...of rc)
        let mut probes = [(0usize, W::ZERO, false, false, false); 2 * MAX_SHAPES];
        let mut np = 0;
        for (i, sh) in self.shapes.iter().enumerate() {
            let active = (q.active >> (2 * i)) & 3;
            if active == 0 {
                continue;
            }
            let (fwd, rev) = self.last_keys(sh, q);
            if sh.canonical {
                probes[np] = (sh.table, canonical(fwd, rev), true, fwd <= rev, rev <= fwd);
                np += 1;
            } else {
                if active & 1 != 0 {
                    probes[np] = (sh.table, fwd, false, false, false);
                    np += 1;
                }
                if active & 2 != 0 {
                    probes[np] = (sh.table + 1, rev, false, false, false);
                    np += 1;
                }
            }
        }
        let probes = &probes[..np];
        let mut ranges = [(0usize, 0usize); 2 * MAX_SHAPES];
        self.last_ranges(probes.iter().map(|p| (p.0, p.1)), &mut ranges);
        let mut n = 0u64;
        for (&range, &(table, _, canon, fwd_min, rev_min)) in ranges.iter().zip(probes) {
            if canon {
                // an entry is a hit per strand on which its key is the query's
                let fwd = (CANON_FWD | CANON_FWD_MIN, CANON_FWD | if fwd_min { CANON_FWD_MIN } else { 0 });
                let rev = (CANON_REV | CANON_REV_MIN, CANON_REV | if rev_min { CANON_REV_MIN } else { 0 });
                n += self.last[table].count_flagged(range, fwd, rev);
            } else {
                n += self.last[table].count_range(range);
            }
        }
        n
    }

    /// The entries of the keys `(table, key)` in the shape tables
    /// ([`LastTable::range`]), every step of the lookup taken for all keys
    /// before the next (see [`LastTable::may_hold`]).
    #[inline(always)]
    fn last_ranges(&self, keys: impl Iterator<Item = (usize, W)> + Clone, ranges: &mut [(usize, usize); 2 * MAX_SHAPES]) {
        const NONE: usize = usize::MAX;
        for (table, key) in keys.clone() {
            self.last[table].prefetch_key(key);
        }
        let mut slots = [NONE; 2 * MAX_SHAPES];
        let mut any = false;
        for (s, (table, key)) in slots.iter_mut().zip(keys.clone()) {
            if self.last[table].may_hold(key) {
                *s = 0;
                any = true;
            }
        }
        if !any {
            return;
        }
        for (s, (table, key)) in slots.iter().zip(keys.clone()) {
            if *s != NONE {
                self.last[table].prefetch_bucket(key);
            }
        }
        for (s, (table, key)) in slots.iter_mut().zip(keys.clone()) {
            if *s != NONE {
                *s = self.last[table].slot(key).unwrap_or(NONE);
            }
        }
        for (s, (table, _)) in slots.iter().zip(keys.clone()) {
            if *s != NONE {
                self.last[table].prefetch_bounds(*s);
            }
        }
        for ((s, r), (table, _)) in slots.iter().zip(ranges.iter_mut()).zip(keys) {
            if *s != NONE {
                *r = self.last[table].bounds(*s);
                self.last[table].prefetch_entries(*r);
            }
        }
    }

    fn locate_last(&self, q: &QueryKeys<W>, out: &mut Vec<Hit>, scratch: &mut LastScratch) {
        use crate::index::{CANON_FLAG_BITS, CANON_FWD, CANON_FWD_MIN, CANON_REV, CANON_REV_MIN, KMER_FLAG_BITS};
        if self.shapes.is_empty() {
            // the text k-mer is the query (forward) iff both are, or both are
            // not, the smaller of the k-mer and its reverse complement
            let entries = self.last[0].positions(canonical(q.v, q.rc));
            if q.v == q.rc {
                for x in entries {
                    let pos = x >> KMER_FLAG_BITS;
                    out.push(Hit { pos, forward: true, shapes: 1 });
                    out.push(Hit { pos, forward: false, shapes: 1 });
                }
            } else {
                let query_min = (q.v < q.rc) as u64;
                out.extend(entries.map(|x| Hit { pos: x >> KMER_FLAG_BITS, forward: x & 1 == query_min, shapes: 1 }));
            }
            return;
        }
        // the list of the core: one hit per position, already merged
        if let Some(core) = &self.core {
            let (k, k_rc) = (q.kernel.low_u64(), q.kernel_rc.low_u64());
            let found = core.query(q.v, q.rc, k, k_rc, q.active, false, |pos, forward, shapes| {
                out.push(Hit { pos, forward, shapes })
            });
            if found != Found::InTables {
                return;
            }
        }
        // every (shape, strand) appends one run of hits sorted by position
        let base = out.len();
        let scratch_unmerged = scratch.unmerged;
        let LastScratch { buf, merged, .. } = scratch;
        // The tables of the shapes are probed in stages, so that their memory
        // accesses (several cache misses per table) overlap: all keys first,
        // then all buckets, then the positions.
        // (shape, table, key, forward placement active, reverse placement active, key is the smaller one, ...of rc)
        let mut probes = [(0usize, 0usize, W::ZERO, false, false, false, false); 2 * MAX_SHAPES];
        let mut np = 0;
        for (i, sh) in self.shapes.iter().enumerate() {
            let active = (q.active >> (2 * i)) & 3;
            if active == 0 {
                continue;
            }
            let (fwd, rev) = self.last_keys(sh, q);
            if sh.canonical {
                probes[np] = (i, sh.table, canonical(fwd, rev), true, true, fwd <= rev, rev <= fwd);
                np += 1;
            } else {
                if active & 1 != 0 {
                    probes[np] = (i, sh.table, fwd, true, false, false, false);
                    np += 1;
                }
                if active & 2 != 0 {
                    probes[np] = (i, sh.table + 1, rev, false, true, false, false);
                    np += 1;
                }
            }
        }
        let probes = &probes[..np];
        let mut ranges = [(0usize, 0usize); 2 * MAX_SHAPES];
        self.last_ranges(probes.iter().map(|p| (p.1, p.2)), &mut ranges);
        let mut runs = [0usize; 2 * MAX_SHAPES + 1];
        let mut nruns = 0;
        for (&range, &(i, table, _, f, r, fwd_min, rev_min)) in ranges.iter().zip(probes) {
            let shapes = 1u8 << i;
            let entries = self.last[table].entries(range);
            if self.shapes[i].canonical {
                buf.clear();
                buf.extend(entries);
                // the query key equals an entry's key iff both are, or both
                // are not, the smaller of the key and its reverse complement
                for (forward, present, min, query_min) in
                    [(true, CANON_FWD, CANON_FWD_MIN, fwd_min), (false, CANON_REV, CANON_REV_MIN, rev_min)]
                {
                    runs[nruns] = out.len();
                    nruns += 1;
                    out.extend(
                        buf.iter().filter(|&&x| x & present != 0 && (x & min != 0) == query_min).map(|&x| Hit {
                            pos: x >> CANON_FLAG_BITS,
                            forward,
                            shapes,
                        }),
                    );
                }
            } else {
                debug_assert!(f != r);
                runs[nruns] = out.len();
                nruns += 1;
                out.extend(entries.map(|pos| Hit { pos, forward: f, shapes }));
            }
        }
        // one shape: its forward and reverse run are disjoint
        if self.shapes.len() < 2 || out.len() - base < 2 || scratch_unmerged {
            return;
        }
        // merge the runs, joining the shapes of one position and strand
        runs[nruns] = out.len();
        let mut heads = runs;
        merged.clear();
        loop {
            let mut best: Option<usize> = None;
            for r in 0..nruns {
                if heads[r] < runs[r + 1] {
                    let h = &out[heads[r]];
                    if best.is_none_or(|b| (h.pos, h.forward) < (out[heads[b]].pos, out[heads[b]].forward)) {
                        best = Some(r);
                    }
                }
            }
            let Some(r) = best else { break };
            let h = out[heads[r]];
            heads[r] += 1;
            match merged.last_mut() {
                Some(m) if m.pos == h.pos && m.forward == h.forward => m.shapes |= h.shapes,
                _ => merged.push(h),
            }
        }
        out.truncate(base);
        out.extend_from_slice(merged);
    }

    /// Map a hit to `(sequence id, offset of the kernel start within it)`.
    pub fn hit_position(&self, hit: &Hit) -> (usize, u64) {
        let (id, s, _) = self.text.locate(hit.pos);
        (id, hit.pos - s)
    }

    /// A streaming lookup engine (reusable across query sequences).
    pub fn streaming_lookup(&self) -> StreamingLookup<'_, W> {
        StreamingLookup::new(self)
    }

    /// A streaming locate engine (reusable across query sequences).
    pub fn streaming_locate(&self) -> StreamingLocate<'_, W> {
        StreamingLocate::new(self)
    }
}

const INF: u64 = u64::MAX;

/// Working space of the last-level locate, kept across windows by the
/// streaming engine.
#[derive(Default)]
struct LastScratch {
    buf: Vec<u64>,
    merged: Vec<Hit>,
    /// Leave the hits of the shape tables as they are read: one hit per
    /// shape and strand of a position instead of one with all its shapes.
    unmerged: bool,
}

/// Sort `hits[start..]` and merge the hits of one position and strand (the
/// same occurrence reached twice, or different shapes matching there).
#[inline]
fn merge_hits(hits: &mut Vec<Hit>, start: usize) {
    if hits.len() - start < 2 {
        return;
    }
    hits[start..].sort_unstable();
    let mut w = start;
    for i in start + 1..hits.len() {
        if hits[i].pos == hits[w].pos && hits[i].forward == hits[w].forward {
            hits[w].shapes |= hits[i].shapes;
        } else {
            w += 1;
            hits[w] = hits[i];
        }
    }
    hits.truncate(w + 1);
}

/// `find_minimiser` on the kernel. A kernel of at most 32 bases is handled as
/// a 64-bit word also when the window type is wider (as upstream, where
/// minimisers are always computed in a 64-bit word): the variable 128-bit
/// shifts of the generic code are several times slower.
#[inline(always)]
fn min_find<W: KmerWord>(mp: &crate::minimizer::MinimizerParams, kernel: W, kernel_rc: W) -> MinState {
    if W::BITS > 64 && mp.k <= 32 { mp.find(kernel.low_u64(), kernel_rc.low_u64()) } else { mp.find(kernel, kernel_rc) }
}

/// `update_minimiser` on the kernel (see [`min_find`]).
#[inline(always)]
fn min_update<W: KmerWord>(mp: &crate::minimizer::MinimizerParams, kernel: W, kernel_rc: W, st: &mut MinState) {
    if W::BITS > 64 && mp.k <= 32 {
        mp.update(kernel.low_u64(), kernel_rc.low_u64(), st)
    } else {
        mp.update(kernel, kernel_rc, st)
    }
}

/// Per-level state of the streaming lookup.
struct LevelCache<W: KmerWord> {
    rolling: bool,
    st: MinState,
    current: u64,
    current_neg: u64,
    /// The last minimiser found not to occur among the kernels of the last
    /// level (used on the deepest level only).
    last_neg: u64,
    n: usize,
    /// `offsets[i] = stored + 1 - span`, i.e. the first possible kernel start.
    offsets: Vec<i64>,
    /// `span` windows per occurrence, starting at `offsets[i] - O`.
    buffer: Vec<W>,
    /// Bounds of the sequence containing each occurrence (locate only,
    /// `fill_buffer2`).
    bounds: Vec<(u64, u64)>,
}

impl<W: KmerWord> LevelCache<W> {
    fn new(level: &Level) -> Self {
        let span = level.mp.span() as usize;
        let t = level.threshold as usize;
        Self {
            rolling: false,
            st: MinState::default(),
            current: INF,
            current_neg: INF,
            last_neg: INF,
            n: 0,
            offsets: vec![0; t],
            buffer: vec![W::ZERO; t * span],
            bounds: Vec::new(),
        }
    }
}

/// Streaming lookup (Algorithm 1 of the paper): consecutive windows of a
/// query first try to *extend* the previous match by one base in the text;
/// otherwise the rolling minimisers of each level are looked up, caching the
/// decoded bucket of the current minimiser and the last negative minimiser.
pub struct StreamingLookup<'a, W: KmerWord> {
    idx: &'a RsHash<W>,
    levels: Vec<LevelCache<W>>,
    /// Number of windows found by extension (`extensions`).
    pub extensions: u64,
    /// Stop scanning a query at its first positive window (`--first`,
    /// `first_hit_lookup`): a query then returns 0 or 1.
    pub first_hit: bool,
    /// The padded ranks of the current query (shapes only).
    padded: Vec<u8>,
}

/// The text window matched by the previous query window, which the next one
/// may extend (`text_pos`, `forward`, `sequence_begin/end`, `text_kmer(_rc)`).
/// Kept in locals of the query loop so it lives in registers.
#[derive(Clone, Copy, Debug)]
struct Anchor<W: KmerWord> {
    forward: bool,
    seq_id: usize,
    /// Last base of the window (forward) or first base (reverse complement).
    text_pos: u64,
    seq_start: u64,
    seq_end: u64,
    /// The matched text window (forward) or its reverse-complement orientation.
    win: W,
}

impl<'a, W: KmerWord> StreamingLookup<'a, W> {
    pub fn new(idx: &'a RsHash<W>) -> Self {
        let levels = idx.levels.iter().map(LevelCache::new).collect();
        assert!(idx.has_lookup(), "an index with a k-mer/shape threshold only supports locate");
        Self { idx, levels, extensions: 0, first_hit: false, padded: Vec::new() }
    }

    /// Number of windows of `seq` (ASCII) present in the index.
    pub fn query(&mut self, seq: &[u8]) -> u64 {
        self.query_with(seq, |_, _| {})
    }

    /// Like [`Self::query`], calling `f(i, found)` per window, where `i` is
    /// the position of the window's kernel in the query (the window index for
    /// contiguous k-mers). With shapes, the windows are those with at least
    /// one placement within the query ([`RsHash::num_windows`] of them).
    pub fn query_with(&mut self, seq: &[u8], f: impl FnMut(usize, bool)) -> u64 {
        let ranks = seq.iter().map(|&c| alphabet::rank(c));
        if self.idx.shapes.is_empty() {
            self.run::<false, _>(ranks, seq.len(), f)
        } else {
            // scan the query as if padded (`padded_query`); a flat buffer keeps
            // the query loop free of iterator state
            let b = &self.idx.borders;
            let mut padded = std::mem::take(&mut self.padded);
            padded.clear();
            padded.resize(b.pad_left as usize, 0);
            padded.extend(ranks);
            padded.resize(padded.len() + b.pad_right as usize, 0);
            let hits = self.run::<true, _>(padded.iter().copied(), seq.len(), f);
            self.padded = padded;
            hits
        }
    }

    /// The query loop, monomorphised for contiguous k-mers / shapes, over the
    /// (padded) bases of a query of `n` bases.
    #[inline(always)]
    fn run<const SHAPES: bool, I: Iterator<Item = u8>>(
        &mut self,
        mut bases: I,
        n: usize,
        mut f: impl FnMut(usize, bool),
    ) -> u64 {
        let idx = self.idx;
        let l = idx.geo.window as usize;
        let borders = &idx.borders;
        let first_hit = self.first_hit;
        if (borders.pad_left + borders.pad_right) as usize + n < l {
            return 0;
        }
        let levels = &mut self.levels[..];
        for c in levels.iter_mut() {
            c.rolling = false;
        }
        let shift = 2 * (l as u32 - 1);
        let mask = idx.window_mask;
        let mut q = QueryKeys::empty();
        let (mut v, mut rc) = (W::ZERO, W::ZERO);
        for r in bases.by_ref().take(l - 1) {
            let r = r as u64;
            v = (v >> 2) | (W::from_u64(r) << shift);
            rc = ((rc << 2) | W::from_u64(r ^ 3)) & mask;
        }
        let mut anchor: Option<Anchor<W>> = None;
        let (mut hits, mut ext) = (0u64, 0u64);
        let mut rolling_valid = true;
        // window start in query coordinates, and the kernel's offset in the window
        let mut ws = -borders.pad_left;
        let o = idx.geo.overlap as i64;
        // the new base at the top of the window: a table instead of a
        // variable shift, which is slow for 128-bit words
        let top: [W; 4] = std::array::from_fn(|b| W::from_u64(b as u64) << shift);
        for r in bases {
            let r = r as u64;
            v = (v >> 2) | top[(r & 3) as usize];
            rc = ((rc << 2) | W::from_u64(r ^ 3)) & mask;
            let wi = (ws + o) as usize;
            ws += 1;
            if SHAPES {
                q.active = borders.active(ws - 1, n);
                if q.active == 0 {
                    // no placement within the query: not a query window
                    anchor = None;
                    rolling_valid = false;
                    continue;
                }
                // extension compares masked windows (kernel only if needed)
                q.v = v;
                q.rc = rc;
            }
            let extended = match anchor.as_mut() {
                Some(a) => {
                    if SHAPES {
                        extend::<W, true>(idx, a, &q, &top)
                    } else {
                        extend_plain(idx, a, v, rc)
                    }
                }
                None => false,
            };
            let hit = if extended {
                ext += 1;
                // the rolling minimisers are recomputed after an extension
                rolling_valid = false;
                true
            } else {
                q.v = v;
                q.rc = rc;
                if SHAPES {
                    let (k, krc) = idx.kernel_of(v, rc);
                    q.kernel = k;
                    q.kernel_rc = krc;
                } else {
                    q.kernel = v;
                    q.kernel_rc = rc;
                }
                if !rolling_valid {
                    for c in levels.iter_mut() {
                        c.rolling = false;
                    }
                    rolling_valid = true;
                }
                let (hit, a) = cascade(idx, levels, &q);
                anchor = a;
                hit
            };
            hits += hit as u64;
            f(wi, hit);
            if hit && first_hit {
                break;
            }
        }
        self.extensions += ext;
        hits
    }
}

/// `extend_in_text` for contiguous k-mers: compare the one new base.
#[inline(always)]
fn extend_plain<W: KmerWord>(idx: &RsHash<W>, a: &mut Anchor<W>, v: W, rc: W) -> bool {
    let text = &idx.text;
    if a.forward {
        a.text_pos += 1;
        a.text_pos < a.seq_end && text.base(a.text_pos) == (v >> (2 * (idx.geo.window - 1))).low_u64()
    } else {
        if a.text_pos <= a.seq_start {
            return false;
        }
        a.text_pos -= 1;
        text.base(a.text_pos) == rc.low_u64() & 3
    }
}

/// `extend_in_text`: does the text continue the previous match by one base?
#[inline(always)]
fn extend<W: KmerWord, const SHAPES: bool>(idx: &RsHash<W>, a: &mut Anchor<W>, q: &QueryKeys<W>, top: &[W; 4]) -> bool {
    let text = &idx.text;
    let l = idx.geo.window;
    if !SHAPES {
        if a.forward {
            a.text_pos += 1;
            a.text_pos < a.seq_end && text.base(a.text_pos) == (q.v >> (2 * (l - 1))).low_u64()
        } else {
            if a.text_pos <= a.seq_start {
                return false;
            }
            a.text_pos -= 1;
            text.base(a.text_pos) == q.rc.low_u64() & 3
        }
    } else if a.forward {
        // as upstream: the window is extended until its end leaves the
        // sequence (a shape of it could still lie within the sequence; such
        // windows are found by a search instead)
        a.text_pos += 1;
        if a.text_pos >= a.seq_end {
            return false;
        }
        let b = text.base(a.text_pos);
        a.win = (a.win >> 2) | top[(b & 3) as usize];
        extended_match(idx, a, a.text_pos as i64 + 1 - l as i64, true, q)
    } else {
        if a.text_pos <= a.seq_start {
            return false;
        }
        a.text_pos -= 1;
        let b = text.base(a.text_pos);
        a.win = ((a.win << 2) | W::from_u64(b)) & idx.window_mask;
        extended_match(idx, a, a.text_pos as i64, false, q)
    }
}

/// Whether the shifted text window of the anchor (starting at `p`) matches
/// the query window in the anchor's orientation, with some placement that is
/// active and whose span lies in the anchor's sequence.
#[inline(always)]
fn extended_match<W: KmerWord>(idx: &RsHash<W>, a: &Anchor<W>, p: i64, forward: bool, q: &QueryKeys<W>) -> bool {
    let target = if forward { q.v } else { q.rc };
    idx.shapes.iter().enumerate().any(|(i, sh)| {
        let (mask, start, len) = sh.placement(forward);
        (q.active >> (2 * i + !forward as usize)) & 1 == 1
            && (a.win ^ target) & mask == W::ZERO
            && p + start as i64 >= a.seq_start as i64
            && p + (start + len) as i64 <= a.seq_end as i64
    })
}

/// The level cascade for a window that could not be extended. Returns
/// whether the window is present and the match to extend from (none for
/// last-level hits, as in C++). The common path (rolling update, cached
/// minimiser) is inlined into the query loop; rare paths are out of line.
#[inline(always)]
fn cascade<W: KmerWord>(idx: &RsHash<W>, levels: &mut [LevelCache<W>], q: &QueryKeys<W>) -> (bool, Option<Anchor<W>>) {
    for l in 0..levels.len() {
        let level = &idx.levels[l];
        let c = &mut levels[l];
        if c.rolling {
            min_update(&level.mp, q.kernel, q.kernel_rc, &mut c.st);
        } else {
            c.st = min_find(&level.mp, q.kernel, q.kernel_rc);
            c.rolling = true;
        }
        let v = c.st.value;
        let resolved = v == c.current || (v != c.current_neg && fetch_bucket(idx, level, c, v));
        if resolved {
            let anchor = lookup_buffer(idx, level, &levels[l], q);
            for c2 in &mut levels[l + 1..] {
                c2.rolling = false;
            }
            for c2 in &mut levels[..l] {
                c2.current_neg = c2.st.value;
            }
            return (anchor.is_some(), anchor);
        }
    }
    for c in levels.iter_mut() {
        c.current_neg = c.st.value;
    }
    (last_level_lookup(idx, levels, q), None)
}

/// The last level for a kernel whose minimisers are in no `R`. Consecutive
/// windows mostly share their minimiser, so the last one known not to occur
/// among the last level's kernels is cached.
#[inline(always)]
fn last_level_lookup<W: KmerWord>(idx: &RsHash<W>, levels: &mut [LevelCache<W>], q: &QueryKeys<W>) -> bool {
    let Some(c) = levels.last_mut() else { return last_level_contains(idx, q) };
    let v = c.st.value;
    if v == c.last_neg {
        return false;
    }
    if !idx.last_may_hold(v) {
        c.last_neg = v;
        return false;
    }
    last_level_contains(idx, q)
}

#[inline(never)]
fn last_level_contains<W: KmerWord>(idx: &RsHash<W>, q: &QueryKeys<W>) -> bool {
    idx.last_contains(q)
}

/// If minimiser `v` is kept at this level, decode its bucket into the cache.
#[inline(never)]
fn fetch_bucket<W: KmerWord>(idx: &RsHash<W>, level: &Level, c: &mut LevelCache<W>, v: u64) -> bool {
    match level.r.contains(v) {
        Some(rank) => {
            fill_buffer(idx, level, rank, c, false);
            c.current = v;
            true
        }
        None => false,
    }
}

#[allow(clippy::collapsible_if)]
/// `lookup_buffer` + `check_minimiser_pos(2)`: check the left (and, on
/// ties, right) candidates of every cached occurrence, in C++ order.
#[inline(never)]
fn lookup_buffer<W: KmerWord>(
    idx: &RsHash<W>,
    level: &Level,
    c: &LevelCache<W>,
    q: &QueryKeys<W>,
) -> Option<Anchor<W>> {
    let st = c.st;
    let span = level.mp.span() as usize;
    let km = (idx.geo.kernel - level.mp.m) as usize;
    let tie = st.has_tie(idx.geo.kernel, level.mp.m);
    // candidate buffer indices in C++ order: left fwd, left rc, right fwd, right rc
    let (j0, j1) = (span - 1 - st.left as usize, st.left as usize);
    let (j2, j3) = (st.right as usize, km - st.right as usize);
    let o_ = idx.geo.overlap as i64;
    let n = c.n;
    assert!(c.offsets.len() >= n && c.buffer.len() >= n * span);
    let found = |i: usize, j: usize, fwd: bool| -> Option<Anchor<W>> {
        // SAFETY: i < n, j < span, and the buffer holds n * span windows
        let win = unsafe { *c.buffer.get_unchecked(i * span + j) };
        let p = unsafe { *c.offsets.get_unchecked(i) } + j as i64 - o_;
        let (seq_id, s, e) = idx.match_window(win, p, fwd, q)?;
        let text_pos = if fwd { (p + idx.geo.window as i64 - 1) as u64 } else { p as u64 };
        Some(Anchor { forward: fwd, seq_id, text_pos, seq_start: s, seq_end: e, win })
    };
    if idx.shapes.is_empty() {
        // cheap equality first; the bounds check only runs on a match
        let (v, rc) = (q.v, q.rc);
        for i in 0..n {
            let b = i * span;
            // SAFETY: as above
            let w = |j: usize| unsafe { *c.buffer.get_unchecked(b + j) };
            if w(j0) == v
                && let Some(a) = found(i, j0, true)
            {
                return Some(a);
            }
            if w(j1) == rc
                && let Some(a) = found(i, j1, false)
            {
                return Some(a);
            }
            if tie {
                if w(j2) == v
                    && let Some(a) = found(i, j2, true)
                {
                    return Some(a);
                }
                if w(j3) == rc
                    && let Some(a) = found(i, j3, false)
                {
                    return Some(a);
                }
            }
        }
        None
    } else {
        for i in 0..n {
            if let Some(a) = found(i, j0, true).or_else(|| found(i, j1, false)) {
                return Some(a);
            }
            if tie && let Some(a) = found(i, j2, true).or_else(|| found(i, j3, false)) {
                return Some(a);
            }
        }
        None
    }
}

/// `fill_buffer<level>` / `fill_buffer2<level>`: decode all windows around
/// each occurrence of the bucket (and, for locate, the bounds of the sequence
/// containing the occurrence).
#[allow(clippy::explicit_counter_loop)]
fn fill_buffer<W: KmerWord>(idx: &RsHash<W>, level: &Level, rank: usize, c: &mut LevelCache<W>, with_bounds: bool) {
    let (s, e) = level.bucket(rank);
    let n = e - s;
    let span = level.mp.span() as usize;
    if c.offsets.len() < n {
        c.offsets.resize(n, 0);
        c.buffer.resize(n * span, W::ZERO);
    }
    if with_bounds {
        c.bounds.clear();
    }
    let km = (idx.geo.kernel - level.mp.m) as i64;
    let o_ = idx.geo.overlap as i64;
    let l = idx.geo.window;
    let top: [W; 4] = std::array::from_fn(|b| W::from_u64(b as u64) << (2 * (l - 1)));
    // all offsets first, so the text reads of the occurrences (one cache miss
    // each in a large text) overlap instead of following one another
    let reach = l as u64 + span as u64;
    for i in 0..n {
        let o = level.offsets.get(s + i);
        let off = o as i64 - km;
        c.offsets[i] = off;
        idx.text.prefetch((off - o_).max(0) as u64, reach);
        if with_bounds {
            let (_, bs, be) = idx.text.locate(o);
            c.bounds.push((bs, be));
        }
    }
    for i in 0..n {
        let off = c.offsets[i];
        let p0 = off - o_;
        let buf = &mut c.buffer[i * span..(i + 1) * span];
        if p0 >= 0 {
            let p0 = p0 as u64;
            let mut win: W = idx.text.window(p0, l);
            buf[0] = win;
            // the following bases, 32 at a time (as `get_word64` in C++)
            let mut next = p0 + l as u64;
            let mut bits = idx.text.word64(next);
            let mut avail = 32u32;
            for slot in buf.iter_mut().skip(1) {
                if avail == 0 {
                    bits = idx.text.word64(next);
                    avail = 32;
                }
                win = (win >> 2) | top[(bits & 3) as usize];
                *slot = win;
                bits >>= 2;
                avail -= 1;
                next += 1;
            }
        } else {
            for (j, slot) in buf.iter_mut().enumerate() {
                let p = (p0 + j as i64).max(0) as u64;
                *slot = idx.text.window(p, l);
            }
        }
    }
    c.n = n;
}

/// Windows the minimiser lookahead of [`StreamingLocate::query`] runs ahead.
const LOOKAHEAD: usize = 8;
/// Size of the minimiser set of the first level from which the lookahead is
/// used (smaller sets stay in the cache).
const PREFETCH_MIN_BITS: usize = 1 << 29;

/// The kernels and first-level minimisers of the windows up to
/// [`LOOKAHEAD`] ahead of the query loop, which takes them from here instead
/// of working them out again.
struct Lookahead<W: KmerWord, I: Iterator<Item = u8>> {
    windows: Windows<W, I>,
    st: MinState,
    rolling: bool,
    last: u64,
    /// Kernel, its reverse complement, minimiser, and whether the minimiser
    /// differs from that of the window before.
    ring: [(W, W, MinState, bool); LOOKAHEAD],
    at: usize,
}

impl<W: KmerWord, I: Iterator<Item = u8>> Lookahead<W, I> {
    fn new(windows: Windows<W, I>) -> Self {
        Self { windows, st: MinState::default(), rolling: false, last: u64::MAX, ring: [(W::ZERO, W::ZERO, MinState::default(), false); LOOKAHEAD], at: 0 }
    }

    /// The entry of the current window; the window [`LOOKAHEAD`] ahead takes
    /// its slot.
    #[inline(always)]
    fn step(&mut self, idx: &RsHash<W>) -> (W, W, MinState) {
        let level = &idx.levels[0];
        let (k0, k0rc, st0, _) = self.ring[self.at];
        if let Some((v, rc)) = self.windows.next() {
            let (k, krc) = idx.kernel_of(v, rc);
            if self.rolling {
                min_update(&level.mp, k, krc, &mut self.st);
            } else {
                self.st = min_find(&level.mp, k, krc);
                self.rolling = true;
            }
            let new = self.st.value != self.last;
            if new {
                self.last = self.st.value;
                level.r.prefetch(self.st.value);
            }
            self.ring[self.at] = (k, krc, self.st, new);
        }
        // second step for the window half way
        let half = &mut self.ring[(self.at + LOOKAHEAD / 2) % LOOKAHEAD];
        if half.3 {
            half.3 = false;
            level.r.prefetch_bucket(half.2.value);
        }
        self.at = (self.at + 1) % LOOKAHEAD;
        (k0, k0rc, st0)
    }
}

/// Streaming locate: rolling minimisers per level (no extension), reporting
/// all occurrences of every window. As in `streaming_locate`, the decoded
/// bucket of the current minimiser (windows and sequence bounds of each
/// occurrence) is cached across consecutive windows.
pub struct StreamingLocate<'a, W: KmerWord> {
    idx: &'a RsHash<W>,
    levels: Vec<LevelCache<W>>,
    hits: Vec<Hit>,
    counting: bool,
    counted: u64,
    scratch: LastScratch,
    /// The first level is large enough for the minimiser lookahead.
    large: bool,
    /// Use the lookahead for the next query.
    lookahead: bool,
    /// Windows [`Self::query_shift`] resolved by shifting the previous match.
    pub shifted: u64,
    /// Windows [`Self::query_shift`] searched in the index.
    pub searched: u64,
}

/// For every window of the text (by the global position of its kernel) and
/// both orientations: whether the window is the only place in the text where
/// any of its shapes matches a query that matches it there with all shapes.
/// A query window that matches such a text window in that orientation with
/// every shape has no other hit, so no search is needed ("shift closure":
/// see [`StreamingLocate::query_shift`]).
pub struct UniqueWindows {
    fwd: Vec<u64>,
    rev: Vec<u64>,
}

impl UniqueWindows {
    #[inline(always)]
    pub fn get(&self, forward: bool, kernel_pos: u64) -> bool {
        let v = if forward { &self.fwd } else { &self.rev };
        (v[(kernel_pos >> 6) as usize] >> (kernel_pos & 63)) & 1 == 1
    }

    /// Number of unique windows per orientation.
    pub fn count(&self) -> (u64, u64) {
        let c = |v: &Vec<u64>| v.iter().map(|w| w.count_ones() as u64).sum();
        (c(&self.fwd), c(&self.rev))
    }

    /// Bits stored (plain bit vectors).
    pub fn bit_size(&self) -> u64 {
        64 * (self.fwd.len() + self.rev.len()) as u64
    }
}

/// Where the windows of a text are unique, for shift closure
/// ([`StreamingLocate::query_shift`]).
pub trait Uniqueness {
    /// A run `[lo, hi)` of kernel positions containing `kernel_pos` and
    /// whether the windows of the run are unique in the given orientation.
    fn run(&self, forward: bool, kernel_pos: u64) -> (u64, u64, bool);
}

impl Uniqueness for UniqueWindows {
    #[inline(always)]
    fn run(&self, forward: bool, kernel_pos: u64) -> (u64, u64, bool) {
        (kernel_pos, kernel_pos + 1, self.get(forward, kernel_pos))
    }
}

/// [`UniqueWindows`] stored sparsely: the positions where runs of windows
/// that are unique on both strands start and end, Elias-Fano coded. A window
/// unique on one strand only counts as not unique (it is then searched).
/// Non-unique windows come in runs (a repeat, the ends of a sequence), so
/// there are far fewer run ends than positions. A query moves along the text
/// base by base and looks a run up only when it leaves the previous one.
pub struct UniqueRuns {
    /// Even indexes start a unique run, odd indexes end it.
    toggles: crate::ef::EliasFano<u64>,
}

impl UniqueRuns {
    /// Number of unique runs.
    pub fn num_runs(&self) -> usize {
        self.toggles.len() / 2
    }

    pub fn bit_size(&self) -> u64 {
        self.toggles.bit_size() as u64
    }
}

impl Uniqueness for UniqueRuns {
    #[inline]
    fn run(&self, _forward: bool, kernel_pos: u64) -> (u64, u64, bool) {
        match self.toggles.pred_pair(kernel_pos) {
            None => (0, self.toggles.iter().next().unwrap_or(u64::MAX), false),
            Some((i, lo, hi)) => (lo, hi.unwrap_or(u64::MAX), i % 2 == 0),
        }
    }
}

impl UniqueWindows {
    /// The sparse form ([`UniqueRuns`]).
    pub fn runs(&self) -> UniqueRuns {
        let mut toggles: Vec<u64> = Vec::new();
        let mut prev = 0u64;
        for (w, (&f, &r)) in self.fwd.iter().zip(&self.rev).enumerate() {
            let x = f & r;
            // bit i: position i differs from position i - 1
            let mut t = x ^ ((x << 1) | prev);
            prev = x >> 63;
            while t != 0 {
                toggles.push(64 * w as u64 + t.trailing_zeros() as u64);
                t &= t - 1;
            }
        }
        if prev == 1 {
            toggles.push(64 * self.fwd.len() as u64);
        }
        let universe = 64 * self.fwd.len() as u128 + 1;
        UniqueRuns { toggles: crate::ef::EliasFano::new(&toggles, universe) }
    }
}

impl<W: KmerWord> RsHash<W> {
    /// Compute [`UniqueWindows`] by locating every window of the text and of
    /// its reverse complement in the index itself.
    pub fn unique_windows(&self, threads: usize) -> UniqueWindows
    where
        Self: Sync,
    {
        use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
        let text = &self.text;
        let words = (text.end() as usize >> 6) + 1;
        let fwd: Vec<AtomicU64> = (0..words).map(|_| AtomicU64::new(0)).collect();
        let rev: Vec<AtomicU64> = (0..words).map(|_| AtomicU64::new(0)).collect();
        let next = AtomicUsize::new(0);
        let full: u8 = if self.shapes.is_empty() { 1 } else { ((1u32 << self.shapes.len()) - 1) as u8 };
        let o = self.geo.overlap as i64;
        let n_seq = text.num_sequences();
        std::thread::scope(|sc| {
            for _ in 0..threads.max(1) {
                sc.spawn(|| {
                    let mut eng = self.streaming_locate();
                    let mut seq: Vec<u8> = Vec::new();
                    loop {
                        let start = next.fetch_add(256, Ordering::Relaxed);
                        if start >= n_seq {
                            break;
                        }
                        for u in start..(start + 256).min(n_seq) {
                            let (s, e) = text.sequence_bounds(u);
                            let ranks = text.ranks(s, e);
                            let n = ranks.len();
                            for forward in [true, false] {
                                seq.clear();
                                if forward {
                                    seq.extend(ranks.iter().map(|&b| b"ACGT"[b as usize]));
                                } else {
                                    seq.extend(ranks.iter().rev().map(|&b| b"ACGT"[(b ^ 3) as usize]));
                                }
                                let bits = if forward { &fwd } else { &rev };
                                eng.query(&seq, |kp, hits| {
                                    if hits.len() != 1 {
                                        return;
                                    }
                                    let h = &hits[0];
                                    // every placement of the window must have been searched
                                    if h.forward == forward
                                        && h.shapes == full
                                        && self.borders.active(kp as i64 - o, n) == self.borders.all
                                    {
                                        debug_assert!(h.pos >= s && h.pos < e);
                                        bits[(h.pos >> 6) as usize].fetch_or(1 << (h.pos & 63), Ordering::Relaxed);
                                    }
                                });
                            }
                        }
                    }
                });
            }
        });
        let plain = |v: Vec<AtomicU64>| v.into_iter().map(|a| a.into_inner()).collect();
        UniqueWindows { fwd: plain(fwd), rev: plain(rev) }
    }
}

impl<'a, W: KmerWord> StreamingLocate<'a, W> {
    pub fn new(idx: &'a RsHash<W>) -> Self {
        Self {
            idx,
            levels: idx.levels.iter().map(LevelCache::new).collect(),
            hits: Vec::new(),
            counting: false,
            counted: 0,
            scratch: LastScratch::default(),
            large: idx.levels.first().is_some_and(|l| l.r.bit_size() > PREFETCH_MIN_BITS),
            lookahead: false,
            shifted: 0,
            searched: 0,
        }
    }

    /// Locate every window of `seq` (ASCII); `f(i, hits)` is called for each
    /// window, where `i` is the position of the window's kernel in the query
    /// (see [`StreamingLookup::query_with`]). Returns the number of windows
    /// with at least one hit.
    ///
    /// With [`Self::set_counting`], last-level hits (k-mer lists, core lists) are counted
    /// (see [`Self::take_counted`]) instead of being passed to `f`.
    pub fn query(&mut self, seq: &[u8], f: impl FnMut(usize, &[Hit])) -> u64 {
        // The lookahead pays when windows are found (a chain of dependent
        // cache misses each); the misses of absent minimisers overlap by
        // themselves. So it follows the previous query. Its loop is a copy
        // of its own, which leaves the plain loop as it is.
        if self.large {
            return self.query_large(seq, f);
        }
        self.query_loop::<false>(seq, f)
    }

    /// [`Self::query`] on a large index, out of line (with it inline, the
    /// plain loop of small indexes is 4% slower, measured).
    #[inline(never)]
    fn query_large(&mut self, seq: &[u8], f: impl FnMut(usize, &[Hit])) -> u64 {
        let found = if self.lookahead { self.query_loop::<true>(seq, f) } else { self.query_loop::<false>(seq, f) };
        self.lookahead = found * 4 > self.idx.num_windows(seq.len());
        found
    }

    #[inline(always)]
    fn query_loop<const AHEAD: bool>(&mut self, seq: &[u8], mut f: impl FnMut(usize, &[Hit])) -> u64 {
        let idx = self.idx;
        let counting = self.counting;
        for c in &mut self.levels {
            c.rolling = false;
        }
        let mut found = 0u64;
        let borders = &idx.borders;
        let pad = |n: i64| std::iter::repeat_n(0u8, n as usize);
        let bases = pad(borders.pad_left).chain(seq.iter().map(|&c| alphabet::rank(c))).chain(pad(borders.pad_right));
        // In a large index every new minimiser costs a chain of cache misses
        // (its set, its bucket, the offsets, the text). The minimisers of
        // the first level are therefore worked out some windows ahead and
        // their place in the set is prefetched in two steps.
        let mut ahead = AHEAD.then(|| Lookahead::new(Windows::<W, _>::new(bases.clone(), idx.geo.window)));
        if let Some(a) = ahead.as_mut() {
            for _ in 0..LOOKAHEAD {
                a.step(idx);
            }
        }
        let windows = Windows::<W, _>::new(bases, idx.geo.window);
        let o = idx.geo.overlap as i64;
        let mut q = QueryKeys::empty();
        for (wi, (v, rc)) in windows.enumerate() {
            let pre = ahead.as_mut().map(|a| a.step(idx));
            let ws = wi as i64 - borders.pad_left;
            let active = borders.active(ws, seq.len());
            if active == 0 {
                for c in &mut self.levels {
                    c.rolling = false;
                }
                continue;
            }
            let wi = (ws + o) as usize;
            match pre {
                Some((k, krc, _)) => {
                    q.v = v;
                    q.rc = rc;
                    q.kernel = k;
                    q.kernel_rc = krc;
                }
                None => idx.fill_query_keys(v, rc, &mut q),
            }
            q.active = active;
            self.hits.clear();
            let mut resolved = false;
            // hits are distinct unless a producer says otherwise
            let mut merge = false;
            for l in 0..self.levels.len() {
                let level = &idx.levels[l];
                let c = &mut self.levels[l];
                if let (0, Some((_, _, st))) = (l, pre) {
                    c.st = st;
                } else if c.rolling {
                    min_update(&level.mp, q.kernel, q.kernel_rc, &mut c.st);
                } else {
                    c.st = min_find(&level.mp, q.kernel, q.kernel_rc);
                    c.rolling = true;
                }
                let val = c.st.value;
                let hit_level = if val == c.current {
                    true
                } else if val != c.current_neg {
                    match level.r.contains(val) {
                        Some(rank) => {
                            fill_buffer(idx, level, rank, c, false);
                            c.current = val;
                            true
                        }
                        None => false,
                    }
                } else {
                    false
                };
                if hit_level {
                    merge = Self::locate_buffer(idx, level, c, &q, &mut self.hits);
                    for c2 in &mut self.levels[l + 1..] {
                        c2.rolling = false;
                    }
                    for c2 in &mut self.levels[..l] {
                        c2.current_neg = c2.st.value;
                    }
                    resolved = true;
                    break;
                }
            }
            if !resolved {
                for c in &mut self.levels {
                    c.current_neg = c.st.value;
                }
                if self.levels.last().is_none_or(|c| idx.last_may_hold(c.st.value)) {
                    if counting && let Some(n) = idx.count_last(&q) {
                        self.counted += n;
                        found += (n > 0) as u64;
                        continue;
                    }
                    idx.locate_last(&q, &mut self.hits, &mut self.scratch);
                }
            }
            if merge {
                merge_hits(&mut self.hits, 0);
            }
            found += !self.hits.is_empty() as u64;
            f(wi, &self.hits);
        }
        found
    }

    /// The level cascade and last level for one window (as in [`Self::query`]),
    /// into `self.hits`.
    #[inline(never)]
    fn search(&mut self, q: &QueryKeys<W>) {
        let idx = self.idx;
        self.hits.clear();
        let mut resolved = false;
        let mut merge = false;
        for l in 0..self.levels.len() {
            let level = &idx.levels[l];
            let c = &mut self.levels[l];
            if c.rolling {
                min_update(&level.mp, q.kernel, q.kernel_rc, &mut c.st);
            } else {
                c.st = min_find(&level.mp, q.kernel, q.kernel_rc);
                c.rolling = true;
            }
            let val = c.st.value;
            let hit_level = if val == c.current {
                true
            } else if val != c.current_neg {
                match level.r.contains(val) {
                    Some(rank) => {
                        fill_buffer(idx, level, rank, c, false);
                        c.current = val;
                        true
                    }
                    None => false,
                }
            } else {
                false
            };
            if hit_level {
                merge = Self::locate_buffer(idx, level, c, q, &mut self.hits);
                for c2 in &mut self.levels[l + 1..] {
                    c2.rolling = false;
                }
                for c2 in &mut self.levels[..l] {
                    c2.current_neg = c2.st.value;
                }
                resolved = true;
                break;
            }
        }
        if !resolved {
            for c in &mut self.levels {
                c.current_neg = c.st.value;
            }
            if self.levels.last().is_none_or(|c| idx.last_may_hold(c.st.value)) {
                idx.locate_last(q, &mut self.hits, &mut self.scratch);
            }
        }
        if merge {
            merge_hits(&mut self.hits, 0);
        }
    }

    /// [`Self::query`] with shift closure. The match of the previous window,
    /// shifted by one base, is compared with the query window first. If it
    /// matches with every shape and the text window there is unique
    /// ([`UniqueWindows`]), it is the only hit and the index is not searched.
    /// Otherwise the window is searched as usual; the shifted position is
    /// kept through mismatches (a later window may match there again, with
    /// the mismatch under "don't care" bases or behind it).
    pub fn query_shift(&mut self, seq: &[u8], uniq: &impl Uniqueness, mut f: impl FnMut(usize, &[Hit])) -> u64 {
        let idx = self.idx;
        for c in &mut self.levels {
            c.rolling = false;
        }
        let mut rolling_valid = true;
        let mut found = 0u64;
        let borders = &idx.borders;
        let pad = |n: i64| std::iter::repeat_n(0u8, n as usize);
        let bases = pad(borders.pad_left).chain(seq.iter().map(|&c| alphabet::rank(c))).chain(pad(borders.pad_right));
        let windows = Windows::<W, _>::new(bases, idx.geo.window);
        let o = idx.geo.overlap as i64;
        let l = idx.geo.window;
        let n_shapes = idx.shapes.len();
        let text_end = idx.text.end() as i64;
        // care bases of all placements, of both orientations, in the frame of
        // the reverse ([0]) and of the forward ([1]) text window
        let cover = {
            let flip = |m: W| {
                let mut r = W::ZERO;
                for i in 0..l {
                    r = (r << 2) | ((m >> (2 * i)) & W::from_u64(3));
                }
                r
            };
            let (mut mf, mut mr) = (W::ZERO, W::ZERO);
            for sh in &idx.shapes {
                mf = mf | sh.placement(true).0;
                mr = mr | sh.placement(false).0;
            }
            if n_shapes == 0 { [idx.window_mask; 2] } else { [mr | flip(mf), mf | flip(mr)] }
        };
        // the same per placement (`2 i`: shape `i` forward, `2 i + 1`:
        // reverse), for the windows at the ends of the query where only
        // some placements lie in it
        let place: Vec<[W; 2]> = idx
            .shapes
            .iter()
            .flat_map(|sh| {
                let flip = |m: W| (0..l).fold(W::ZERO, |r, i| (r << 2) | ((m >> (2 * i)) & W::from_u64(3)));
                let (mf, mr) = (sh.placement(true).0, sh.placement(false).0);
                [[flip(mf), mf], [mr, flip(mr)]]
            })
            .collect();
        let all = borders.all;
        // the cover of the last set of placements that was not all of them
        let mut part = (0u32, [W::ZERO; 2]);
        let mut q = QueryKeys::empty();
        // window start in the text, orientation, windows without a match there
        let mut anchor: Option<(i64, bool, u32)> = None;
        // the run of the text last looked up in `uniq`: strand, bounds, unique
        let mut run = (true, 0u64, 0u64, false);
        for (wi, (v, rc)) in windows.enumerate() {
            let ws = wi as i64 - borders.pad_left;
            let active = borders.active(ws, seq.len());
            if active == 0 {
                rolling_valid = false;
                anchor = None;
                continue;
            }
            let wi = (ws + o) as usize;
            q.v = v;
            q.rc = rc;
            q.active = active;
            let mut at_anchor = false;
            if let Some((p, fwd, misses)) = anchor.as_mut() {
                *p += if *fwd { 1 } else { -1 };
                let kq = *p + o;
                if *p < 0 || kq < TEXT_START as i64 || kq + idx.geo.kernel as i64 > text_end {
                    anchor = None;
                } else {
                    // The query must agree with the text on the care bases of
                    // every placement, of both orientations: a shape may span
                    // different bases of the window in the two orientations,
                    // and all keys of the query have to be those of the text
                    // window for its uniqueness to apply.
                    //
                    // At the ends of the query only some placements lie in
                    // it. Their keys are among those of the text window, so
                    // its uniqueness applies to them as well: the query has
                    // to agree with the text on their care bases only.
                    let win: W = idx.text.window(*p as u64, l);
                    let diff = win ^ (if *fwd { v } else { rc });
                    let cover = if active == all || n_shapes == 0 {
                        cover[*fwd as usize]
                    } else {
                        if part.0 != active {
                            let or = |f: usize| {
                                place.iter().enumerate().fold(W::ZERO, |m, (s, c)| {
                                    if (active >> s) & 1 != 0 { m | c[f] } else { m }
                                })
                            };
                            part = (active, [or(0), or(1)]);
                        }
                        part.1[*fwd as usize]
                    };
                    at_anchor = diff & cover == W::ZERO;
                    if at_anchor && (run.0 != *fwd || (kq as u64) < run.1 || kq as u64 >= run.2) {
                        let (lo, hi, unique) = uniq.run(*fwd, kq as u64);
                        run = (*fwd, lo, hi, unique);
                    }
                    if at_anchor && run.3 {
                        let m = if n_shapes == 0 {
                            1
                        } else {
                            (0..n_shapes)
                                .fold(0u8, |m, i| m | ((((active >> (2 * i + !*fwd as usize)) & 1) as u8) << i))
                        };
                        if m != 0 {
                            *misses = 0;
                            self.shifted += 1;
                            found += 1;
                            rolling_valid = false;
                            self.hits.clear();
                            self.hits.push(Hit { pos: kq as u64, forward: *fwd, shapes: m });
                            f(wi, &self.hits);
                            continue;
                        }
                    }
                }
            }
            idx.fill_query_keys(v, rc, &mut q);
            q.active = active;
            if !rolling_valid {
                for c in &mut self.levels {
                    c.rolling = false;
                }
                rolling_valid = true;
            }
            self.search(&q);
            self.searched += 1;
            // one position and strand (several hits if the shapes of a
            // position are not joined, see `set_unmerged`)
            let single = match self.hits.split_first() {
                Some((h, rest)) => rest.len() < 2 * MAX_SHAPES && rest.iter().all(|x| x.pos == h.pos && x.forward == h.forward),
                None => false,
            };
            if single {
                anchor = Some((self.hits[0].pos as i64 - o, self.hits[0].forward, 0));
            } else if let Some(a) = anchor.as_mut() {
                if at_anchor {
                    a.2 = 0;
                } else {
                    a.2 += 1;
                    if a.2 > l {
                        anchor = None;
                    }
                }
            }
            if anchor.is_none()
                && let Some(h) = self.hits.first()
            {
                anchor = Some((h.pos as i64 - o, h.forward, 0));
            }
            found += !self.hits.is_empty() as u64;
            f(wi, &self.hits);
        }
        found
    }

    /// Use the minimiser lookahead for the next query whatever the size of
    /// the index (it otherwise follows the hits of the previous query).
    pub fn force_lookahead(&mut self) {
        self.large = true;
        self.lookahead = true;
    }

    /// Count the last-level hits (k-mer lists, core lists) instead of reporting them (what
    /// upstream's locate does): every such position is read, but its strand
    /// and shapes are not worked out and `f` is not called for it.
    pub fn set_counting(&mut self, on: bool) {
        self.counting = on;
    }

    /// Report the last-level hits of a shape set one per shape and strand of
    /// a position, not joined into one hit with all its shapes (hits of the
    /// other levels are joined as always). For callers that treat every
    /// shape of a hit separately anyway.
    pub fn set_unmerged(&mut self, on: bool) {
        self.scratch.unmerged = on;
    }

    /// The (position, shape) hits counted since the last call.
    pub fn take_counted(&mut self) -> u64 {
        std::mem::take(&mut self.counted)
    }

    /// Counting only: the number of windows with at least one hit and the
    /// number of (position, shape) hits of `seq`.
    pub fn count(&mut self, seq: &[u8]) -> (u64, u64) {
        if self.large {
            return self.count_large(seq);
        }
        let was = std::mem::replace(&mut self.counting, true);
        let mut positions = 0u64;
        let found = self.query_loop::<false>(seq, |_, hits| positions += hits.iter().map(|h| h.shapes.count_ones() as u64).sum::<u64>());
        self.counting = was;
        (found, positions + self.take_counted())
    }

    /// [`Self::count`] on a large index, out of line: no closure of the
    /// caller is passed to it, so the caller's loop keeps its state in
    /// registers.
    #[inline(never)]
    fn count_large(&mut self, seq: &[u8]) -> (u64, u64) {
        let was = std::mem::replace(&mut self.counting, true);
        let mut positions = 0u64;
        let found = self.query_large(seq, |_, hits| positions += hits.iter().map(|h| h.shapes.count_ones() as u64).sum::<u64>());
        self.counting = was;
        (found, positions + self.take_counted())
    }

    /// `locate_buffer` + `report_minimiser_pos(2)`: every candidate of every
    /// occurrence, checked against the cached windows. Sequence bounds are
    /// only looked up for matching windows (upstream decodes them for every
    /// occurrence of the bucket, `fill_buffer2`). Returns whether a hit may
    /// have been reported twice: only with tied minimisers, where a window is
    /// a candidate of two occurrences.
    #[inline]
    fn locate_buffer(idx: &RsHash<W>, level: &Level, c: &LevelCache<W>, q: &QueryKeys<W>, out: &mut Vec<Hit>) -> bool {
        let st = c.st;
        let span = level.mp.span() as usize;
        let km = (idx.geo.kernel - level.mp.m) as usize;
        let o_ = idx.geo.overlap as i64;
        let mut js = [(0usize, true); 4];
        js[0] = (span - 1 - st.left as usize, true);
        js[1] = (st.left as usize, false);
        let ncand = if st.has_tie(idx.geo.kernel, level.mp.m) {
            js[2] = (st.right as usize, true);
            js[3] = (km - st.right as usize, false);
            4
        } else {
            2
        };
        if idx.shapes.len() >= 2 {
            return Self::locate_buffer_multi(idx, c, q, out, &js[..ncand], span);
        }
        for i in 0..c.n {
            let off = c.offsets[i];
            let buf = &c.buffer[i * span..(i + 1) * span];
            for &(j, fwd) in &js[..ncand] {
                let win = buf[j];
                let p = off + j as i64 - o_;
                let shapes = idx.shape_hits(win, p, fwd, q, idx.in_text());
                if shapes != 0 {
                    out.push(Hit { pos: (p + o_) as u64, forward: fwd, shapes });
                }
            }
        }
        ncand == 4
    }

    /// [`Self::locate_buffer`] for several shapes: most candidates differ from
    /// the query in care bases all shapes share (at least the kernel), so
    /// those are compared first. Out of line: inlined, it slows the loop for
    /// one shape or contiguous k-mers by about 3% (measured).
    #[inline(never)]
    fn locate_buffer_multi(
        idx: &RsHash<W>,
        c: &LevelCache<W>,
        q: &QueryKeys<W>,
        out: &mut Vec<Hit>,
        js: &[(usize, bool)],
        span: usize,
    ) -> bool {
        let o_ = idx.geo.overlap as i64;
        let mut common = [!W::ZERO; 2];
        for sh in &idx.shapes {
            common[0] = common[0] & sh.placement(false).0;
            common[1] = common[1] & sh.placement(true).0;
        }
        let target = [q.rc, q.v];
        for i in 0..c.n {
            let off = c.offsets[i];
            let buf = &c.buffer[i * span..(i + 1) * span];
            for &(j, fwd) in js {
                let win = buf[j];
                if (win ^ target[fwd as usize]) & common[fwd as usize] != W::ZERO {
                    continue;
                }
                let p = off + j as i64 - o_;
                let shapes = idx.shape_hits_multi(win, p, fwd, q, idx.in_text());
                if shapes != 0 {
                    out.push(Hit { pos: (p + o_) as u64, forward: fwd, shapes });
                }
            }
        }
        js.len() == 4
    }
}

/// A located k-mer hit of [`KmerStream`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KmerHit {
    /// Global text position of the window start.
    pub pos: u64,
    /// The query k-mer equals the text window (`true`) or its reverse complement.
    pub forward: bool,
    /// Sequence containing the hit and its `[start, end)` global positions.
    pub seq_id: usize,
    pub seq_start: u64,
    pub seq_end: u64,
}

/// Per-k-mer streaming lookup with locations, for callers that query one
/// k-mer at a time (e.g. piscem's `KmerStreamingQuery`). Contiguous k-mers
/// only.
///
/// Consecutive calls whose k-mers overlap by `k-1` bases (the new k-mer is
/// the previous one shifted by one base) use RSHash's streaming machinery:
/// extension along the text, rolling minimisers and bucket caches. Any other
/// k-mer starts afresh. Unlike [`StreamingLookup`], every hit reports its
/// position, including last-level hits (the index must be built with `loc`),
/// and a last-level hit can seed extension of the next k-mer.
pub struct KmerStream<'a, W: KmerWord> {
    idx: &'a RsHash<W>,
    levels: Vec<LevelCache<W>>,
    anchor: Option<Anchor<W>>,
    prev_v: W,
    have_prev: bool,
    rolling_valid: bool,
    q: QueryKeys<W>,
    buf: Vec<Hit>,
    /// Lookups answered by the level cascade / last level.
    pub searches: u64,
    /// Lookups answered by extending the previous hit.
    pub extensions: u64,
}

impl<'a, W: KmerWord> KmerStream<'a, W> {
    pub fn new(idx: &'a RsHash<W>) -> Self {
        assert!(idx.shapes.is_empty(), "KmerStream supports contiguous k-mers only");
        assert!(idx.has_lookup(), "KmerStream extends hits in the text: no k-mer threshold");
        Self {
            idx,
            levels: idx.levels.iter().map(LevelCache::new).collect(),
            anchor: None,
            prev_v: W::ZERO,
            have_prev: false,
            rolling_valid: false,
            q: QueryKeys::empty(),
            buf: Vec::new(),
            searches: 0,
            extensions: 0,
        }
    }

    /// Forget the streaming state (the next k-mer starts afresh).
    #[inline]
    pub fn reset(&mut self) {
        self.anchor = None;
        self.have_prev = false;
        self.rolling_valid = false;
    }

    /// The level cascade for one k-mer, checking candidate windows directly
    /// in the text (as point lookup does) instead of decoding whole buckets:
    /// callers of a per-k-mer API mostly issue isolated lookups, where
    /// `fill_buffer` would decode `span` windows per occurrence for 2-4
    /// candidates. The bucket bounds of the current minimiser are cached.
    #[inline]
    fn search(&mut self) -> (bool, Option<Anchor<W>>) {
        let idx = self.idx;
        let q = &self.q;
        for l in 0..self.levels.len() {
            let level = &idx.levels[l];
            let c = &mut self.levels[l];
            if c.rolling {
                min_update(&level.mp, q.kernel, q.kernel_rc, &mut c.st);
            } else {
                c.st = min_find(&level.mp, q.kernel, q.kernel_rc);
                c.rolling = true;
            }
            let v = c.st.value;
            let bucket = if v == c.current {
                Some((c.offsets[0] as usize, c.n))
            } else if v != c.current_neg {
                level.r.contains(v).map(|rank| {
                    let (s, e) = level.bucket(rank);
                    // cache the occurrence range in the level cache
                    if c.offsets.is_empty() {
                        c.offsets.push(0);
                    }
                    c.offsets[0] = s as i64;
                    c.n = e;
                    c.current = v;
                    (s, e)
                })
            } else {
                None
            };
            if let Some((s, e)) = bucket {
                let st = c.st;
                for c2 in &mut self.levels[l + 1..] {
                    c2.rolling = false;
                }
                for c2 in &mut self.levels[..l] {
                    c2.current_neg = c2.st.value;
                }
                for i in s..e {
                    let (cands, n) = idx.candidates(level, level.offsets.get(i), &st);
                    for &(kq, fwd) in &cands[..n] {
                        if let Some((win, p)) = idx.window_at_kernel(kq) {
                            if let Some((seq_id, ss, se)) = idx.match_window(win, p, fwd, q) {
                                let text_pos = if fwd { (p + idx.geo.window as i64 - 1) as u64 } else { p as u64 };
                                return (
                                    true,
                                    Some(Anchor { forward: fwd, seq_id, text_pos, seq_start: ss, seq_end: se, win }),
                                );
                            }
                        }
                    }
                }
                return (false, None);
            }
        }
        for c in self.levels.iter_mut() {
            c.current_neg = c.st.value;
        }
        (last_level_lookup(idx, &mut self.levels, q), None)
    }

    #[inline(always)]
    fn hit_of(&self, a: &Anchor<W>) -> KmerHit {
        let l = self.idx.geo.window as u64;
        let pos = if a.forward { a.text_pos + 1 - l } else { a.text_pos };
        KmerHit { pos, forward: a.forward, seq_id: a.seq_id, seq_start: a.seq_start, seq_end: a.seq_end }
    }

    /// Look up the k-mer `v` (with reverse complement `rc`).
    #[inline]
    pub fn lookup(&mut self, v: W, rc: W) -> Option<KmerHit> {
        let idx = self.idx;
        let l = idx.geo.window;
        let consecutive = self.have_prev && (v & W::mask(2 * (l - 1))) == (self.prev_v >> 2);
        self.prev_v = v;
        self.have_prev = true;
        if !consecutive {
            self.anchor = None;
            self.rolling_valid = false;
        }
        if let Some(a) = self.anchor.as_mut() {
            if extend_plain(idx, a, v, rc) {
                self.extensions += 1;
                self.rolling_valid = false;
                let a = *a;
                return Some(self.hit_of(&a));
            }
        }
        self.searches += 1;
        let q = &mut self.q;
        q.v = v;
        q.rc = rc;
        q.kernel = v;
        q.kernel_rc = rc;
        if !self.rolling_valid {
            for c in self.levels.iter_mut() {
                c.rolling = false;
            }
            self.rolling_valid = true;
        }
        let (hit, a) = self.search();
        self.anchor = a;
        if let Some(a) = a {
            return Some(self.hit_of(&a));
        }
        if !hit {
            return None;
        }
        // last-level hit: fetch its position (requires `loc`)
        self.buf.clear();
        idx.locate_last(&self.q, &mut self.buf, &mut LastScratch::default());
        let h = *self.buf.first()?;
        let (seq_id, s, e) = idx.text.locate(h.pos);
        let text_pos = if h.forward { h.pos + l as u64 - 1 } else { h.pos };
        let win = idx.text.window(h.pos, l);
        let a = Anchor { forward: h.forward, seq_id, text_pos, seq_start: s, seq_end: e, win };
        self.anchor = Some(a);
        Some(self.hit_of(&a))
    }
}
