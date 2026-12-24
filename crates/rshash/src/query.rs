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
use crate::io::{Reader, Writer, invalid};
use crate::ef::Bucket;
use crate::minimizer::MinState;
use crate::text::TEXT_START;
use crate::word::{KmerWord, Windows, canonical};
use std::io;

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

/// Receives the hits of a query a run at a time
/// ([`StreamingLocate::locate`]).
pub trait HitSink {
    /// Hits of the query window whose kernel starts at `kernel_pos`, each a
    /// text position of the kernel and the strand (see [`Hit`]). All shapes
    /// in `shapes` match at each of them. A window may have any number of
    /// runs, and a position matched by several shapes may be in several. The
    /// positions are read from the index as the iterator is advanced. Returns
    /// the number of hits it was advanced over.
    fn run(&mut self, kernel_pos: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64;

    /// Hits of a window that match different shapes, every position once. A
    /// sink that keeps a state per hit should implement this and hold the
    /// state in local variables while the list is read: the default starts a
    /// run for each hit.
    #[inline(always)]
    fn list(&mut self, kernel_pos: usize, hits: impl HitList) {
        hits.for_each(|pos, forward, shapes| {
            self.run(kernel_pos, shapes, std::iter::once((pos, forward)));
        });
    }
}

/// The hits of one window, for [`HitSink::list`].
pub trait HitList {
    /// Calls `hit(position, forward, shapes)` for each, reading the positions
    /// from the index one by one.
    fn for_each(self, hit: impl FnMut(u64, bool, u8));
}

/// Goes through the hits one by one and keeps none: every position is
/// computed ([`crate::util::touch`]) and counted. This is what the locate
/// benchmark of upstream RSHash does, and the same sink serves the text index
/// ([`StreamingLocate::count`]) and the unitig index
/// ([`crate::unitig::UnitigLocate::count`]).
#[derive(Clone, Copy, Debug, Default)]
pub struct CountSink {
    /// Positions, a position matched by several shapes once per shape.
    pub positions: u64,
}

impl HitSink for CountSink {
    #[inline(always)]
    fn run(&mut self, _kernel_pos: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64 {
        let mut n = 0u64;
        hits.for_each(|(pos, _)| {
            crate::util::touch(pos);
            n += 1;
        });
        self.positions += n * shapes.count_ones() as u64;
        n
    }

    #[inline(always)]
    fn list(&mut self, _kernel_pos: usize, hits: impl HitList) {
        let mut n = 0u64;
        hits.for_each(|pos, _, shapes| {
            crate::util::touch(pos);
            n += shapes.count_ones() as u64;
        });
        self.positions += n;
    }
}

/// Appends the hits to a vector.
struct Collect<'a>(&'a mut Vec<Hit>);

impl HitSink for Collect<'_> {
    #[inline(always)]
    fn run(&mut self, _kernel_pos: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64 {
        let before = self.0.len();
        self.0.extend(hits.map(|(pos, forward)| Hit { pos, forward, shapes }));
        (self.0.len() - before) as u64
    }
    #[inline(always)]
    fn list(&mut self, _kernel_pos: usize, hits: impl HitList) {
        hits.for_each(|pos, forward, shapes| self.0.push(Hit { pos, forward, shapes }));
    }
}

/// What the search of one window handed to its sink.
#[derive(Clone, Copy, Debug, Default)]
struct Seen {
    hits: u64,
    /// The first hit (position, strand) and whether all others are the same
    /// position and strand; only if asked for.
    first: (u64, bool),
    single: bool,
    /// Several runs may hold the same position.
    overlapping: bool,
    /// More hits than asked for: the sink got none. `hits` is then only known
    /// to be more than that, and `single` is not set.
    skipped: bool,
}

impl Seen {
    #[inline(always)]
    fn add<const FIRST: bool>(&mut self, hit: (u64, bool)) {
        if FIRST {
            if self.hits == 0 {
                self.first = hit;
                self.single = true;
            } else if self.single {
                // skipped once two hits differ: lists can be very long
                self.single = hit == self.first;
            }
        }
        self.hits += 1;
    }

    /// Before a run is read: what [`Self::add`] would find out about it. The
    /// hits of a run are distinct, so the first two of them settle it and
    /// nothing is compared while the run is read.
    #[inline(always)]
    fn peek(&mut self, mut hits: impl Iterator<Item = (u64, bool)>) {
        if self.hits > 0 && !self.single {
            return;
        }
        if let Some(hit) = hits.next() {
            if self.hits == 0 {
                self.first = hit;
            }
            self.single = hit == self.first && hits.next().is_none();
        }
    }
}

/// Passes a list on and notes what [`Seen`] holds about it.
struct Watched<'s, L, const FIRST: bool> {
    list: L,
    seen: &'s mut Seen,
}

impl<L: HitList, const FIRST: bool> HitList for Watched<'_, L, FIRST> {
    #[inline(always)]
    fn for_each(self, mut hit: impl FnMut(u64, bool, u8)) {
        let mut n = 0u64;
        let mut first = (0, false);
        self.list.for_each(|pos, forward, shapes| {
            if FIRST && n == 0 {
                first = (pos, forward);
            }
            n += 1;
            hit(pos, forward, shapes);
        });
        // the positions of a list are distinct
        *self.seen = Seen { hits: n, first, single: FIRST && n == 1, ..Seen::default() };
    }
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
                match core.find(q.v, q.rc, k, k_rc, q.active) {
                    Found::List(list) => return list.any(),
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
            let seen = self.locate_last::<false, _>(&q, 0, NO_LIMIT, &mut Collect(out));
            if seen.overlapping {
                join_runs(out, start);
            }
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

    /// Hands the last-level occurrences of the active placements to `sink`.
    /// No text is read with shapes: a forward or reverse table holds exactly
    /// the kernel positions where its placement matches within one sequence,
    /// and the positions of a canonical table carry the strand (see
    /// `CANON_FWD` in [`crate::index`]). `FIRST`: whether the caller wants
    /// [`Seen::first`] and [`Seen::single`]. If the tables hold more than
    /// `max` hits, none is read. The list of a core is always read: how many
    /// of its entries match is not known before, and it is bounded.
    #[inline(always)]
    fn locate_last<const FIRST: bool, S: HitSink>(
        &self,
        q: &QueryKeys<W>,
        kernel_pos: usize,
        max: u64,
        sink: &mut S,
    ) -> Seen {
        use crate::index::{CANON_FLAG_BITS, CANON_FWD, CANON_FWD_MIN, CANON_REV, CANON_REV_MIN, KMER_FLAG_BITS};
        let mut seen = Seen::default();
        macro_rules! run {
            ($shapes:expr, $hits:expr) => {{
                let hits = $hits;
                if FIRST {
                    seen.peek(hits.clone());
                }
                seen.hits += sink.run(kernel_pos, $shapes, hits);
            }};
        }
        if self.shapes.is_empty() {
            // the text k-mer is the query (forward) iff both are, or both are
            // not, the smaller of the k-mer and its reverse complement
            let range = self.last[0].range(canonical(q.v, q.rc));
            // every entry is a hit
            let known = (range.1 - range.0) as u64;
            if known > max {
                return Seen { hits: known, skipped: true, ..seen };
            }
            let entries = self.last[0].entries(range);
            if q.v == q.rc {
                run!(1, entries.flat_map(|x| [false, true].map(|forward| (x >> KMER_FLAG_BITS, forward))));
            } else {
                let query_min = (q.v < q.rc) as u64;
                run!(1, entries.map(|x| (x >> KMER_FLAG_BITS, x & 1 == query_min)));
            }
            return seen;
        }
        // the list of the core: every position once, with all its shapes
        if let Some(core) = &self.core {
            let (k, k_rc) = (q.kernel.low_u64(), q.kernel_rc.low_u64());
            match core.find(q.v, q.rc, k, k_rc, q.active) {
                Found::Absent => return seen,
                Found::List(list) => {
                    sink.list(kernel_pos, Watched::<_, FIRST> { list, seen: &mut seen });
                    return seen;
                }
                Found::InTables => {}
            }
        }
        // The tables of the shapes are probed in stages, so that their memory
        // accesses (several cache misses per table) overlap: all keys first,
        // then all buckets, then the positions.
        // (shape, table, key, reverse placement, key is the smaller one, ...of rc)
        let mut probes = [(0usize, 0usize, W::ZERO, false, false, false); 2 * MAX_SHAPES];
        let mut np = 0;
        for (i, sh) in self.shapes.iter().enumerate() {
            let active = (q.active >> (2 * i)) & 3;
            if active == 0 {
                continue;
            }
            let (fwd, rev) = self.last_keys(sh, q);
            if sh.canonical {
                probes[np] = (i, sh.table, canonical(fwd, rev), false, fwd <= rev, rev <= fwd);
                np += 1;
            } else {
                if active & 1 != 0 {
                    probes[np] = (i, sh.table, fwd, false, false, false);
                    np += 1;
                }
                if active & 2 != 0 {
                    probes[np] = (i, sh.table + 1, rev, true, false, false);
                    np += 1;
                }
            }
        }
        let probes = &probes[..np];
        let mut ranges = [(0usize, 0usize); 2 * MAX_SHAPES];
        self.last_ranges(probes.iter().map(|p| (p.1, p.2)), &mut ranges);
        if max != NO_LIMIT {
            // Every entry is a hit, except in the table of a symmetric shape
            // whose placements cover different bases: there it may match on
            // the other strand only, and the caller counts what is found.
            let known: u64 = ranges
                .iter()
                .zip(probes)
                .filter(|(_, p)| !self.shapes[p.0].canonical || self.shapes[p.0].w_mask == self.shapes[p.0].w_mask_rev)
                .map(|(r, _)| (r.1 - r.0) as u64)
                .sum();
            if known > max {
                return Seen { hits: known, skipped: true, ..seen };
            }
        }
        // every (shape, strand) is one run, sorted by position and strand
        for (&range, &(i, table, _, reverse, fwd_min, rev_min)) in ranges.iter().zip(probes) {
            if range.0 == range.1 {
                continue;
            }
            let shapes = 1u8 << i;
            let entries = self.last[table].entries(range);
            let sh = &self.shapes[i];
            if sh.canonical && sh.w_mask == sh.w_mask_rev && fwd_min != rev_min {
                // Both placements cover the same bases, so every entry stems
                // from both, with one key. The query key is not its own
                // reverse complement: each entry is one hit, on the strand
                // where the query and the entry are both the smaller key or
                // both the larger. Nothing to filter in what may be a very
                // long list.
                run!(
                    shapes,
                    entries.map(move |x| {
                        debug_assert_eq!(x & (CANON_FWD | CANON_REV), CANON_FWD | CANON_REV);
                        (x >> CANON_FLAG_BITS, (x & CANON_FWD_MIN != 0) == fwd_min)
                    })
                );
            } else if sh.canonical {
                // the query key equals an entry's key iff both are, or both
                // are not, the smaller of the key and its reverse complement
                let fwd = (CANON_FWD | CANON_FWD_MIN, CANON_FWD | if fwd_min { CANON_FWD_MIN } else { 0 });
                let rev = (CANON_REV | CANON_REV_MIN, CANON_REV | if rev_min { CANON_REV_MIN } else { 0 });
                run!(
                    shapes,
                    entries.flat_map(move |x| {
                        let pos = x >> CANON_FLAG_BITS;
                        let r = (x & rev.0 == rev.1).then_some((pos, false));
                        r.into_iter().chain((x & fwd.0 == fwd.1).then_some((pos, true)))
                    })
                );
            } else {
                run!(shapes, entries.map(move |pos| (pos, !reverse)));
            }
        }
        // the forward and the reverse run of one shape are disjoint
        seen.overlapping = self.shapes.len() > 1 && seen.hits > 1;
        seen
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

/// No limit on the hits of a window ([`StreamingLocate::set_max_hits`]).
pub(crate) const NO_LIMIT: u64 = u64::MAX;

/// Sort `hits[start..]` and merge the hits of one position and strand (the
/// same occurrence reached twice, or different shapes matching there).
#[inline]
fn merge_hits(hits: &mut Vec<Hit>, start: usize) {
    if hits.len() - start < 2 {
        return;
    }
    hits[start..].sort_unstable();
    join_sorted(hits, start);
}

/// [`merge_hits`] for hits that are a few sorted runs.
#[inline(never)]
fn join_runs(hits: &mut Vec<Hit>, start: usize) {
    // the stable sort finds the runs and merges them
    hits[start..].sort();
    join_sorted(hits, start);
}

fn join_sorted(hits: &mut Vec<Hit>, start: usize) {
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

/// Windows the minimiser lookahead of [`StreamingLocate::query_shift`] runs
/// ahead ([`StreamingLocate::query`] works in blocks, see [`prepare`]).
const LOOKAHEAD: usize = 8;
/// Size of the minimiser set of the first level from which its memory is
/// prefetched (smaller sets stay in the cache).
const PREFETCH_MIN_BITS: usize = 1 << 29;

/// A query window with its first-level minimiser.
#[derive(Clone, Copy)]
struct Ahead<W: KmerWord> {
    v: W,
    rc: W,
    st: MinState,
    /// The minimiser is to be looked up: the second prefetch is due.
    fetch: bool,
}

/// The windows of a query, worked out [`LOOKAHEAD`] windows before the search
/// takes them, and the places of their minimisers in the first level
/// prefetched. The search takes the windows from here, so that every window is
/// worked out once.
struct Lookahead<W: KmerWord, I: Iterator<Item = u8>> {
    windows: Windows<W, I>,
    st: MinState,
    last: u64,
    ring: [Ahead<W>; LOOKAHEAD],
    at: usize,
}

impl<W: KmerWord, I: Iterator<Item = u8>> Lookahead<W, I> {
    /// For a query sequence given as ranks, padded.
    fn started(idx: &RsHash<W>, bases: I) -> Self {
        let none = Ahead {
            v: W::ZERO,
            rc: W::ZERO,
            st: MinState::default(),
            fetch: false,
        };
        let windows = Windows::new(bases, idx.geo.window);
        let mut a = Self { windows, st: MinState::default(), last: u64::MAX, ring: [none; LOOKAHEAD], at: 0 };
        for _ in 0..LOOKAHEAD {
            a.step(idx, true);
        }
        a
    }

    /// The current window; the window [`LOOKAHEAD`] ahead takes its slot.
    /// `fetch`: whether that window is likely to be searched. To be called
    /// as many times as the query has windows.
    #[inline(always)]
    fn step(&mut self, idx: &RsHash<W>, fetch: bool) -> Ahead<W> {
        let level = &idx.levels[0];
        let now = self.ring[self.at];
        if let Some((v, rc)) = self.windows.next() {
            let (kernel, kernel_rc) = idx.kernel_of(v, rc);
            // the default state has its leftmost place at 0, which makes the
            // first update a full search
            min_update(&level.mp, kernel, kernel_rc, &mut self.st);
            let fetch = fetch && self.st.value != self.last;
            if fetch {
                self.last = self.st.value;
                level.r.prefetch(self.st.value);
            }
            self.ring[self.at] = Ahead { v, rc, st: self.st, fetch };
        }
        // second step for the window half way
        let half = &mut self.ring[(self.at + LOOKAHEAD / 2) % LOOKAHEAD];
        if half.fetch {
            half.fetch = false;
            level.r.prefetch_bucket(half.st.value);
        }
        self.at = (self.at + 1) % LOOKAHEAD;
        now
    }
}

/// Windows [`StreamingLocate::query`] prepares at a time on a large index.
const BLOCK: usize = 128;

/// A query window with its first-level minimiser.
#[derive(Clone, Copy)]
struct Prepared<W: KmerWord> {
    v: W,
    rc: W,
    st: MinState,
    /// Where the minimiser is to be looked for in the first level.
    bucket: Bucket,
}

impl<W: KmerWord> Prepared<W> {
    const NONE: Self =
        Self { v: W::ZERO, rc: W::ZERO, st: MinState { value: 0, left: 0, right: 0 }, bucket: Bucket::NONE };
}

/// The next `block.len()` windows of a query, before any of them is searched.
/// The same work as one window at a time, but the rolling state stays in
/// registers, and the minimisers of the block are known together. For a first
/// level larger than the cache, where every new minimiser is a chain of cache
/// misses: their places in it are prefetched in two steps, all the first
/// before all the second, and the first half of their lookup is done here;
/// the search only continues it.
#[inline(always)]
fn prepare<W: KmerWord, I: Iterator<Item = u8>>(
    idx: &RsHash<W>,
    windows: &mut Windows<W, I>,
    state: &mut MinState,
    block: &mut [Prepared<W>],
) {
    let Some(level) = idx.levels.first() else {
        for (b, (v, rc)) in block.iter_mut().zip(windows) {
            *b = Prepared { v, rc, ..Prepared::NONE };
        }
        return;
    };
    let mut st = *state;
    for b in block.iter_mut() {
        let (v, rc) = windows.next().expect("a window for every position");
        let (kernel, kernel_rc) = idx.kernel_of(v, rc);
        // the default state has its leftmost place at 0, which makes the
        // first update a full search
        min_update(&level.mp, kernel, kernel_rc, &mut st);
        *b = Prepared { v, rc, st, bucket: Bucket::NONE };
    }
    *state = st;
    each_minimizer(block, |val| level.r.prefetch(val));
    each_minimizer(block, |val| level.r.prefetch_bucket(val));
    let (mut last, mut bucket) = (u64::MAX, Bucket::NONE);
    for b in block.iter_mut() {
        if b.st.value != last {
            last = b.st.value;
            bucket = level.r.bucket(last);
            level.r.prefetch_from(last, bucket);
        }
        b.bucket = bucket;
    }
}

/// Calls `f` for the minimisers of consecutive windows, repeats left out.
#[inline(always)]
fn each_minimizer<W: KmerWord>(block: &[Prepared<W>], mut f: impl FnMut(u64)) {
    let mut last = u64::MAX;
    for b in block {
        if b.st.value != last {
            last = b.st.value;
            f(last);
        }
    }
}

/// Number of windows of a query of `n` bases with its padding.
#[inline(always)]
fn num_windows(borders: &crate::shape::Borders, n: usize, window: u32) -> usize {
    (borders.pad_left as usize + n + borders.pad_right as usize + 1).saturating_sub(window as usize)
}

/// Where the streaming locate puts the hits of its windows.
trait Output {
    /// Searches the last level for the window. Hits are handed on directly or
    /// left in `hits`; with a limit always the latter, since only the caller
    /// knows whether they are within it.
    fn last<const FIRST: bool, W: KmerWord>(
        &mut self,
        idx: &RsHash<W>,
        q: &QueryKeys<W>,
        kernel_pos: usize,
        max: u64,
        hits: &mut Vec<Hit>,
    ) -> Seen;
    /// The window is done; `hits` are those of the levels and those left by
    /// [`Self::last`].
    fn window(&mut self, kernel_pos: usize, hits: &[Hit]);
}

/// All hits of a window at once, in a slice.
struct Slices<F> {
    f: F,
    unmerged: bool,
}

impl<F: FnMut(usize, &[Hit])> Output for Slices<F> {
    #[inline(always)]
    fn last<const FIRST: bool, W: KmerWord>(
        &mut self,
        idx: &RsHash<W>,
        q: &QueryKeys<W>,
        kernel_pos: usize,
        max: u64,
        hits: &mut Vec<Hit>,
    ) -> Seen {
        let seen = idx.locate_last::<FIRST, _>(q, kernel_pos, max, &mut Collect(hits));
        if seen.overlapping && !self.unmerged {
            join_runs(hits, 0);
        }
        seen
    }
    #[inline(always)]
    fn window(&mut self, kernel_pos: usize, hits: &[Hit]) {
        (self.f)(kernel_pos, hits)
    }
}

/// Hits straight from the index into a [`HitSink`].
struct Runs<'s, S>(&'s mut S);

impl<S: HitSink> Output for Runs<'_, S> {
    #[inline(always)]
    fn last<const FIRST: bool, W: KmerWord>(
        &mut self,
        idx: &RsHash<W>,
        q: &QueryKeys<W>,
        kernel_pos: usize,
        max: u64,
        hits: &mut Vec<Hit>,
    ) -> Seen {
        if max != NO_LIMIT {
            return idx.locate_last::<FIRST, _>(q, kernel_pos, max, &mut Collect(hits));
        }
        idx.locate_last::<FIRST, _>(q, kernel_pos, NO_LIMIT, self.0)
    }
    #[inline(always)]
    fn window(&mut self, kernel_pos: usize, hits: &[Hit]) {
        for h in hits {
            self.0.run(kernel_pos, h.shapes, std::iter::once((h.pos, h.forward)));
        }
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
    /// See [`Self::set_unmerged`].
    unmerged: bool,
    /// See [`Self::set_max_hits`].
    max_hits: u64,
    /// Windows with more hits than [`Self::set_max_hits`] allows.
    pub skipped: u64,
    /// The windows being searched ([`prepare`]).
    block: Vec<Prepared<W>>,
    /// The first level is large enough for prefetching (`PREFETCH_MIN_BITS`).
    large: bool,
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
#[derive(Clone, Debug)]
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

    pub(crate) fn write(&self, w: &mut Writer) -> io::Result<()> {
        self.toggles.write(w)
    }

    pub(crate) fn read(r: &mut Reader) -> io::Result<Self> {
        let toggles = crate::ef::EliasFano::read(r)?;
        if toggles.len() % 2 != 0 {
            return Err(invalid("a unique run without an end"));
        }
        Ok(Self { toggles })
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
    /// Works out the unique runs of the text for shift closure
    /// ([`StreamingLocate::query_shift`]) and keeps them: they are written
    /// with the index and there after loading ([`Self::unique_runs`]). Needs
    /// an index with locate.
    pub fn store_unique_runs(&mut self, threads: usize) {
        assert!(self.has_locate(), "unique runs need an index with locate");
        self.unique = Some(self.unique_windows(threads).runs());
    }

    /// The runs stored by [`Self::store_unique_runs`].
    pub fn unique_runs(&self) -> Option<&UniqueRuns> {
        self.unique.as_ref()
    }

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
        let full: u8 = if self.shapes.is_empty() { 1 } else { ((1u32 << self.shapes.len()) - 1) as u8 };
        let o = self.geo.overlap as i64;
        // Long sequences are cut into pieces. They overlap, so that every
        // window has all its placements within one of them.
        const PIECE: u64 = 1 << 20;
        let pad = 2 * self.geo.window as u64 + 8;
        let mut pieces: Vec<(u64, u64)> = Vec::new();
        for u in 0..text.num_sequences() {
            let (mut s, e) = text.sequence_bounds(u);
            while s + PIECE + pad < e {
                pieces.push((s, s + PIECE + pad));
                s += PIECE;
            }
            pieces.push((s, e));
        }
        let next = AtomicUsize::new(0);
        std::thread::scope(|sc| {
            for _ in 0..threads.max(1) {
                sc.spawn(|| {
                    let mut eng = self.streaming_locate();
                    let mut seq: Vec<u8> = Vec::new();
                    loop {
                        let start = next.fetch_add(16, Ordering::Relaxed);
                        if start >= pieces.len() {
                            break;
                        }
                        for &(s, e) in &pieces[start..(start + 16).min(pieces.len())] {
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
                                let mut sink = OnlyHit::new(|kp, pos: u64, strand, shapes| {
                                    // every placement of the window must have been searched
                                    if strand == forward
                                        && shapes == full
                                        && self.borders.active(kp as i64 - o, n) == self.borders.all
                                    {
                                        bits[(pos >> 6) as usize].fetch_or(1 << (pos & 63), Ordering::Relaxed);
                                    }
                                });
                                eng.locate(&seq, &mut sink);
                                sink.finish();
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

/// Calls `f(kernel_pos, pos, forward, shapes)` for the windows whose hits
/// are all at one position and strand, with the shapes matching there. Reads
/// no more than two hits of a run.
struct OnlyHit<F> {
    f: F,
    kernel_pos: usize,
    hit: Option<(u64, bool)>,
    shapes: u8,
    several: bool,
}

impl<F: FnMut(usize, u64, bool, u8)> OnlyHit<F> {
    fn new(f: F) -> Self {
        Self { f, kernel_pos: 0, hit: None, shapes: 0, several: false }
    }

    /// Ends the current window.
    fn finish(&mut self) {
        if let Some((pos, forward)) = self.hit.take()
            && !self.several
        {
            (self.f)(self.kernel_pos, pos, forward, self.shapes);
        }
        self.shapes = 0;
        self.several = false;
    }
}

impl<F: FnMut(usize, u64, bool, u8)> HitSink for OnlyHit<F> {
    #[inline]
    fn run(&mut self, kernel_pos: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64 {
        if kernel_pos != self.kernel_pos {
            self.finish();
            self.kernel_pos = kernel_pos;
        }
        if self.several {
            return 0;
        }
        // the hits of a run are distinct
        let mut n = 0;
        for h in hits.take(2) {
            n += 1;
            self.several |= *self.hit.get_or_insert(h) != h;
        }
        self.shapes |= shapes;
        n
    }
}

impl<'a, W: KmerWord> StreamingLocate<'a, W> {
    pub fn new(idx: &'a RsHash<W>) -> Self {
        Self {
            idx,
            levels: idx.levels.iter().map(LevelCache::new).collect(),
            hits: Vec::new(),
            unmerged: false,
            max_hits: NO_LIMIT,
            skipped: 0,
            block: vec![Prepared::NONE; BLOCK],
            large: idx.levels.first().is_some_and(|l| l.r.bit_size() > PREFETCH_MIN_BITS),
            shifted: 0,
            searched: 0,
        }
    }

    /// Locate every window of `seq` (ASCII); `f(i, hits)` is called for each
    /// window, where `i` is the position of the window's kernel in the query
    /// (see [`StreamingLookup::query_with`]). Returns the number of windows
    /// with at least one hit.
    pub fn query(&mut self, seq: &[u8], f: impl FnMut(usize, &[Hit])) -> u64 {
        let unmerged = self.unmerged;
        self.search_all(seq, &mut Slices { f, unmerged })
    }

    /// Hands the hits of every window of `seq` (ASCII) to `sink` as they are
    /// read from the index, without collecting them. Returns the number of
    /// windows with at least one hit.
    pub fn locate<S: HitSink>(&mut self, seq: &[u8], sink: &mut S) -> u64 {
        self.search_all(seq, &mut Runs(sink))
    }

    /// [`Self::locate`] keeping no hit ([`CountSink`]): the number of windows
    /// with at least one hit and the number of (position, shape) hits.
    pub fn count(&mut self, seq: &[u8]) -> (u64, u64) {
        let mut sink = CountSink::default();
        let found = self.locate(seq, &mut sink);
        (found, sink.positions)
    }

    /// Hands the hits of a window on, unless they are too many.
    #[inline(always)]
    fn finish_window<O: Output>(&mut self, kernel_pos: usize, out: &mut O) {
        if self.max_hits != NO_LIMIT
            && self.hits.iter().map(|h| h.shapes.count_ones() as u64).sum::<u64>() > self.max_hits
        {
            self.hits.clear();
            self.skipped += 1;
        }
        out.window(kernel_pos, &self.hits)
    }

    #[inline(always)]
    fn search_all<O: Output>(&mut self, seq: &[u8], out: &mut O) -> u64 {
        if self.large { self.search_blocks(seq, out) } else { self.search_loop::<false, O>(seq, out) }
    }

    /// [`Self::search_all`] on a large index, out of line to leave the loop
    /// of small ones as it is.
    #[inline(never)]
    fn search_blocks<O: Output>(&mut self, seq: &[u8], out: &mut O) -> u64 {
        self.search_loop::<true, O>(seq, out)
    }

    /// With `AHEAD`, the windows are prepared in blocks and their minimisers
    /// prefetched ([`prepare`]). Without, every window is worked out when it
    /// is searched: there is nothing to prefetch in a first level that fits
    /// in the cache, and storing the windows and reading them back would cost
    /// about 30 instructions each (up to 10% of the time, measured).
    #[inline(always)]
    fn search_loop<const AHEAD: bool, O: Output>(&mut self, seq: &[u8], out: &mut O) -> u64 {
        let idx = self.idx;
        for c in &mut self.levels {
            c.rolling = false;
        }
        let mut found = 0u64;
        let borders = &idx.borders;
        let pad = |n: i64| std::iter::repeat_n(0u8, n as usize);
        let bases = pad(borders.pad_left).chain(seq.iter().map(|&c| alphabet::rank(c))).chain(pad(borders.pad_right));
        let mut windows = Windows::<W, _>::new(bases, idx.geo.window);
        let total = num_windows(borders, seq.len(), idx.geo.window);
        let o = idx.geo.overlap as i64;
        let mut q = QueryKeys::empty();
        let mut st = MinState::default();
        // Two nested loops, so that nothing of the preparation is held in
        // registers during the search.
        let mut block = std::mem::take(&mut self.block);
        let step = if AHEAD { BLOCK } else { total.max(1) };
        for start in (0..total).step_by(step) {
            let len = step.min(total - start);
            if AHEAD {
                prepare(idx, &mut windows, &mut st, &mut block[..len]);
            }
            for i in 0..len {
                let (v, rc) = if AHEAD {
                    (block[i].v, block[i].rc)
                } else {
                    windows.next().expect("a window for every position")
                };
                let ws = (start + i) as i64 - borders.pad_left;
                let active = borders.active(ws, seq.len());
                if active == 0 {
                    for c in &mut self.levels {
                        c.rolling = false;
                    }
                    continue;
                }
                let wi = (ws + o) as usize;
                idx.fill_query_keys(v, rc, &mut q);
                q.active = active;
                self.hits.clear();
                let mut resolved = false;
                // hits are distinct unless a producer says otherwise
                let mut merge = false;
                for l in 0..self.levels.len() {
                    let level = &idx.levels[l];
                    let c = &mut self.levels[l];
                    if AHEAD && l == 0 {
                        c.st = block[i].st;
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
                        let rank = if AHEAD && l == 0 { level.r.contains_from(val, block[i].bucket) } else { level.r.contains(val) };
                        match rank {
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
                        let seen = out.last::<false, W>(idx, &q, wi, self.max_hits, &mut self.hits);
                        self.skipped += seen.skipped as u64;
                        found += (seen.hits > 0) as u64;
                    }
                } else {
                    if merge {
                        merge_hits(&mut self.hits, 0);
                    }
                    found += !self.hits.is_empty() as u64;
                }
                self.finish_window(wi, out);
            }
        }
        self.block = block;
        found
    }

    /// The level cascade and last level for one window (as in [`Self::query`]).
    #[inline(never)]
    fn search<O: Output>(&mut self, q: &QueryKeys<W>, pre: Option<MinState>, kernel_pos: usize, out: &mut O) -> Seen {
        let idx = self.idx;
        self.hits.clear();
        let mut resolved = false;
        let mut merge = false;
        for l in 0..self.levels.len() {
            let level = &idx.levels[l];
            let c = &mut self.levels[l];
            if let (0, Some(st)) = (l, pre) {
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
                let seen = out.last::<true, W>(idx, q, kernel_pos, self.max_hits, &mut self.hits);
                self.skipped += seen.skipped as u64;
                return seen;
            }
        }
        if merge {
            merge_hits(&mut self.hits, 0);
        }
        let mut seen = Seen::default();
        self.hits.iter().for_each(|h| seen.add::<true>((h.pos, h.forward)));
        seen
    }

    /// [`Self::query`] with shift closure. The match of the previous window,
    /// shifted by one base, is compared with the query window first. If it
    /// matches with every shape and the text window there is unique
    /// ([`UniqueWindows`]), it is the only hit and the index is not searched.
    /// Otherwise the window is searched as usual; the shifted position is
    /// kept through mismatches (a later window may match there again, with
    /// the mismatch under "don't care" bases or behind it).
    pub fn query_shift(&mut self, seq: &[u8], uniq: &impl Uniqueness, f: impl FnMut(usize, &[Hit])) -> u64 {
        let unmerged = self.unmerged;
        self.shift_all(seq, uniq, &mut Slices { f, unmerged })
    }

    /// [`Self::locate`] with shift closure (see [`Self::query_shift`]).
    pub fn locate_shift<S: HitSink>(&mut self, seq: &[u8], uniq: &impl Uniqueness, sink: &mut S) -> u64 {
        self.shift_all(seq, uniq, &mut Runs(sink))
    }

    #[inline(always)]
    fn shift_all<O: Output>(&mut self, seq: &[u8], uniq: &impl Uniqueness, out: &mut O) -> u64 {
        let idx = self.idx;
        for c in &mut self.levels {
            c.rolling = false;
        }
        let mut rolling_valid = true;
        let mut found = 0u64;
        let borders = &idx.borders;
        let pad = |n: i64| std::iter::repeat_n(0u8, n as usize);
        let bases = pad(borders.pad_left).chain(seq.iter().map(|&c| alphabet::rank(c))).chain(pad(borders.pad_right));
        // As in `query_loop`; the windows after a shifted one will most
        // likely be shifted too, so nothing is fetched for them.
        let mut ahead = self.large.then(|| Lookahead::<W, _>::started(idx, bases.clone()));
        let mut searching = true;
        let mut windows = Windows::<W, _>::new(bases, idx.geo.window);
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
        for wi in 0..num_windows(borders, seq.len(), idx.geo.window) {
            let pre = ahead.as_mut().map(|a| a.step(idx, searching));
            let (v, rc) = match &pre {
                Some(a) => (a.v, a.rc),
                None => windows.next().expect("a window for every position"),
            };
            searching = true;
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
                            searching = false;
                            self.hits.clear();
                            self.hits.push(Hit { pos: kq as u64, forward: *fwd, shapes: m });
                            self.finish_window(wi, out);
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
            let seen = self.search(&q, pre.map(|p| p.st), wi, out);
            self.searched += 1;
            // one position and strand (several hits if the shapes of a
            // position are not joined)
            if seen.single {
                anchor = Some((seen.first.0 as i64 - o, seen.first.1, 0));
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
            if anchor.is_none() && seen.hits > 0 && !seen.skipped {
                anchor = Some((seen.first.0 as i64 - o, seen.first.1, 0));
            }
            found += (seen.hits > 0) as u64;
            self.finish_window(wi, out);
        }
        found
    }

    /// Prefetch for the minimisers ahead whatever the size of the index.
    pub fn force_lookahead(&mut self) {
        self.large = true;
    }

    /// Report no hit of a window that has more than `max` of them (a position
    /// matched by several shapes counts once per shape), as if it had none.
    /// For read mapping, where a window in a repeat says little and its
    /// position lists would take most of the time: they are not read. Such
    /// windows are in the returned number of windows with a hit, and
    /// [`Self::skipped`] counts them. `None`: no limit.
    pub fn set_max_hits(&mut self, max: Option<u64>) {
        self.max_hits = max.unwrap_or(NO_LIMIT);
    }

    /// For [`Self::query`] and [`Self::query_shift`]: report the last-level
    /// hits of a shape set one per shape and strand of
    /// a position, not joined into one hit with all its shapes (hits of the
    /// other levels are joined as always). For callers that treat every
    /// shape of a hit separately anyway.
    pub fn set_unmerged(&mut self, on: bool) {
        self.unmerged = on;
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
    /// The windows prepared by [`Self::query`] ([`prepare`]).
    block: Vec<Prepared<W>>,
    /// The first level is large enough for prefetching (`PREFETCH_MIN_BITS`).
    large: bool,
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
            block: vec![Prepared::NONE; BLOCK],
            large: idx.levels.first().is_some_and(|l| l.r.bit_size() > PREFETCH_MIN_BITS),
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
    /// With `AHEAD`, the first-level minimiser comes from `pre`.
    #[inline(always)]
    fn search<const AHEAD: bool>(&mut self, pre: &Prepared<W>) -> (bool, Option<Anchor<W>>) {
        let idx = self.idx;
        let q = &self.q;
        for l in 0..self.levels.len() {
            let level = &idx.levels[l];
            let c = &mut self.levels[l];
            if AHEAD && l == 0 {
                c.st = pre.st;
            } else if c.rolling {
                min_update(&level.mp, q.kernel, q.kernel_rc, &mut c.st);
            } else {
                c.st = min_find(&level.mp, q.kernel, q.kernel_rc);
                c.rolling = true;
            }
            let v = c.st.value;
            let bucket = if v == c.current {
                Some((c.offsets[0] as usize, c.n))
            } else if v != c.current_neg {
                let rank = if AHEAD && l == 0 { level.r.contains_from(v, pre.bucket) } else { level.r.contains(v) };
                rank.map(|rank| {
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
        match self.extend(v, rc) {
            Some(h) => Some(h),
            None => self.search_kmer::<false>(v, rc, &Prepared::NONE),
        }
    }

    /// Looks up all k-mers of a query sequence given as ranks, and calls
    /// `hit(position in the query, hit)` for those present.
    #[inline]
    pub fn query(&mut self, ranks: &[u8], mut hit: impl FnMut(usize, KmerHit)) {
        self.reset();
        if self.large {
            return self.query_ahead(ranks, hit);
        }
        for (i, (v, rc)) in crate::word::windows::<W>(ranks, self.idx.geo.window).enumerate() {
            if let Some(h) = self.lookup(v, rc) {
                hit(i, h);
            }
        }
    }

    /// [`Self::query`] on a large index: the k-mers to be searched are
    /// prepared in blocks and their minimisers prefetched. A k-mer found by
    /// extension needs no minimiser, so a block is prepared only when a
    /// search is due, and is short after a hit: it doubles in length as long
    /// as nothing is found.
    #[inline(never)]
    fn query_ahead(&mut self, ranks: &[u8], mut hit: impl FnMut(usize, KmerHit)) {
        const FIRST: usize = 8;
        let idx = self.idx;
        let k = idx.geo.window;
        let total = (ranks.len() + 1).saturating_sub(k as usize);
        let mut block = std::mem::take(&mut self.block);
        // block[i - start] is k-mer i, for i < end
        let (mut start, mut end, mut len) = (0, 0, FIRST);
        for (i, (v, rc)) in crate::word::windows::<W>(ranks, k).enumerate() {
            let mut found = self.extend(v, rc);
            if found.is_none() {
                if i >= end {
                    (start, end) = (i, total.min(i + len));
                    prepare(idx, &mut crate::word::windows(&ranks[i..], k), &mut MinState::default(), &mut block[..end - i]);
                    len = BLOCK.min(2 * len);
                }
                found = self.search_kmer::<true>(v, rc, &block[i - start]);
            }
            if let Some(h) = found {
                hit(i, h);
                len = FIRST;
            }
        }
        self.block = block;
    }

    /// Prefetch whatever the size of the index.
    pub fn force_lookahead(&mut self) {
        self.large = true;
    }

    /// The k-mer continues the previous hit by one base.
    #[inline(always)]
    fn extend(&mut self, v: W, rc: W) -> Option<KmerHit> {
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
        None
    }

    /// Searches a k-mer that [`Self::extend`] did not find.
    #[inline(always)]
    fn search_kmer<const AHEAD: bool>(&mut self, v: W, rc: W, pre: &Prepared<W>) -> Option<KmerHit> {
        let idx = self.idx;
        let l = idx.geo.window;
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
        let (hit, a) = self.search::<AHEAD>(pre);
        self.anchor = a;
        if let Some(a) = a {
            return Some(self.hit_of(&a));
        }
        if !hit {
            return None;
        }
        // last-level hit: fetch its position (requires `loc`)
        self.buf.clear();
        idx.locate_last::<false, _>(&self.q, 0, NO_LIMIT, &mut Collect(&mut self.buf));
        let h = *self.buf.first()?;
        let (seq_id, s, e) = idx.text.locate(h.pos);
        let text_pos = if h.forward { h.pos + l as u64 - 1 } else { h.pos };
        let win = idx.text.window(h.pos, l);
        let a = Anchor { forward: h.forward, seq_id, text_pos, seq_start: s, seq_end: e, win };
        self.anchor = Some(a);
        Some(self.hit_of(&a))
    }
}
