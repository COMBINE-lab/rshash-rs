//! Shape queries over a *unitig* index, reported in reference coordinates.
//!
//! The index text is a set of unitigs of a compacted de Bruijn graph of order
//! `k` (or any set of strings that tiles the references with overlaps of
//! `k - 1` bases), and a [`Tiling`] lists where each unitig occurs in the
//! references. A hit in a unitig is *projected* through every occurrence of
//! that unitig.
//!
//! # Exactness
//!
//! * Every hit reported is a true reference occurrence, for any shape: a
//!   unitig occurs as a whole in a reference, so all its substrings do.
//! * Every reference occurrence is reported if the span of every shape is at
//!   most `k` bases: a reference window of at most `k` bases lies within one
//!   `k`-mer and therefore within one tile. Occurrences of longer shapes that
//!   cross a unitig junction are missed (they need a walk across unitigs).
//!
//! # Units
//!
//! Projection works on *shape occurrences* ([`ShapeOcc`]) rather than on
//! kernel-anchored [`Hit`]s. A window groups the placements of all shapes
//! around one kernel, and which `K` bases of a shape's longest run serve as
//! kernel depends on the strand of the match, so a hit seen through a
//! reverse-oriented tile would change windows. An occurrence, the span of one
//! shape in the query and in the text, has the same meaning on both strands.
//!
//! One reference occurrence is found once per tile containing its span: a
//! span inside the `k - 1` bases two adjacent tiles share is found in both
//! unitigs, and the spans of two shapes around one kernel may lie in different
//! tiles. [`UnitigLocate`] reports it through the leftmost such tile only.

use crate::index::RsHash;
use crate::query::{Hit, KmerStream, StreamingLocate, UniqueRuns, UniqueWindows};
use crate::word::KmerWord;

/// An occurrence of one shape: the query bases `[query_pos, query_pos + len)`
/// match the text span starting at global position `pos`, or its reverse
/// complement (`!forward`). For contiguous k-mers `shape` is 0.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct ShapeOcc {
    pub shape: u32,
    pub query_pos: usize,
    pub pos: u64,
    pub forward: bool,
}

/// One occurrence of a unitig in a reference: the unitig (`forward`) or its
/// reverse complement starts at base `pos` of reference `ref_id`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Tile {
    pub ref_id: u32,
    pub pos: u64,
    pub forward: bool,
}

/// Where each unitig (sequence of the index text, by id) occurs in the references.
pub trait Tiling {
    fn tiles(&self, unitig: usize, f: &mut dyn FnMut(Tile));

    /// Counting: compute the reference position of every occurrence of
    /// `unitig`, for a hit at `offset` from the start of the unitig in forward
    /// tiles and `rev_offset` in reversed ones. Returns the number of
    /// positions and their (wrapping) sum, without storing them.
    fn sum_positions(&self, unitig: usize, offset: u64, rev_offset: u64) -> (u64, u64) {
        let (mut n, mut acc) = (0u64, 0u64);
        self.tiles(unitig, &mut |t: Tile| {
            n += 1;
            acc = acc.wrapping_add(t.pos + if t.forward { offset } else { rev_offset });
        });
        (n, acc)
    }

    /// First hint that the occurrences of `unitig` are read soon
    /// ([`Self::sum_positions`]): where its list is.
    #[inline(always)]
    fn prefetch_bounds(&self, _unitig: usize) {}

    /// Second hint, once the first has had time to load: the list.
    #[inline(always)]
    fn prefetch(&self, _unitig: usize) {}
}

/// A [`Tiling`] held in memory.
#[derive(Clone, Debug, Default)]
pub struct VecTiling {
    /// `tiles[starts[u]..starts[u + 1]]` are the occurrences of unitig `u`.
    starts: Vec<usize>,
    tiles: Vec<Tile>,
}

impl VecTiling {
    /// From `(unitig, tile)` pairs for `num_unitigs` unitigs.
    pub fn new(num_unitigs: usize, mut occurrences: Vec<(usize, Tile)>) -> Self {
        occurrences.sort_unstable();
        let mut starts = vec![0usize; num_unitigs + 1];
        for &(u, _) in &occurrences {
            starts[u + 1] += 1;
        }
        for u in 0..num_unitigs {
            starts[u + 1] += starts[u];
        }
        Self { starts, tiles: occurrences.into_iter().map(|x| x.1).collect() }
    }

    pub fn num_tiles(&self) -> usize {
        self.tiles.len()
    }
}

impl Tiling for VecTiling {
    fn tiles(&self, unitig: usize, f: &mut dyn FnMut(Tile)) {
        for &t in &self.tiles[self.starts[unitig]..self.starts[unitig + 1]] {
            f(t);
        }
    }
}

/// A [`Tiling`] laid out for projection. The occurrences of a unitig are
/// its forward ones followed by its reversed ones, so the orientation is
/// not stored per occurrence and a hit adds one offset to a whole run. The
/// positions are 32-bit words (16 to a cache line, added without
/// unpacking); the references are kept apart, bit-packed, and not touched
/// when only positions are asked for.
#[derive(Clone, Debug)]
pub struct SplitTiling {
    /// For unitig `u`, entries `2u`, `2u + 1` and `2u + 2`: where its forward
    /// occurrences start, where its reversed ones start, and where they end.
    bounds: crate::bits::CompactVec,
    pos: Vec<u32>,
    refs: crate::bits::CompactVec,
}

impl SplitTiling {
    /// The occurrences of the `num_unitigs` unitigs of `tiling` in
    /// `num_refs` references. `None` if a position does not fit in 32 bits.
    pub fn new(tiling: &impl Tiling, num_unitigs: usize, num_refs: usize) -> Option<Self> {
        let width = |n: u64| (64 - n.leading_zeros()).max(1);
        let (mut bounds, mut pos, mut refs) = (Vec::with_capacity(2 * num_unitigs + 1), Vec::new(), Vec::new());
        let mut rev: Vec<Tile> = Vec::new();
        let mut ok = true;
        for u in 0..num_unitigs {
            bounds.push(pos.len() as u64);
            rev.clear();
            tiling.tiles(u, &mut |t: Tile| {
                ok &= t.pos <= u32::MAX as u64;
                if t.forward {
                    pos.push(t.pos as u32);
                    refs.push(t.ref_id as u64);
                } else {
                    rev.push(t);
                }
            });
            bounds.push(pos.len() as u64);
            pos.extend(rev.iter().map(|t| t.pos as u32));
            refs.extend(rev.iter().map(|t| t.ref_id as u64));
        }
        bounds.push(pos.len() as u64);
        ok.then(|| Self {
            bounds: crate::bits::CompactVec::from_slice(&bounds, width(pos.len() as u64)),
            // a fresh allocation of the final size (see `io::Reader::vec_u64`)
            pos: pos.as_slice().to_vec(),
            refs: crate::bits::CompactVec::from_slice(&refs, width(num_refs.saturating_sub(1) as u64)),
        })
    }

    pub fn num_tiles(&self) -> usize {
        self.pos.len()
    }

    /// Size in bits.
    pub fn bit_size(&self) -> usize {
        self.bounds.bit_size() + 32 * self.pos.len() + self.refs.bit_size()
    }

    #[inline(always)]
    fn bounds(&self, unitig: usize) -> (usize, usize, usize) {
        let b = &self.bounds;
        if b.width() <= 57 {
            return (
                b.get_narrow(2 * unitig) as usize,
                b.get_narrow(2 * unitig + 1) as usize,
                b.get_narrow(2 * unitig + 2) as usize,
            );
        }
        (b.get(2 * unitig) as usize, b.get(2 * unitig + 1) as usize, b.get(2 * unitig + 2) as usize)
    }
}

impl Tiling for SplitTiling {
    fn tiles(&self, unitig: usize, f: &mut dyn FnMut(Tile)) {
        let (s, m, e) = self.bounds(unitig);
        for i in s..e {
            f(Tile { ref_id: self.refs.get(i) as u32, pos: self.pos[i] as u64, forward: i < m });
        }
    }

    #[inline]
    fn sum_positions(&self, unitig: usize, offset: u64, rev_offset: u64) -> (u64, u64) {
        let (s, m, e) = self.bounds(unitig);
        // a position in a reference fits in 32 bits, as the tile starts do
        let (off, rev_off) = (offset as u32, rev_offset as u32);
        if e - s <= 8 {
            // most unitigs occur a few times: no vector loop to set up
            let mut acc = 0u32;
            for i in s..e {
                // SAFETY: the bounds are indices into `pos`
                let p = unsafe { *self.pos.get_unchecked(i) };
                acc = acc.wrapping_add(p.wrapping_add(if i < m { off } else { rev_off }));
            }
            return ((e - s) as u64, acc as u64);
        }
        let sum = |xs: &[u32], off: u32| xs.iter().fold(0u32, |a, &p| a.wrapping_add(p.wrapping_add(off)));
        let acc = sum(&self.pos[s..m], off).wrapping_add(sum(&self.pos[m..e], rev_off));
        ((e - s) as u64, acc as u64)
    }

    #[inline(always)]
    fn prefetch_bounds(&self, unitig: usize) {
        self.bounds.prefetch(2 * unitig);
    }

    #[inline(always)]
    fn prefetch(&self, unitig: usize) {
        let (s, _, e) = self.bounds(unitig);
        let base = self.pos.as_ptr() as *const u8;
        for line in 0..4 {
            if s + 16 * line < e {
                crate::bits::prefetch_ptr(base.wrapping_add(4 * s + 64 * line));
            }
        }
    }
}

/// A shape occurrence in reference coordinates: the query bases
/// `[query_pos, query_pos + len)` match the reference span starting at base
/// `pos` of reference `ref_id`, or its reverse complement (`!forward`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct RefOcc {
    pub ref_id: u32,
    pub forward: bool,
    pub pos: u64,
    pub query_pos: usize,
    pub shape: u32,
}

impl<W: KmerWord> RsHash<W> {
    /// Span in bases of shape `shape` (the k-mer length for contiguous k-mers).
    pub fn shape_span(&self, shape: u32) -> u32 {
        match &self.geo.shapes {
            None => self.geo.window,
            Some(s) => s.shapes[shape as usize].shape.length,
        }
    }

    /// The shape occurrences of a hit of the query window whose kernel is at
    /// `kernel_pos` of the query (as reported by the streaming engines).
    #[inline]
    pub fn occurrences(&self, kernel_pos: usize, hit: &Hit, mut f: impl FnMut(ShapeOcc)) {
        if self.shapes.is_empty() {
            f(ShapeOcc { shape: 0, query_pos: kernel_pos, pos: hit.pos, forward: hit.forward });
            return;
        }
        let o = self.geo.overlap as i64;
        let l = self.geo.window as i64;
        // window starts in the query and in the text
        let (qs, ts) = (kernel_pos as i64 - o, hit.pos as i64 - o);
        for (i, sh) in self.shapes.iter().enumerate() {
            if (hit.shapes >> i) & 1 == 0 {
                continue;
            }
            // the reverse placement is compared on the reverse complement of
            // the query window, so in query order it starts at L - rev_end
            let (q_off, t_off) = if hit.forward {
                (sh.start as i64, sh.start as i64)
            } else {
                (l - sh.rev_end as i64, sh.rev_start as i64)
            };
            f(ShapeOcc {
                shape: i as u32,
                query_pos: (qs + q_off) as usize,
                pos: (ts + t_off) as u64,
                forward: hit.forward,
            });
        }
    }

    /// Project a shape occurrence in a unitig through every reference
    /// occurrence of that unitig.
    #[inline]
    pub fn project(&self, tiling: &impl Tiling, occ: &ShapeOcc, mut f: impl FnMut(RefOcc)) {
        let (unitig, start, end) = self.text.locate(occ.pos);
        let offset = occ.pos - start;
        let span = self.shape_span(occ.shape) as u64;
        debug_assert!(occ.pos + span <= end);
        tiling.tiles(unitig, &mut |t: Tile| {
            let (pos, forward) = if t.forward {
                (t.pos + offset, occ.forward)
            } else {
                // the span seen from the other end of the unitig
                (t.pos + (end - start) - offset - span, !occ.forward)
            };
            f(RefOcc { ref_id: t.ref_id, forward, pos, query_pos: occ.query_pos, shape: occ.shape });
        });
    }
}

/// The unique windows of a unitig index, as bit vectors or as runs.
#[derive(Clone, Copy)]
pub enum Unique<'a> {
    Bits(&'a UniqueWindows),
    Runs(&'a UniqueRuns),
}

/// The occurrences of one unitig, decoded.
struct TileCache {
    enabled: bool,
    unitig: usize,
    tiles: Vec<Tile>,
}

impl TileCache {
    #[inline(always)]
    fn get(&mut self, tiling: &impl Tiling, unitig: usize) -> &[Tile] {
        if self.unitig != unitig || !self.enabled {
            self.tiles.clear();
            let tiles = &mut self.tiles;
            tiling.tiles(unitig, &mut |t: Tile| tiles.push(t));
            self.unitig = unitig;
        }
        &self.tiles
    }
}

/// The word a [`Climb`] keeps of each value. `u32` in use; `u8` makes the
/// wrap-around frequent enough to test on small inputs.
pub trait Low: Copy + Ord + std::fmt::Debug {
    const BITS: u32;
    const MAX: Self;
    fn low(x: u64) -> Self;
    fn wide(self) -> u64;
}

impl Low for u32 {
    const BITS: u32 = 32;
    const MAX: Self = u32::MAX;
    #[inline(always)]
    fn low(x: u64) -> Self {
        x as u32
    }
    #[inline(always)]
    fn wide(self) -> u64 {
        self as u64
    }
}

impl Low for u8 {
    const BITS: u32 = 8;
    const MAX: Self = u8::MAX;
    #[inline(always)]
    fn low(x: u64) -> Self {
        x as u8
    }
    #[inline(always)]
    fn wide(self) -> u64 {
        self as u64
    }
}

/// A non-decreasing sequence of any magnitude in one word per value: the
/// low bits of each value, and for every multiple of `2^BITS` the index of
/// the first value that reaches it. A sequence below `2^BITS` has no such
/// index and reads as a plain array; a longer one has one index per
/// `2^BITS` of its range, a handful of words.
#[derive(Clone, Debug)]
struct Climb<W> {
    low: Vec<W>,
    /// `breaks[h - 1]`: the first index whose value is at least `h << BITS`.
    breaks: Vec<usize>,
    /// Number of values (the array may be padded past them).
    len: usize,
}

impl<W: Low> Climb<W> {
    fn new(values: impl Iterator<Item = u64>, pad: usize) -> Self {
        let (mut low, mut breaks) = (Vec::new(), Vec::new());
        for (i, x) in values.enumerate() {
            while (x >> W::BITS) as usize > breaks.len() {
                breaks.push(i);
            }
            low.push(W::low(x));
        }
        let len = low.len();
        // a fresh allocation of the final size (see `io::Reader::vec_u64`)
        let mut grown = low;
        let mut low = Vec::with_capacity(len + pad);
        low.extend_from_slice(&grown);
        grown = Vec::new();
        let _ = grown;
        low.extend(std::iter::repeat_n(W::MAX, pad));
        Self { low, breaks, len }
    }

    /// Whether every value is below `2^BITS`.
    #[inline(always)]
    fn plain(&self) -> bool {
        self.breaks.is_empty()
    }

    /// The number of values below `h << BITS`.
    #[inline(always)]
    fn below(&self, h: usize) -> usize {
        if h == 0 { 0 } else { self.breaks.get(h - 1).copied().unwrap_or(self.len) }
    }

    #[inline(always)]
    fn get(&self, i: usize) -> u64 {
        let high = self.breaks.iter().filter(|&&b| b <= i).count() as u64;
        (high << W::BITS) | self.low[i].wide()
    }

    fn bit_size(&self) -> usize {
        W::BITS as usize * self.low.len() + 64 * self.breaks.len()
    }
}

/// The unitig containing a text position, by a table: the unitig at every
/// 256th position and the starts of all unitigs, a 32-bit word each. Two
/// loads and a short scan instead of a predecessor query in the compressed
/// bounds of the text, which costs several dependent steps per hit.
///
/// Neither the text nor the number of unitigs is limited to 32 bits (see
/// [`Climb`]); below that the table is two plain arrays.
#[derive(Clone, Debug)]
pub struct UnitigStarts<W = u32> {
    /// The last unitig starting at or before position `256 i`.
    sample: Climb<W>,
    /// Start of every unitig and the end of the last.
    starts: Climb<W>,
}

impl<W: Low> UnitigStarts<W> {
    const SHIFT: u32 = 8;

    /// `None` for an empty text.
    pub fn new(text: &crate::text::Text) -> Option<Self> {
        let n = text.num_sequences();
        if n == 0 {
            return None;
        }
        let end = text.end();
        // eight words can be read after any unitig; the padding is past
        // the values, so it is never taken for a start
        let starts = Climb::new((0..n).map(|u| text.sequence_bounds(u).0).chain([end]), 8);
        let mut u = 0usize;
        let sample = Climb::new(
            (0..=(end >> Self::SHIFT)).map(|i| {
                while u + 1 < n && text.sequence_bounds(u + 1).0 <= i << Self::SHIFT {
                    u += 1;
                }
                u as u64
            }),
            0,
        );
        Some(Self { sample, starts })
    }

    /// Size in bits.
    pub fn bit_size(&self) -> usize {
        self.sample.bit_size() + self.starts.bit_size()
    }

    /// First hint that [`Self::locate`]`(pos)` is asked soon.
    #[inline(always)]
    pub fn prefetch_sample(&self, pos: u64) {
        crate::bits::prefetch_ptr(self.sample.low.as_ptr().wrapping_add((pos >> Self::SHIFT) as usize));
    }

    /// Second hint, once the first has had time to load.
    #[inline(always)]
    pub fn prefetch_starts(&self, pos: u64) {
        let u = self.sample.get((pos >> Self::SHIFT) as usize) as usize;
        crate::bits::prefetch_ptr(self.starts.low.as_ptr().wrapping_add(u));
    }

    /// As [`crate::text::Text::locate`]: the unitig containing `pos` and its bounds.
    #[inline(always)]
    pub fn locate(&self, pos: u64) -> (usize, u64, u64) {
        let p = W::low(pos);
        let mut u = self.sample.get((pos >> Self::SHIFT) as usize) as usize;
        // the starts are increasing: the number of the next eight that are
        // at most `pos` is how far to go, without a branch per unitig (a
        // unitig of a de Bruijn graph of order k has at least k bases, so
        // more than eight start within 256 bases only for k < 32)
        let next: &[W; 8] = self.starts.low[u + 1..u + 9].try_into().unwrap();
        if self.starts.plain() && pos < W::MAX.wide() {
            u += next.iter().filter(|&&s| s <= p).count();
            while self.starts.low[u + 1] <= p {
                u += 1;
            }
            return (u, self.starts.low[u].wide(), self.starts.low[u + 1].wide());
        }
        // starts before index `lo` are below the 2^BITS range of `pos` and
        // so before it; those from `hi` on are above it; between, the low
        // words decide
        let h = (pos >> W::BITS) as usize;
        let (lo, hi) = (self.starts.below(h), self.starts.below(h + 1));
        let reached = |j: usize, s: W| (j < lo) | ((j < hi) & (s <= p));
        u += next.iter().enumerate().filter(|&(i, &s)| reached(u + 1 + i, s)).count();
        while reached(u + 1, self.starts.low[u + 1]) {
            u += 1;
        }
        (u, self.starts.get(u), self.starts.get(u + 1))
    }
}

/// Streaming locate over a unitig index, in reference coordinates.
///
/// A reference span of fewer than `k` bases can lie in several tiles, in the
/// `k - 1` bases adjacent tiles share. It is reported through the leftmost
/// tile containing it only: an occurrence is skipped if it ends within the
/// first `k - 1` bases of its tile (in reference direction) and that tile
/// has a predecessor. So no occurrence is reported twice, without sorting.
pub struct UnitigLocate<'a, W: KmerWord, T: Tiling> {
    idx: &'a RsHash<W>,
    tiling: &'a T,
    engine: StreamingLocate<'a, W>,
    /// Contiguous k-mers of the graph's order: every k-mer is at one place in
    /// the unitigs, so the extending lookup finds it (the "locate via lookup"
    /// of a de Bruijn graph); `None` otherwise.
    kmers: Option<KmerStream<'a, W>>,
    /// Ranks of the current query (k-mer route).
    ranks: Vec<u8>,
    /// The occurrences of the unitig of the last hit: consecutive hits are
    /// mostly in one unitig.
    cache: TileCache,
    /// Text position to unitig, by a table (`None`: by the bounds of the text).
    starts: Option<UnitigStarts>,
    /// The hits of a window for counting: unitig, offsets in forward and in
    /// reversed tiles, matching shapes.
    batch: Vec<(usize, u64, u64, u64)>,
    /// Bases adjacent tiles share (`k - 1`).
    overlap: u64,
    /// Whether some shape is short enough to lie in an overlap.
    may_repeat: bool,
    /// Tiles `(ref_id, pos)` with `pos > 0` that no earlier tile overlaps
    /// (after stretches the graph does not cover).
    orphans: std::collections::HashSet<(u32, u64)>,
    /// Shift closure ([`StreamingLocate::query_shift`]) if set.
    unique: Option<Unique<'a>>,
}

impl<'a, W: KmerWord, T: Tiling> UnitigLocate<'a, W, T> {
    /// `k` is the order of the graph: adjacent tiles share `k - 1` bases.
    pub fn new(idx: &'a RsHash<W>, tiling: &'a T, k: usize) -> Self {
        let overlap = k as u64 - 1;
        let n = if idx.shapes.is_empty() { 1 } else { idx.shapes.len() as u32 };
        let may_repeat = (0..n).any(|s| idx.shape_span(s) as u64 <= overlap);
        let mut orphans = std::collections::HashSet::new();
        if may_repeat {
            let text = idx.text();
            let mut all: Vec<(u32, u64, u64)> = Vec::new();
            for u in 0..text.num_sequences() {
                let (s, e) = text.sequence_bounds(u);
                tiling.tiles(u, &mut |t: Tile| all.push((t.ref_id, t.pos, t.pos + (e - s))));
            }
            all.sort_unstable();
            // furthest end of the earlier tiles of the same reference
            let (mut cur, mut reach) = (u32::MAX, 0u64);
            for &(r, pos, end) in &all {
                if r != cur {
                    (cur, reach) = (r, 0);
                }
                if pos > 0 && reach < pos + overlap {
                    orphans.insert((r, pos));
                }
                reach = reach.max(end);
            }
        }
        let kmers = (idx.shapes.is_empty() && idx.geo.window as usize == k && idx.has_lookup() && idx.has_locate())
            .then(|| KmerStream::new(idx));
        Self {
            idx,
            tiling,
            engine: idx.streaming_locate(),
            kmers,
            ranks: Vec::new(),
            cache: TileCache {
                enabled: true,
                unitig: usize::MAX,
                tiles: Vec::new(),
            },
            starts: UnitigStarts::new(idx.text()),
            batch: Vec::new(),
            overlap,
            may_repeat,
            orphans,
            unique: None,
        }
    }

    /// Decode the occurrences of a unitig once for consecutive hits in it
    /// (default) or for every hit.
    pub fn set_cache(&mut self, on: bool) {
        self.cache.enabled = on;
    }

    /// Use shift closure with the unique windows of the unitig index
    /// ([`RsHash::unique_windows`]) instead of searching every window.
    pub fn set_unique(&mut self, unique: Option<Unique<'a>>) {
        self.unique = unique;
    }

    /// Size in bits of the table from text positions to unitigs (0 if the
    /// bounds of the text are used).
    pub fn starts_bit_size(&self) -> usize {
        self.starts.as_ref().map_or(0, |s| s.bit_size())
    }

    /// Makes the position table take the route of a text past 2^32, for
    /// timing that route on a small one. The answers do not change.
    #[doc(hidden)]
    pub fn force_general_starts(&mut self) {
        if let Some(s) = &mut self.starts {
            for c in [&mut s.sample, &mut s.starts] {
                if c.breaks.is_empty() {
                    c.breaks.push(c.len);
                }
            }
        }
    }

    /// Windows resolved by shifting and windows searched (shift closure).
    pub fn shift_stats(&self) -> (u64, u64) {
        (self.engine.shifted, self.engine.searched)
    }

    /// Counting only, as the locate benchmark of upstream RSHash does on a
    /// reference text: every reference position of a hit is computed (the
    /// position of the kernel, passed through `black_box`) but not stored,
    /// and counted once per matching shape. Returns the number of query
    /// windows with at least one hit and the number of reference occurrences,
    /// the same numbers a locate on an index of the references counts.
    pub fn count(&mut self, seq: &[u8]) -> (u64, u64) {
        let (idx, tiling, overlap, may_repeat) = (self.idx, self.tiling, self.overlap, self.may_repeat);
        if let Some(ks) = self.kmers.as_mut().filter(|_| self.unique.is_none()) {
            // one place per k-mer in the unitigs: lookup, extended along the unitig
            let k = idx.geo.window;
            self.ranks.clear();
            self.ranks.extend(seq.iter().map(|&c| crate::alphabet::rank(c)));
            ks.reset();
            let (mut found, mut total) = (0u64, 0u64);
            for (v, rc) in crate::word::windows::<W>(&self.ranks, k) {
                let Some(h) = ks.lookup(v, rc) else { continue };
                found += 1;
                let (n, acc) = tiling.sum_positions(h.seq_id, h.pos - h.seq_start, h.seq_end - h.pos - k as u64);
                std::hint::black_box(acc);
                total += n;
            }
            return (found, total);
        }
        let orphans = &self.orphans;
        let cache = &mut self.cache;
        let mut total = 0u64;
        let batch = &mut self.batch;
        let starts = self.starts.as_ref();
        // bounds of the unitig of the last hit
        let mut last = (usize::MAX, 0u64, 0u64);
        let mut f = |kernel_pos: usize, hits: &[Hit]| {
            // A window in a repeat has hits in many unitigs, each a few
            // dependent cache misses away. The hits are resolved first and
            // their occurrence lists prefetched, then read.
            batch.clear();
            let staged = hits.len() > 1;
            if let (true, Some(s)) = (staged, starts) {
                for hit in hits {
                    s.prefetch_sample(hit.pos);
                }
                for hit in hits {
                    s.prefetch_starts(hit.pos);
                }
            }
            for hit in hits {
                if hit.pos < last.1 || hit.pos >= last.2 {
                    last = match starts {
                        Some(s) => s.locate(hit.pos),
                        None => idx.text.locate(hit.pos),
                    };
                }
                let (unitig, start, end) = last;
                let (offset, len) = (hit.pos - start, end - start);
                // shapes that may also lie in the preceding tile, for forward
                // and for reversed tiles
                let (mut all, mut fwd_rep, mut rev_rep) = (0u64, 0u64, 0u64);
                if may_repeat {
                    idx.occurrences(kernel_pos, hit, |occ| {
                        let span = idx.shape_span(occ.shape) as u64;
                        let off = occ.pos - start;
                        all += 1;
                        fwd_rep += (off + span <= overlap) as u64;
                        rev_rep += (len - off <= overlap) as u64;
                    });
                } else {
                    all = if idx.shapes.is_empty() { 1 } else { hit.shapes.count_ones() as u64 };
                }
                if fwd_rep + rev_rep == 0 {
                    if staged {
                        tiling.prefetch_bounds(unitig);
                    }
                    batch.push((unitig, offset, len - offset, all));
                    continue;
                }
                let tiles = cache.get(tiling, unitig);
                for t in tiles {
                    let (pos, rep) =
                        if t.forward { (t.pos + offset, fwd_rep) } else { (t.pos + len - offset, rev_rep) };
                    std::hint::black_box(pos);
                    total +=
                        if rep > 0 && t.pos > 0 && !orphans.contains(&(t.ref_id, t.pos)) { all - rep } else { all };
                }
            }
            if batch.len() > 1 {
                for b in batch.iter() {
                    tiling.prefetch(b.0);
                }
            }
            for &(unitig, offset, rev_offset, all) in batch.iter() {
                let (n, acc) = tiling.sum_positions(unitig, offset, rev_offset);
                std::hint::black_box(acc);
                total += all * n;
            }
        };
        // every shape of a hit is counted by itself
        self.engine.set_unmerged(self.unique.is_none());
        let found = match self.unique {
            Some(Unique::Bits(u)) => self.engine.query_shift(seq, u, &mut f),
            Some(Unique::Runs(u)) => self.engine.query_shift(seq, u, &mut f),
            None => self.engine.query(seq, &mut f),
        };
        (found, total)
    }

    /// All reference occurrences of the shapes in `seq` (ASCII), appended to
    /// `out`, each once, in no particular order. Returns the number of query
    /// windows with at least one hit.
    pub fn query(&mut self, seq: &[u8], out: &mut Vec<RefOcc>) -> u64 {
        self.engine.set_unmerged(false);
        let (idx, tiling, overlap, may_repeat) = (self.idx, self.tiling, self.overlap, self.may_repeat);
        if let Some(ks) = self.kmers.as_mut().filter(|_| self.unique.is_none()) {
            let k = idx.geo.window;
            self.ranks.clear();
            self.ranks.extend(seq.iter().map(|&c| crate::alphabet::rank(c)));
            ks.reset();
            let mut found = 0u64;
            for (query_pos, (v, rc)) in crate::word::windows::<W>(&self.ranks, k).enumerate() {
                let Some(h) = ks.lookup(v, rc) else { continue };
                found += 1;
                let offset = h.pos - h.seq_start;
                let rev_offset = h.seq_end - h.pos - k as u64;
                out.extend(self.cache.get(tiling, h.seq_id).iter().map(|t| {
                    let (off, forward) = if t.forward { (offset, h.forward) } else { (rev_offset, !h.forward) };
                    RefOcc { ref_id: t.ref_id, forward, pos: t.pos + off, query_pos, shape: 0 }
                }));
            }
            return found;
        }
        let orphans = &self.orphans;
        let mut f = |kernel_pos: usize, hits: &[Hit]| {
            for hit in hits {
                idx.occurrences(kernel_pos, hit, |occ| {
                    let (unitig, start, end) = idx.text.locate(occ.pos);
                    let offset = occ.pos - start;
                    let span = idx.shape_span(occ.shape) as u64;
                    let len = end - start;
                    // distance of the span from the tile's left end in the
                    // reference, for forward and for reversed tiles
                    let rev_offset = len - offset - span;
                    let (fwd_dup, rev_dup) =
                        (may_repeat && offset + span <= overlap, may_repeat && rev_offset + span <= overlap);
                    tiling.tiles(unitig, &mut |t: Tile| {
                        let (off, forward, dup) = if t.forward {
                            (offset, occ.forward, fwd_dup)
                        } else {
                            (rev_offset, !occ.forward, rev_dup)
                        };
                        if dup && t.pos > 0 && !orphans.contains(&(t.ref_id, t.pos)) {
                            return;
                        }
                        out.push(RefOcc {
                            ref_id: t.ref_id,
                            forward,
                            pos: t.pos + off,
                            query_pos: occ.query_pos,
                            shape: occ.shape,
                        });
                    });
                });
            }
        };
        match self.unique {
            Some(Unique::Bits(u)) => self.engine.query_shift(seq, u, &mut f),
            Some(Unique::Runs(u)) => self.engine.query_shift(seq, u, &mut f),
            None => self.engine.query(seq, &mut f),
        }
    }
}

#[cfg(test)]
mod starts_tests {
    use super::*;

    /// With 8-bit words the positions wrap every 256 bases and the unitig
    /// numbers every 256 unitigs, and long unitigs skip whole ranges.
    #[test]
    fn narrow_words_locate_as_the_text_does() {
        let mut s = 0x2545f4914f6cdd1du64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        let seqs: Vec<Vec<u8>> = (0..1500)
            .map(|i| {
                let len = if i % 97 == 0 { 700 + next() % 900 } else { 1 + next() % 60 };
                (0..len).map(|_| b"ACGT"[(next() % 4) as usize]).collect()
            })
            .collect();
        let text = crate::text::Text::from_sequences(&seqs);
        let narrow = UnitigStarts::<u8>::new(&text).unwrap();
        let wide = UnitigStarts::<u32>::new(&text).unwrap();
        assert!(!narrow.sample.plain() && !narrow.starts.plain() && wide.starts.plain());
        for pos in text.sequence_bounds(0).0..text.end() {
            assert_eq!(narrow.locate(pos), text.locate(pos), "position {pos}");
            assert_eq!(wide.locate(pos), text.locate(pos), "position {pos}");
        }
    }
}
