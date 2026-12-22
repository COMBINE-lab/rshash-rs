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
use crate::text::Text;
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
    #[inline(always)]
    pub fn occurrences(&self, kernel_pos: usize, hit: &Hit, mut f: impl FnMut(ShapeOcc)) {
        if self.shapes.is_empty() {
            f(ShapeOcc { shape: 0, query_pos: kernel_pos, pos: hit.pos, forward: hit.forward });
            return;
        }
        let o = self.geo.overlap as i64;
        let l = self.geo.window as i64;
        // window starts in the query and in the text
        let (qs, ts) = (kernel_pos as i64 - o, hit.pos as i64 - o);
        let mut left = hit.shapes as u32 & ((1u32 << self.shapes.len()) - 1);
        while left != 0 {
            let i = left.trailing_zeros() as usize;
            left &= left - 1;
            let sh = &self.shapes[i];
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

/// A word of an occurrence list: 32 bits if the references together have
/// fewer than 2^32 bases, 64 bits otherwise.
pub trait Word: Copy + Default + Send + Sync + 'static {
    fn from_u64(x: u64) -> Self;
    fn to_u64(self) -> u64;
    /// Wrapping sum.
    fn plus(self, other: Self) -> Self;
    /// Wrapping sum of `x + delta` over `xs`.
    #[inline(always)]
    fn sum_plus(xs: &[Self], delta: Self) -> Self {
        xs.iter().fold(Self::default(), |a, &x| a.plus(x.plus(delta)))
    }
}

impl Word for u32 {
    #[inline(always)]
    fn from_u64(x: u64) -> Self {
        x as u32
    }
    #[inline(always)]
    fn to_u64(self) -> u64 {
        self as u64
    }
    #[inline(always)]
    fn plus(self, other: Self) -> Self {
        self.wrapping_add(other)
    }
    /// A short run is summed in one masked step: most runs are short, and
    /// the loop the compiler makes of the sum spends most of its time in
    /// the steps before and after the wide one. A long run is summed from
    /// loads aligned to cache lines, as an unaligned load of this width
    /// crosses a line every time.
    #[cfg(all(target_arch = "x86_64", target_feature = "avx512f"))]
    #[inline(always)]
    fn sum_plus(xs: &[Self], delta: Self) -> Self {
        use core::arch::x86_64::*;
        // SAFETY: AVX-512F is enabled for this build; every load is within
        // `xs` (a masked one reads the selected elements only)
        unsafe {
            let d = _mm512_set1_epi32(delta as i32);
            let masked = |p: *const u32, n: usize| {
                let m = ((1u32 << n) - 1) as u16;
                _mm512_maskz_add_epi32(m, _mm512_maskz_loadu_epi32(m, p as *const _), d)
            };
            let (mut p, mut n) = (xs.as_ptr(), xs.len());
            if n <= 16 {
                return _mm512_reduce_add_epi32(masked(p, n)) as u32;
            }
            let head = (p as usize).wrapping_neg() % 64 / 4;
            let mut acc = [masked(p, head), _mm512_setzero_si512(), _mm512_setzero_si512(), _mm512_setzero_si512()];
            p = p.add(head);
            n -= head;
            let mut wide = 0u32;
            while n >= 64 {
                for (i, a) in acc.iter_mut().enumerate() {
                    *a = _mm512_add_epi32(*a, _mm512_load_si512(p.add(16 * i) as *const _));
                }
                p = p.add(64);
                n -= 64;
                wide += 64;
            }
            while n >= 16 {
                acc[0] = _mm512_add_epi32(acc[0], _mm512_load_si512(p as *const _));
                p = p.add(16);
                n -= 16;
                wide += 16;
            }
            acc[1] = _mm512_add_epi32(acc[1], masked(p, n));
            let sum = _mm512_add_epi32(_mm512_add_epi32(acc[0], acc[1]), _mm512_add_epi32(acc[2], acc[3]));
            (_mm512_reduce_add_epi32(sum) as u32).wrapping_add(wide.wrapping_mul(delta))
        }
    }
}

impl Word for u64 {
    #[inline(always)]
    fn from_u64(x: u64) -> Self {
        x
    }
    #[inline(always)]
    fn to_u64(self) -> u64 {
        self
    }
    #[inline(always)]
    fn plus(self, other: Self) -> Self {
        self.wrapping_add(other)
    }
}

/// Receives the reference occurrences of a query ([`UnitigLocate::locate`])
/// a run at a time: the occurrences of one shape of one hit through the
/// tiles of its unitig that have one orientation.
pub trait RunSink {
    /// Occurrence `i` of the run starts at base `positions[i] + delta`
    /// (wrapping) of the references laid end to end, in the orientation
    /// `forward` relative to the query; the query bases start at
    /// `query_pos`. A run may be empty.
    fn run<P: Word>(&mut self, positions: &[P], delta: P, forward: bool, query_pos: usize, shape: u32);
}

/// Computes every position and keeps none: what the locate benchmark of
/// upstream RSHash does with the positions of a reference text.
#[derive(Clone, Copy, Debug, Default)]
pub struct CountSink {
    pub positions: u64,
    /// Wrapping sum of the positions.
    pub sum: u64,
}

impl RunSink for CountSink {
    #[inline(always)]
    fn run<P: Word>(&mut self, positions: &[P], delta: P, _forward: bool, _query_pos: usize, _shape: u32) {
        self.positions += positions.len() as u64;
        let s = P::sum_plus(positions, delta);
        self.sum = self.sum.wrapping_add(s.to_u64());
    }
}

/// Stores the occurrences with the reference each is in.
struct CollectSink<'a> {
    /// Start of every reference in the references laid end to end, and
    /// their total length.
    ref_base: &'a [u64],
    out: &'a mut Vec<RefOcc>,
    /// The reference of the last occurrence.
    last: usize,
}

impl RunSink for CollectSink<'_> {
    #[inline]
    fn run<P: Word>(&mut self, positions: &[P], delta: P, forward: bool, query_pos: usize, shape: u32) {
        let base = self.ref_base;
        self.out.extend(positions.iter().map(|&p| {
            let g = p.plus(delta).to_u64();
            if g < base[self.last] || g >= base[self.last + 1] {
                self.last = base.partition_point(|&b| b <= g) - 1;
            }
            RefOcc { ref_id: self.last as u32, forward, pos: g - base[self.last], query_pos, shape }
        }));
    }
}

/// One cache line per `2^shift` text positions: which unitig a position of
/// the block is in and where the occurrence list of that unitig starts.
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
struct Block {
    /// From the start of the unitig containing the first position of the
    /// block to that position.
    back: u64,
    /// High half of the list offset of that unitig.
    hi: u32,
    /// Number of unitigs starting in the block after its first position.
    n: u8,
    /// Where they start, from the start of the block.
    at: [u8; 7],
    /// Low halves of the list offsets of the unitig at the start of the
    /// block and of those starting in it (lists are in unitig order: an
    /// offset below the first one is past the next multiple of 2^32).
    list: [u32; 8],
}

impl Block {
    /// Number of unitigs starting in the block at or before `low`, after
    /// its first position.
    #[inline(always)]
    fn starts_up_to(&self, low: u8) -> usize {
        #[cfg(target_arch = "x86_64")]
        {
            use core::arch::x86_64::*;
            // all seven slots at once: the count is not a loop of unknown length
            let at = u64::from_le_bytes([self.at[0], self.at[1], self.at[2], self.at[3], self.at[4], self.at[5], self.at[6], 0]);
            // SAFETY: SSE2 is part of x86-64
            let le = unsafe {
                let (v, l) = (_mm_cvtsi64_si128(at as i64), _mm_set1_epi8(low as i8));
                _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_max_epu8(v, l), l)) as u32
            };
            (le & ((1u32 << self.n) - 1)).count_ones() as usize
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            self.at[..self.n as usize].iter().filter(|&&a| a <= low).count()
        }
    }
}

/// Words of a list before its positions: forward orphans, forward tiles,
/// forward tiles and reversed orphans, all tiles, length of the unitig.
const HEADER: usize = 5;

/// From a position in the unitigs to the reference positions of its unitig
/// in two dependent loads: the block of the position, then the list.
///
/// A hit in a repeat is in another unitig than the hit before it, so every
/// load on the way to its occurrences misses the cache, and the lists of a
/// repeat are short: the way to a list costs more than reading it. (By a
/// sampled unitig number, the unitig starts and the list bounds it was four
/// loads, and twice the time for the hits of human reads.)
///
/// A list is a header ([`HEADER`]) and the positions of the tiles in the
/// references laid end to end: forward tiles first, and in each orientation
/// first the *orphans*, the tiles that no earlier tile of their reference
/// overlaps. A span within the `k - 1` bases at the reference-side start of
/// a tile lies in the tile before it as well, unless the tile is an orphan;
/// it is reported through the orphans only, which are a prefix of the run.
///
/// Nothing is limited to 32 bits: block offsets are 64 bits, list offsets
/// carry their high half per block, and the positions are 64-bit words if
/// the references need them.
#[derive(Clone, Debug)]
struct BlockLists<P> {
    shift: u32,
    blocks: Vec<Block>,
    lists: Vec<P>,
}

impl<P: Word> BlockLists<P> {
    /// `orphan(ref_id, pos)`: whether no earlier tile overlaps the tile there.
    fn new(text: &Text, tiling: &impl Tiling, ref_base: &[u64], orphan: impl Fn(u32, u64) -> bool) -> Self {
        let nu = text.num_sequences();
        let bounds = |u: usize| text.sequence_bounds(u);
        let mut lists: Vec<P> = Vec::new();
        let mut off: Vec<u64> = Vec::with_capacity(nu);
        // forward orphans, forward others, reversed orphans, reversed others
        let mut parts: [Vec<P>; 4] = Default::default();
        let mut min_len = u64::MAX;
        for u in 0..nu {
            let (s, e) = bounds(u);
            min_len = min_len.min(e - s);
            off.push(lists.len() as u64);
            parts.iter_mut().for_each(Vec::clear);
            tiling.tiles(u, &mut |t: Tile| {
                let part = 2 * (!t.forward as usize) + !orphan(t.ref_id, t.pos) as usize;
                parts[part].push(P::from_u64(ref_base[t.ref_id as usize] + t.pos));
            });
            let [fo, f, ro, r] = [0, 1, 2, 3].map(|i| parts[i].len() as u64);
            lists.extend([fo, fo + f, fo + f + ro, fo + f + ro + r, e - s].map(P::from_u64));
            parts.iter().for_each(|p| lists.extend_from_slice(p));
        }
        // the start of a list is asked for two cache lines deep
        lists.extend(std::iter::repeat_n(P::default(), 16));
        // at most seven unitigs start after the first position of a block
        let shift = if nu == 0 { 8 } else { (7 * min_len.max(1) + 1).ilog2().min(8) };
        let nb = (text.end() >> shift) as usize + 1;
        let mut blocks: Vec<Block> = Vec::with_capacity(nb);
        // the first unitig starting after the first position of the block
        let mut next = 0usize;
        for b in 0..nb as u64 {
            let (lo, hi) = (b << shift, (b + 1) << shift);
            while next < nu && bounds(next).0 <= lo {
                next += 1;
            }
            let base = next.checked_sub(1);
            let base_off = base.map_or(0, |u| off[u]);
            let mut blk = Block {
                back: base.map_or(0, |u| lo - bounds(u).0),
                hi: (base_off >> 32) as u32,
                n: 0,
                at: [0; 7],
                list: [base_off as u32; 8],
            };
            let mut v = next;
            while v < nu && bounds(v).0 < hi {
                assert!(blk.n < 7, "more than seven unitigs start in a block");
                blk.at[blk.n as usize] = (bounds(v).0 - lo) as u8;
                blk.list[blk.n as usize + 1] = off[v] as u32;
                blk.n += 1;
                v += 1;
            }
            blocks.push(blk);
        }
        // a fresh allocation of the final size (see `io::Reader::vec_u64`)
        Self { shift, blocks, lists: lists.as_slice().to_vec() }
    }

    fn bit_size(&self) -> usize {
        8 * (std::mem::size_of_val(self.blocks.as_slice()) + std::mem::size_of_val(self.lists.as_slice()))
    }

    #[inline(always)]
    fn prefetch_block(&self, pos: u64) {
        crate::bits::prefetch_ptr(self.blocks.as_ptr().wrapping_add((pos >> self.shift) as usize));
    }

    /// The list of the unitig containing `pos` and the start of the unitig;
    /// the start of the list is asked for.
    #[inline(always)]
    fn find(&self, pos: u64) -> (usize, u64) {
        let b = &self.blocks[(pos >> self.shift) as usize];
        let lo = pos >> self.shift << self.shift;
        let low = (pos - lo) as u8;
        let j = b.starts_up_to(low);
        let start = if j == 0 { lo - b.back } else { lo + b.at[j - 1] as u64 };
        let hi = b.hi as u64 + (b.list[j] < b.list[0]) as u64;
        let list = (hi << 32 | b.list[j] as u64) as usize;
        let p = self.lists.as_ptr().wrapping_add(list) as *const u8;
        crate::bits::prefetch_ptr(p);
        crate::bits::prefetch_ptr(p.wrapping_add(64));
        (list, start)
    }

    /// The reference occurrences of a span of `span` bases at `pos` of the
    /// unitig starting at `start` whose list is at `list`. With `overlap`
    /// (`k - 1` if a span can lie in the bases two tiles share, else 0) a
    /// span lying in the tile before as well is reported through the
    /// orphans only.
    #[inline(always)]
    fn emit<S: RunSink>(&self, list: usize, start: u64, occ: &ShapeOcc, span: u64, overlap: u64, sink: &mut S) {
        debug_assert!(list + HEADER <= self.lists.len());
        // SAFETY: `list` is a list offset of a block (`find`), and the lists
        // end with more than a header of padding
        let l = unsafe { self.lists.as_ptr().add(list) };
        let [fo, nf, re, n, len] = [0, 1, 2, 3, 4].map(|i| unsafe { *l.add(i) }.to_u64());
        debug_assert!(fo <= nf && nf <= re && re <= n && list + HEADER + n as usize <= self.lists.len());
        let offset = occ.pos - start;
        debug_assert!(offset + span <= len);
        // distance of the span from the reference-side start of a reversed tile
        let rev_offset = len - offset - span;
        let fwd_end = if offset + span <= overlap { fo } else { nf };
        let rev_end = if rev_offset + span <= overlap { re } else { n };
        // SAFETY: the header of a list bounds its positions (`new`)
        let (fwd, rev) = unsafe {
            let body = l.add(HEADER);
            (
                std::slice::from_raw_parts(body, fwd_end as usize),
                std::slice::from_raw_parts(body.add(nf as usize), (rev_end - nf) as usize),
            )
        };
        // either may be empty: which one is, is not to be predicted
        sink.run(fwd, P::from_u64(offset), occ.forward, occ.query_pos, occ.shape);
        sink.run(rev, P::from_u64(rev_offset), !occ.forward, occ.query_pos, occ.shape);
    }

    /// Takes the hits of one window and moves the windows before it one
    /// stage on. A window with several hits is resolved over three calls:
    /// the blocks of its hits are asked for, then their lists, then the
    /// lists are read. A window in a repeat has hits in many unitigs, each
    /// two cache misses away, and the search of the windows after it runs
    /// while they are served. A window with one hit is in the unitig of the
    /// window before it more often than not and is resolved at once.
    #[inline(always)]
    fn step<W: KmerWord, S: RunSink>(
        &self,
        idx: &RsHash<W>,
        overlap: u64,
        pipe: &mut [Pending; 2],
        kernel_pos: usize,
        hits: &[Hit],
        sink: &mut S,
    ) {
        let [asked, found] = pipe;
        if !found.hits.is_empty() {
            for (hit, &(list, start)) in found.hits.iter().zip(found.found.iter()) {
                idx.occurrences(found.kernel_pos, hit, |occ| {
                    self.emit(list, start, &occ, idx.shape_span(occ.shape) as u64, overlap, sink)
                });
            }
            found.hits.clear();
            found.found.clear();
        }
        if !asked.hits.is_empty() {
            std::mem::swap(asked, found);
            found.found.extend(found.hits.iter().map(|hit| self.find(hit.pos)));
        }
        match hits {
            [] => {}
            [hit] => {
                let (list, start) = self.find(hit.pos);
                idx.occurrences(kernel_pos, hit, |occ| {
                    self.emit(list, start, &occ, idx.shape_span(occ.shape) as u64, overlap, sink)
                });
            }
            _ => {
                asked.kernel_pos = kernel_pos;
                asked.hits.extend_from_slice(hits);
                for hit in hits {
                    self.prefetch_block(hit.pos);
                }
            }
        }
    }
}

/// The hits of a window on their way through [`BlockLists::step`].
#[derive(Clone, Debug, Default)]
struct Pending {
    kernel_pos: usize,
    hits: Vec<Hit>,
    /// List and unitig start of every hit, once its block was read.
    found: Vec<(usize, u64)>,
}

/// The lists with 32-bit or with 64-bit positions.
#[derive(Clone, Debug)]
enum Lists {
    Narrow(BlockLists<u32>),
    Wide(BlockLists<u64>),
}

/// Streaming locate over a unitig index, in reference coordinates.
///
/// A reference span of fewer than `k` bases can lie in several tiles, in the
/// `k - 1` bases adjacent tiles share. It is reported through the leftmost
/// tile containing it only: an occurrence is skipped if it ends within the
/// first `k - 1` bases of its tile (in reference direction) and that tile
/// has a predecessor. So no occurrence is reported twice, without sorting.
///
/// There is one way from a hit to its reference occurrences
/// ([`Self::locate`]); storing them ([`Self::query`]) and counting them
/// ([`Self::count`]) differ in the sink they hand it.
pub struct UnitigLocate<'a, W: KmerWord> {
    idx: &'a RsHash<W>,
    engine: StreamingLocate<'a, W>,
    /// Contiguous k-mers of the graph's order: every k-mer is at one place in
    /// the unitigs, so the extending lookup finds it (the "locate via lookup"
    /// of a de Bruijn graph); `None` otherwise.
    kmers: Option<KmerStream<'a, W>>,
    /// Ranks of the current query (k-mer route).
    ranks: Vec<u8>,
    lists: Lists,
    /// Start of every reference in the references laid end to end, and
    /// their total length.
    ref_base: Vec<u64>,
    /// Windows whose hits are not resolved yet.
    pipe: [Pending; 2],
    /// Bases adjacent tiles share (`k - 1`) if some shape is short enough
    /// to lie in them, else 0.
    overlap: u64,
    /// Shift closure ([`StreamingLocate::query_shift`]) if set.
    unique: Option<Unique<'a>>,
}

impl<'a, W: KmerWord> UnitigLocate<'a, W> {
    /// `k` is the order of the graph: adjacent tiles share `k - 1` bases.
    /// `ref_lens` are the lengths of the references `tiling` refers to.
    pub fn new(idx: &'a RsHash<W>, tiling: &impl Tiling, ref_lens: &[u64], k: usize) -> Self {
        let total: u64 = ref_lens.iter().sum();
        let longest = (0..idx.text().num_sequences()).map(|u| idx.text().sequence_bounds(u)).map(|(s, e)| e - s).max();
        let wide = total.max(longest.unwrap_or(0)) > u32::MAX as u64;
        Self::with_width(idx, tiling, ref_lens, k, wide)
    }

    /// [`Self::new`] with 64-bit positions whatever the size of the
    /// references, for testing that route on small ones.
    #[doc(hidden)]
    pub fn new_wide(idx: &'a RsHash<W>, tiling: &impl Tiling, ref_lens: &[u64], k: usize) -> Self {
        Self::with_width(idx, tiling, ref_lens, k, true)
    }

    fn with_width(idx: &'a RsHash<W>, tiling: &impl Tiling, ref_lens: &[u64], k: usize, wide: bool) -> Self {
        let overlap = k as u64 - 1;
        let n = if idx.shapes.is_empty() { 1 } else { idx.shapes.len() as u32 };
        let may_repeat = (0..n).any(|s| idx.shape_span(s) as u64 <= overlap);
        let text = idx.text();
        // Tiles `(ref_id, pos)` that no earlier tile overlaps: at the start
        // of a reference and after stretches the graph does not cover.
        let mut orphans = std::collections::HashSet::new();
        if may_repeat {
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
                if pos == 0 || reach < pos + overlap {
                    orphans.insert((r, pos));
                }
                reach = reach.max(end);
            }
        }
        let mut ref_base = Vec::with_capacity(ref_lens.len() + 1);
        let mut at = 0u64;
        for &l in ref_lens {
            ref_base.push(at);
            at += l;
        }
        ref_base.push(at);
        let orphan = |r: u32, pos: u64| orphans.contains(&(r, pos));
        let lists = if wide {
            Lists::Wide(BlockLists::new(text, tiling, &ref_base, orphan))
        } else {
            Lists::Narrow(BlockLists::new(text, tiling, &ref_base, orphan))
        };
        let kmers = (idx.shapes.is_empty() && idx.geo.window as usize == k && idx.has_lookup() && idx.has_locate())
            .then(|| KmerStream::new(idx));
        Self {
            idx,
            engine: idx.streaming_locate(),
            kmers,
            ranks: Vec::new(),
            lists,
            ref_base,
            pipe: Default::default(),
            overlap: if may_repeat { overlap } else { 0 },
            unique: None,
        }
    }

    /// Use shift closure with the unique windows of the unitig index
    /// ([`RsHash::unique_windows`]) instead of searching every window.
    pub fn set_unique(&mut self, unique: Option<Unique<'a>>) {
        self.unique = unique;
    }

    /// Size in bits of the blocks and the occurrence lists.
    pub fn tables_bit_size(&self) -> usize {
        match &self.lists {
            Lists::Narrow(b) => b.bit_size(),
            Lists::Wide(b) => b.bit_size(),
        }
    }

    /// Windows resolved by shifting and windows searched (shift closure).
    pub fn shift_stats(&self) -> (u64, u64) {
        (self.engine.shifted, self.engine.searched)
    }

    /// Hands every reference occurrence of the shapes in `seq` (ASCII) to
    /// `sink`, each once, in no particular order. Returns the number of
    /// query windows with at least one hit.
    pub fn locate<S: RunSink>(&mut self, seq: &[u8], sink: &mut S) -> u64 {
        match &self.lists {
            Lists::Narrow(b) => Self::locate_in(
                self.idx, b, &mut self.engine, &mut self.kmers, &mut self.ranks, &mut self.pipe, self.overlap,
                self.unique, seq, sink,
            ),
            Lists::Wide(b) => Self::locate_in(
                self.idx, b, &mut self.engine, &mut self.kmers, &mut self.ranks, &mut self.pipe, self.overlap,
                self.unique, seq, sink,
            ),
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn locate_in<P: Word, S: RunSink>(
        idx: &RsHash<W>,
        lists: &BlockLists<P>,
        engine: &mut StreamingLocate<'a, W>,
        kmers: &mut Option<KmerStream<'a, W>>,
        ranks: &mut Vec<u8>,
        pipe: &mut [Pending; 2],
        overlap: u64,
        unique: Option<Unique<'a>>,
        seq: &[u8],
        sink: &mut S,
    ) -> u64 {
        if let Some(ks) = kmers.as_mut().filter(|_| unique.is_none()) {
            // one place per k-mer in the unitigs: lookup, extended along the unitig
            let k = idx.geo.window;
            ranks.clear();
            ranks.extend(seq.iter().map(|&c| crate::alphabet::rank(c)));
            ks.reset();
            let mut n = 0u64;
            for (query_pos, (v, rc)) in crate::word::windows::<W>(ranks, k).enumerate() {
                let Some(h) = ks.lookup(v, rc) else { continue };
                n += 1;
                let occ = ShapeOcc { shape: 0, query_pos, pos: h.pos, forward: h.forward };
                let (list, start) = lists.find(h.pos);
                lists.emit(list, start, &occ, k as u64, overlap, sink);
            }
            return n;
        }
        let mut f = |kernel_pos: usize, hits: &[Hit]| lists.step(idx, overlap, pipe, kernel_pos, hits, sink);
        // the shapes of a position need not be joined into one hit: every
        // shape is projected by itself anyway
        engine.set_unmerged(true);
        let n = match unique {
            Some(Unique::Bits(u)) => engine.query_shift(seq, u, &mut f),
            Some(Unique::Runs(u)) => engine.query_shift(seq, u, &mut f),
            None => engine.query(seq, &mut f),
        };
        // the windows still on their way
        f(0, &[]);
        f(0, &[]);
        n
    }

    /// [`Self::locate`] keeping no occurrence: every reference position is
    /// computed and counted, as the locate benchmark of upstream RSHash
    /// does on a reference text. Returns the number of query windows with
    /// at least one hit and the number of reference occurrences.
    pub fn count(&mut self, seq: &[u8]) -> (u64, u64) {
        let mut sink = CountSink::default();
        let found = self.locate(seq, &mut sink);
        std::hint::black_box(sink.sum);
        (found, sink.positions)
    }

    /// [`Self::locate`] appending the occurrences to `out`.
    pub fn query(&mut self, seq: &[u8], out: &mut Vec<RefOcc>) -> u64 {
        let ref_base = std::mem::take(&mut self.ref_base);
        let found = self.locate(seq, &mut CollectSink { ref_base: &ref_base, out, last: 0 });
        self.ref_base = ref_base;
        found
    }
}

#[cfg(test)]
mod tests {
    use super::Word;

    #[test]
    fn sum_plus_matches_the_plain_sum() {
        let xs: Vec<u32> = (0..400u32).map(|i| i.wrapping_mul(2_654_435_761)).collect();
        for start in 0..20 {
            for len in 0..=(xs.len() - start) {
                let run = &xs[start..start + len];
                let delta = 0xdead_beef_u32.wrapping_mul(len as u32 + 1);
                let plain = run.iter().fold(0u32, |a, &x| a.wrapping_add(x.wrapping_add(delta)));
                assert_eq!(u32::sum_plus(run, delta), plain, "start {start}, length {len}");
            }
        }
    }
}
