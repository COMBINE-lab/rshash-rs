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
use crate::query::{Hit, StreamingLocate};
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
    /// Bases adjacent tiles share (`k - 1`).
    overlap: u64,
    /// Whether some shape is short enough to lie in an overlap.
    may_repeat: bool,
    /// Tiles `(ref_id, pos)` with `pos > 0` that no earlier tile overlaps
    /// (after stretches the graph does not cover).
    orphans: std::collections::HashSet<(u32, u64)>,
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
        Self { idx, tiling, engine: idx.streaming_locate(), overlap, may_repeat, orphans }
    }

    /// Counting only, as the locate benchmark of upstream RSHash does on a
    /// reference text: every reference position of a hit is computed (the
    /// position of the kernel, passed through `black_box`) but not stored,
    /// and counted once per matching shape. Returns the number of query
    /// windows with at least one hit and the number of reference occurrences,
    /// the same numbers a locate on an index of the references counts.
    pub fn count(&mut self, seq: &[u8]) -> (u64, u64) {
        let (idx, tiling, overlap, may_repeat) = (self.idx, self.tiling, self.overlap, self.may_repeat);
        let orphans = &self.orphans;
        let mut total = 0u64;
        let found = self.engine.query(seq, |kernel_pos, hits| {
            for hit in hits {
                let (unitig, start, end) = idx.text.locate(hit.pos);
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
                tiling.tiles(unitig, &mut |t: Tile| {
                    let (pos, rep) = if t.forward { (t.pos + offset, fwd_rep) } else { (t.pos + len - offset, rev_rep) };
                    std::hint::black_box(pos);
                    total += if rep > 0 && t.pos > 0 && !orphans.contains(&(t.ref_id, t.pos)) { all - rep } else { all };
                });
            }
        });
        (found, total)
    }

    /// All reference occurrences of the shapes in `seq` (ASCII), appended to
    /// `out`, each once, in no particular order. Returns the number of query
    /// windows with at least one hit.
    pub fn query(&mut self, seq: &[u8], out: &mut Vec<RefOcc>) -> u64 {
        let (idx, tiling, overlap, may_repeat) = (self.idx, self.tiling, self.overlap, self.may_repeat);
        let orphans = &self.orphans;
        self.engine.query(seq, |kernel_pos, hits| {
            for hit in hits {
                idx.occurrences(kernel_pos, hit, |occ| {
                    let (unitig, start, end) = idx.text.locate(occ.pos);
                    let offset = occ.pos - start;
                    let span = idx.shape_span(occ.shape) as u64;
                    let len = end - start;
                    // distance of the span from the tile's left end in the
                    // reference, for forward and for reversed tiles
                    let rev_offset = len - offset - span;
                    let (fwd_dup, rev_dup) = (may_repeat && offset + span <= overlap, may_repeat && rev_offset + span <= overlap);
                    tiling.tiles(unitig, &mut |t: Tile| {
                        let (off, forward, dup) = if t.forward { (offset, occ.forward, fwd_dup) } else { (rev_offset, !occ.forward, rev_dup) };
                        if dup && t.pos > 0 && !orphans.contains(&(t.ref_id, t.pos)) {
                            return;
                        }
                        out.push(RefOcc { ref_id: t.ref_id, forward, pos: t.pos + off, query_pos: occ.query_pos, shape: occ.shape });
                    });
                });
            }
        })
    }
}
