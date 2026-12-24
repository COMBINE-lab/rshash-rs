//! Locations of hits: sequence, position in it and strand.
//!
//! The index and the occurrence lists of a unitig index hold positions in
//! all sequences laid end to end. [`SequenceTable`] finds the sequence of
//! such a position, and [`LocationSink`] does so for every hit.

use crate::query::{HitList, HitSink};
use crate::text::Text;
use crate::unitig::{RunSink, Word};
use crate::util::touch;

/// Which sequence a position of the sequences laid end to end is in: the
/// sequence at the start of every block of positions, then the sequence
/// starts one by one.
#[derive(Clone, Debug)]
pub struct SequenceTable {
    /// Start of every sequence, then the end of the last one.
    starts: Vec<u64>,
    /// The last sequence starting at or before every block.
    blocks: Vec<u32>,
}

/// log2 of the positions per block.
const BLOCK_SHIFT: u32 = 12;

impl SequenceTable {
    /// `starts`: start of every sequence and the end of the last one.
    pub fn new(starts: Vec<u64>) -> Self {
        assert!(!starts.is_empty() && starts.len() - 1 <= u32::MAX as usize, "between 0 and 2^32 - 1 sequences");
        debug_assert!(starts.is_sorted());
        let n = starts.len() - 1;
        let mut i = 0;
        let blocks = (0..=starts[n] >> BLOCK_SHIFT)
            .map(|b| {
                while i + 1 < n && starts[i + 1] <= b << BLOCK_SHIFT {
                    i += 1;
                }
                i as u32
            })
            .collect();
        Self { starts, blocks }
    }

    /// The sequences of a text, for its global positions ([`crate::Hit::pos`]).
    pub fn of_text(text: &Text) -> Self {
        let n = text.num_sequences();
        let mut starts: Vec<u64> = (0..n).map(|i| text.sequence_bounds(i).0).collect();
        starts.push(text.end());
        Self::new(starts)
    }

    /// References of these lengths laid end to end from 0, for the positions
    /// of [`crate::unitig::UnitigLocate`].
    pub fn of_lengths(lens: &[u64]) -> Self {
        let mut at = 0;
        let mut starts = vec![0];
        starts.extend(lens.iter().map(|l| {
            at += l;
            at
        }));
        Self::new(starts)
    }

    /// The sequence of a position and the position in it.
    pub fn locate(&self, pos: u64) -> (u64, u64) {
        let c = self.find(pos);
        (c.id, pos - c.start)
    }

    /// The sequence of a position before the end of the last one.
    #[inline(always)]
    fn find(&self, pos: u64) -> Current {
        let mut i = self.blocks[(pos >> BLOCK_SHIFT) as usize] as usize;
        while self.starts[i + 1] <= pos {
            i += 1;
        }
        Current { start: self.starts[i], len: self.starts[i + 1] - self.starts[i], id: i as u64 }
    }
}

/// The sequence of the last hit. The lists of the index are sorted by
/// position, so that the next hit is often in the same one.
#[derive(Clone, Copy, Debug, Default)]
struct Current {
    start: u64,
    len: u64,
    id: u64,
}

impl Current {
    /// Sequence and position in it.
    #[inline(always)]
    fn locate(&mut self, table: &SequenceTable, pos: u64) -> (u64, u64) {
        if pos.wrapping_sub(self.start) >= self.len {
            *self = table.find(pos);
        }
        (self.id, pos - self.start)
    }
}

/// Works out the location of every hit (sequence, position in it, strand),
/// one by one, and keeps none: [`crate::CountSink`] stops at the position in
/// the sequences laid end to end. With `CHECK` the locations are added up in
/// [`Self::checksum`], to compare the hits of two programs.
pub struct LocationSink<'a, const CHECK: bool = false> {
    table: &'a SequenceTable,
    current: Current,
    /// Positions, a position matched by several shapes once per shape.
    pub positions: u64,
    /// Sum of [`location_hash`] over the positions.
    pub checksum: u64,
}

/// A hash of a location; the C++ side of the comparison uses the same.
pub fn location_hash(sequence: u64, position: u64, forward: bool) -> u64 {
    let mut h = sequence
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .wrapping_add(position.wrapping_mul(0xC2B2_AE3D_27D4_EB4F))
        .wrapping_add(forward as u64);
    h ^= h >> 32;
    h = h.wrapping_mul(0xD6E8_FEB8_6659_FD93);
    h ^ (h >> 32)
}

impl<'a, const CHECK: bool> LocationSink<'a, CHECK> {
    pub fn new(table: &'a SequenceTable) -> Self {
        Self { table, current: Current::default(), positions: 0, checksum: 0 }
    }
}

/// The location of one hit; returns its contribution to the checksum.
#[inline(always)]
fn visit<const CHECK: bool>(table: &SequenceTable, current: &mut Current, pos: u64, forward: bool) -> u64 {
    let (sequence, position) = current.locate(table, pos);
    touch(sequence);
    touch(position);
    touch(forward as u64);
    if CHECK { location_hash(sequence, position, forward) } else { 0 }
}

/// The locations of a run: their number and the sum for the checksum.
///
/// A function of its own, with nothing behind references in the loop: a run can hold
/// thousands of hits, and [`touch`] makes the loop reload and store all that
/// is in memory for each. Inlined into the search the loop has too few
/// registers, and with `for_each` the counters were behind the references of
/// a closure (1.3 times the time on a genome with long lists).
#[inline(never)]
fn visit_run<const CHECK: bool>(
    table: &SequenceTable,
    last: &mut Current,
    hits: impl Iterator<Item = (u64, bool)>,
) -> (u64, u64) {
    let (mut current, mut n, mut sum) = (*last, 0, 0u64);
    for (pos, forward) in hits {
        sum = sum.wrapping_add(visit::<CHECK>(table, &mut current, pos, forward));
        n += 1;
    }
    *last = current;
    (n, sum)
}

impl<const CHECK: bool> HitSink for LocationSink<'_, CHECK> {
    #[inline(always)]
    fn run(&mut self, _kernel_pos: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64 {
        let times = shapes.count_ones() as u64;
        // hits on the minimiser levels come one at a time
        let (n, sum) = if hits.size_hint().1 == Some(1) {
            hits.fold((0, 0), |(n, _), (pos, forward)| (n + 1, visit::<CHECK>(self.table, &mut self.current, pos, forward)))
        } else {
            visit_run::<CHECK>(self.table, &mut self.current, hits)
        };
        self.positions += n * times;
        self.checksum = self.checksum.wrapping_add(sum.wrapping_mul(times));
        n
    }

    #[inline(always)]
    fn list(&mut self, _kernel_pos: usize, hits: impl HitList) {
        let (table, mut current, mut n, mut sum) = (self.table, self.current, 0u64, 0u64);
        hits.for_each(|pos, forward, shapes| {
            let times = shapes.count_ones() as u64;
            sum = sum.wrapping_add(visit::<CHECK>(table, &mut current, pos, forward).wrapping_mul(times));
            n += times;
        });
        self.current = current;
        self.positions += n;
        self.checksum = self.checksum.wrapping_add(sum);
    }
}

impl<const CHECK: bool> RunSink for LocationSink<'_, CHECK> {
    #[inline(always)]
    fn run<P: Word>(&mut self, positions: &[P], delta: P, forward: bool, _query_pos: usize, _shape: u32) {
        let (table, mut current, mut sum) = (self.table, self.current, 0u64);
        for &p in positions {
            sum = sum.wrapping_add(visit::<CHECK>(table, &mut current, p.plus(delta).to_u64(), forward));
        }
        self.current = current;
        self.positions += positions.len() as u64;
        self.checksum = self.checksum.wrapping_add(sum);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequence_table() {
        // empty sequences, several in a block, one over many blocks
        let lens = [0, 5, 0, 1, 4090, 100_000, 0, 0, 3, 4096, 7];
        let t = SequenceTable::of_lengths(&lens);
        let (mut pos, mut current) = (0, Current::default());
        for (i, &l) in lens.iter().enumerate() {
            for p in 0..l {
                assert_eq!(current.locate(&t, pos), (i as u64, p));
                assert_eq!(t.find(pos).id, i as u64);
                pos += 1;
            }
        }
    }
}
