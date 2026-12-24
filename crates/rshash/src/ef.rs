//! Elias–Fano representation of a sorted (non-decreasing) sequence, with the
//! operations RSHash needs from its local sux fork (`EliasFano.hpp`):
//! `contains(x, &rank)`, `rank`, `select`, `select(r, &next)`.
//!
//! Values may be `u64` or `u128` (the last level of an index over windows of
//! more than 32 bases, or of gapped k-mers of weight 32, needs keys wider than
//! 64 bits). Lower-bit widths above 64 are split over two packed vectors.

use crate::bits::{BitVec, CompactVec, RankSelect};
use crate::io::{Reader, Writer, invalid};
use crate::word::KmerWord;
use std::io;
use std::marker::PhantomData;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct EliasFano<W: KmerWord> {
    n: usize,
    l: u32,
    lower_lo: CompactVec,
    lower_hi: CompactVec,
    upper: RankSelect,
    _w: PhantomData<W>,
}

/// `floor(log2(x))` for `x > 0`.
fn floor_log2(x: u128) -> u32 {
    127 - x.leading_zeros()
}

/// Start of a bucket of an [`EliasFano`] sequence ([`EliasFano::bucket`]).
#[derive(Clone, Copy, Debug)]
pub struct Bucket(u64);

impl Bucket {
    /// No bucket: nothing is found from it.
    pub const NONE: Self = Self(u64::MAX);
}

impl<W: KmerWord> EliasFano<W> {
    /// Build from sorted values, all `< universe`.
    ///
    /// As in sux, `l = floor(log2(universe / n))` (0 if the quotient is 0).
    pub fn new(values: &[W], universe: u128) -> Self {
        let n = values.len();
        debug_assert!(values.windows(2).all(|w| w[0] <= w[1]), "EF input must be sorted");
        let l = if n == 0 {
            0
        } else {
            let q = universe / n as u128;
            if q == 0 { 0 } else { floor_log2(q).min(W::BITS) }
        };
        let lo_w = l.min(64);
        let hi_w = l.saturating_sub(64);
        let mut lower_lo = CompactVec::new(n, lo_w);
        let mut lower_hi = CompactVec::new(if hi_w > 0 { n } else { 0 }, hi_w);
        let max_high = values.last().map(|&v| Self::high_of(v, l)).unwrap_or(0);
        let mut upper = BitVec::new(n + max_high as usize + 1);
        for (i, &v) in values.iter().enumerate() {
            let low = v.to_u128() & crate::word::mask128(l);
            lower_lo.set(i, low as u64 & crate::word::mask64(lo_w));
            if hi_w > 0 {
                lower_hi.set(i, (low >> 64) as u64);
            }
            upper.set(Self::high_of(v, l) as usize + i);
        }
        Self { n, l, lower_lo, lower_hi, upper: RankSelect::with_samples(upper, false, true), _w: PhantomData }
    }

    #[inline(always)]
    fn high_of(v: W, l: u32) -> u64 {
        if l >= 128 { 0 } else { (v.to_u128() >> l) as u64 }
    }

    #[inline(always)]
    pub fn len(&self) -> usize {
        self.n
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    #[inline(always)]
    fn lower(&self, i: usize) -> u128 {
        let lo = self.lower_lo.get(i) as u128;
        if self.l > 64 { lo | ((self.lower_hi.get(i) as u128) << 64) } else { lo }
    }

    #[inline(always)]
    fn compose(&self, high: u64, low: u128) -> W {
        let v = if self.l >= 128 { low } else { ((high as u128) << self.l) | low };
        W::from_u128_trunc(v)
    }

    /// The `i`-th value.
    #[inline]
    pub fn select(&self, i: usize) -> W {
        debug_assert!(i < self.n);
        let high = (self.upper.select1(i) - i) as u64;
        self.compose(high, self.lower(i))
    }

    /// `(select(i), select(i+1))`, like sux's `select(r, &next)`.
    #[inline]
    pub fn select_pair(&self, i: usize) -> (W, W) {
        debug_assert!(i + 1 < self.n);
        let p = self.upper.select1(i);
        let a = self.compose((p - i) as u64, self.lower(i));
        // next one after p: usually within the same word
        let w = p / 64;
        let rest = self.upper.bits().words()[w] & !crate::word::mask64((p % 64) as u32 + 1);
        let q = if rest != 0 { w * 64 + rest.trailing_zeros() as usize } else { self.upper.select1(i + 1) };
        let b = self.compose((q - i - 1) as u64, self.lower(i + 1));
        (a, b)
    }

    /// First position in `upper` and first index of the values whose high
    /// part equals `h` (one `select0`, as in the sux fork's `contains`).
    #[inline(always)]
    fn bucket_start(&self, h: u64) -> (usize, usize) {
        if h == 0 {
            (0, 0)
        } else {
            let z = self.upper.select0(h as usize - 1) + 1;
            (z, z - h as usize)
        }
    }

    /// Index of the first value `>= x` if it lies in the high bucket of `x`
    /// (`Ok`), or the index after the bucket (`Err`).
    #[inline(always)]
    fn lower_bound_in_bucket(&self, x: W) -> Result<usize, usize> {
        if self.n == 0 {
            return Err(0);
        }
        let h = Self::high_of(x, self.l);
        let max_high = (self.upper.len() - self.n - 1) as u64;
        if h > max_high {
            return Err(self.n);
        }
        let (mut pos, mut i) = self.bucket_start(h);
        let target = x.to_u128() & crate::word::mask128(self.l);
        let words = self.upper.bits().words();
        loop {
            // bucket ends at the next zero
            if (words[pos / 64] >> (pos % 64)) & 1 == 0 {
                return Err(i);
            }
            if self.lower(i) >= target {
                return Ok(i);
            }
            pos += 1;
            i += 1;
        }
    }

    /// [`Self::lower_bound_in_bucket`] for clustered values (long buckets are
    /// searched by bisection).
    /// Index of the first value `>= x` if it lies in the high bucket of `x`
    /// (`Ok`), or the index after the bucket (`Err`).
    #[inline(always)]
    fn lower_bound_clustered(&self, x: W) -> Result<usize, usize> {
        if self.n == 0 {
            return Err(0);
        }
        let h = Self::high_of(x, self.l);
        let max_high = (self.upper.len() - self.n - 1) as u64;
        if h > max_high {
            return Err(self.n);
        }
        let (mut pos, mut i) = self.bucket_start(h);
        let target = x.to_u128() & crate::word::mask128(self.l);
        let words = self.upper.bits().words();
        if ones_from(words, pos) < Self::SCAN {
            loop {
                // bucket ends at the next zero
                if (words[pos / 64] >> (pos % 64)) & 1 == 0 {
                    return Err(i);
                }
                if self.lower(i) >= target {
                    return Ok(i);
                }
                pos += 1;
                i += 1;
            }
        }
        // a long bucket (clustered values): binary search
        let end = self.bucket_end(h);
        let lo = self.bisect(i, end, target);
        if lo < end { Ok(lo) } else { Err(lo) }
    }

    /// The first index in `[lo, hi)` whose lower bits are at least `target`
    /// (`hi` if there is none), by bisection three steps at a time: the
    /// seven values the next three steps can read are asked for together.
    /// A long bucket is far larger than the cache, and read one after the
    /// other every step waits for memory.
    #[inline(always)]
    fn bisect(&self, mut lo: usize, mut hi: usize, target: u128) -> usize {
        while lo < hi {
            let n = hi - lo;
            // (the values of a short range lie in a line or two)
            if n > 32 {
                for k in 1..8 {
                    let i = lo + ((n as u128 * k) >> 3) as usize;
                    self.lower_lo.prefetch(i);
                    if self.l > 64 {
                        self.lower_hi.prefetch(i);
                    }
                }
            }
            for _ in 0..3 {
                if lo >= hi {
                    break;
                }
                let mid = lo + (hi - lo) / 2;
                if self.lower(mid) < target {
                    lo = mid + 1;
                } else {
                    hi = mid;
                }
            }
        }
        lo
    }

    /// Values of a bucket compared one by one before a binary search.
    const SCAN: u32 = 8;

    /// Index after the last value whose high part equals `h`.
    #[inline(always)]
    fn bucket_end(&self, h: u64) -> usize {
        self.upper.select0(h as usize) - h as usize
    }

    /// First of two hints that [`Self::contains`]`(x)` is asked soon: the
    /// select sample of the bucket of `x`.
    #[inline(always)]
    pub fn prefetch(&self, x: W) {
        let h = Self::high_of(x, self.l);
        if h > 0 {
            self.upper.prefetch_select0(h as usize - 1);
        }
    }

    /// Second hint, once the first has had time to load: the upper and lower
    /// bits of the bucket of `x`.
    #[inline(always)]
    pub fn prefetch_bucket(&self, x: W) {
        let h = Self::high_of(x, self.l);
        if self.n == 0 || h == 0 || h > (self.upper.len() - self.n - 1) as u64 {
            return;
        }
        if let Some(p) = self.upper.prefetch_select0_bits(h as usize - 1) {
            self.lower_lo.prefetch(p.saturating_sub(h as usize));
        }
    }

    /// If `x` is present, its (first) index, i.e. `contains(x, rank_out)`.
    #[inline]
    pub fn contains(&self, x: W) -> Option<usize> {
        if W::BITS == 64 {
            return self.contains64(x.low_u64());
        }
        match self.lower_bound_in_bucket(x) {
            Ok(i) if self.lower(i) == x.to_u128() & crate::word::mask128(self.l) => Some(i),
            _ => None,
        }
    }

    /// `contains` for 64-bit values (lower bits fit one packed vector).
    #[inline]
    fn contains64(&self, x: u64) -> Option<usize> {
        if self.n == 0 {
            return None;
        }
        let l = self.l;
        let h = if l >= 64 { 0 } else { x >> l };
        let max_high = (self.upper.len() - self.n - 1) as u64;
        if h > max_high {
            return None;
        }
        let (mut pos, mut i) = self.bucket_start(h);
        let target = x & crate::word::mask64(l);
        let words = self.upper.bits().words();
        while (words[pos / 64] >> (pos % 64)) & 1 == 1 {
            let lo = self.lower_lo.get(i);
            if lo >= target {
                return if lo == target { Some(i) } else { None };
            }
            pos += 1;
            i += 1;
        }
        None
    }

    /// [`Self::contains`] for values that cluster (the keys of repeats share
    /// their high part, so a bucket can hold thousands of them): a bucket
    /// that does not end within a few values is searched by bisection.
    #[inline]
    pub fn contains_clustered(&self, x: W) -> Option<usize> {
        if W::BITS == 64 {
            return self.contains64_clustered(x.low_u64());
        }
        match self.lower_bound_clustered(x) {
            Ok(i) if self.lower(i) == x.to_u128() & crate::word::mask128(self.l) => Some(i),
            _ => None,
        }
    }

    /// [`Self::contains_clustered`] for 64-bit values (lower bits fit one packed vector).
    #[inline]
    fn contains64_clustered(&self, x: u64) -> Option<usize> {
        if self.n == 0 {
            return None;
        }
        let l = self.l;
        let h = if l >= 64 { 0 } else { x >> l };
        let max_high = (self.upper.len() - self.n - 1) as u64;
        if h > max_high {
            return None;
        }
        let (mut pos, mut i) = self.bucket_start(h);
        let target = x & crate::word::mask64(l);
        let words = self.upper.bits().words();
        // a bucket that ends within the word (nearly all of them): scan it
        if ones_from(words, pos) < Self::SCAN {
            while (words[pos / 64] >> (pos % 64)) & 1 == 1 {
                let lo = self.lower_lo.get(i);
                if lo >= target {
                    return if lo == target { Some(i) } else { None };
                }
                pos += 1;
                i += 1;
            }
            return None;
        }
        // a long bucket (clustered values): binary search
        let end = self.bucket_end(h);
        let lo = self.bisect(i, end, target as u128);
        (lo < end && self.lower_lo.get(lo) == target).then_some(lo)
    }

    /// Number of values `< x`.
    #[inline]
    pub fn rank(&self, x: W) -> usize {
        match self.lower_bound_in_bucket(x) {
            Ok(i) | Err(i) => i,
        }
    }

    /// Predecessor query: the largest index `i` with `select(i) <= x`, with
    /// `select(i)` and `select(i + 1)` (the latter `None` for the last value).
    /// One `select0` plus local bit scans (used to find the sequence
    /// containing a text position).
    #[inline]
    pub fn pred_pair(&self, x: W) -> Option<(usize, W, Option<W>)> {
        if self.n == 0 {
            return None;
        }
        let h = Self::high_of(x, self.l);
        let max_high = (self.upper.len() - self.n - 1) as u64;
        let target = x.to_u128() & crate::word::mask128(self.l);
        let words = self.upper.bits().words();
        let bit = |p: usize| (words[p / 64] >> (p % 64)) & 1 == 1;
        // (upper position, index) of the predecessor
        let (ppos, pi) = if h > max_high {
            let p = self.upper.prev_one(self.upper.len())?;
            (p, self.n - 1)
        } else {
            let (mut pos, mut i) = self.bucket_start(h);
            let mut best: Option<(usize, usize)> = None;
            while bit(pos) && self.lower(i) <= target {
                best = Some((pos, i));
                pos += 1;
                i += 1;
            }
            match best {
                Some(b) => b,
                None => {
                    // predecessor is the last value of an earlier bucket
                    let (bpos, bi) = self.bucket_start(h);
                    if bi == 0 {
                        return None;
                    }
                    (self.upper.prev_one(bpos)?, bi - 1)
                }
            }
        };
        let v = self.compose((ppos - pi) as u64, self.lower(pi));
        let next = if pi + 1 < self.n {
            let q = self.upper.next_one(ppos + 1);
            Some(self.compose((q - pi - 1) as u64, self.lower(pi + 1)))
        } else {
            None
        };
        Some((pi, v, next))
    }

    /// Size in bits.
    pub fn bit_size(&self) -> usize {
        self.lower_lo.bit_size() + self.lower_hi.bit_size() + self.upper.bit_size()
    }

    pub fn iter(&self) -> impl Iterator<Item = W> + '_ {
        (0..self.n).map(|i| self.select(i))
    }

    pub fn write(&self, w: &mut Writer) -> io::Result<()> {
        w.u32(W::BITS)?;
        w.u64(self.n as u64)?;
        w.u32(self.l)?;
        self.lower_lo.write(w)?;
        self.lower_hi.write(w)?;
        self.upper.write(w)
    }

    pub fn read(r: &mut Reader) -> io::Result<Self> {
        if r.u32()? != W::BITS {
            return Err(invalid("Elias-Fano word size mismatch"));
        }
        let n = r.u64()? as usize;
        let l = r.u32()?;
        let lower_lo = CompactVec::read(r)?;
        let lower_hi = CompactVec::read(r)?;
        let upper = RankSelect::read_with_samples(r, false, true)?;
        if lower_lo.len() != n || upper.count_ones() != n {
            return Err(invalid("Elias-Fano length mismatch"));
        }
        Ok(Self { n, l, lower_lo, lower_hi, upper, _w: PhantomData })
    }
}

/// The number of consecutive one-bits from bit `pos` of `words`, looking as
/// far as the end of the following word (a bucket of the upper bits: the
/// run goes on past a word boundary).
#[inline(always)]
fn ones_from(words: &[u64], pos: usize) -> u32 {
    let off = (pos % 64) as u32;
    let mut ones = (!(words[pos / 64] >> off)).trailing_zeros();
    if off + ones == 64 {
        ones += words.get(pos / 64 + 1).map_or(0, |&w| (!w).trailing_zeros());
    }
    ones
}

impl EliasFano<u64> {
    /// First half of [`Self::contains`]: where the bucket of `x` starts, for
    /// [`Self::contains_from`].
    #[inline(always)]
    pub fn bucket(&self, x: u64) -> Bucket {
        let h = if self.l >= 64 { 0 } else { x >> self.l };
        if self.n == 0 || h > (self.upper.len() - self.n - 1) as u64 {
            return Bucket(u64::MAX);
        }
        Bucket(self.bucket_start(h).0 as u64)
    }

    /// Hint that [`Self::contains_from`] is asked soon.
    #[inline(always)]
    pub fn prefetch_from(&self, x: u64, bucket: Bucket) {
        let h = if self.l >= 64 { 0 } else { x >> self.l };
        self.lower_lo.prefetch(bucket.0.wrapping_sub(h) as usize);
    }

    /// Second half of [`Self::contains`]; `bucket` must be that of `x`.
    #[inline(always)]
    pub fn contains_from(&self, x: u64, bucket: Bucket) -> Option<usize> {
        if bucket.0 == u64::MAX {
            return None;
        }
        let h = if self.l >= 64 { 0 } else { x >> self.l };
        let mut pos = bucket.0 as usize;
        let mut i = pos - h as usize;
        let target = x & crate::word::mask64(self.l);
        let words = self.upper.bits().words();
        while (words[pos / 64] >> (pos % 64)) & 1 == 1 {
            let lo = self.lower_lo.get(i);
            if lo >= target {
                return (lo == target).then_some(i);
            }
            pos += 1;
            i += 1;
        }
        None
    }
}

#[cfg(test)]
mod tests {
    /// A run of ones starting near the end of a word must not look short:
    /// long buckets starting there were scanned instead of bisected.
    #[test]
    fn ones_are_counted_across_a_word_boundary() {
        for start in 0..128usize {
            for len in [0usize, 1, 7, 8, 9, 40, 64] {
                let mut words = vec![0u64; 4];
                for p in start..start + len {
                    words[p / 64] |= 1 << (p % 64);
                }
                let got = super::ones_from(&words, start) as usize;
                // exact up to the end of the next word, and never less than 8 for a longer run
                let seen = (128 - start % 64).min(len);
                assert_eq!(got, seen, "start {start} len {len}");
                assert!(len < 8 || got >= 8);
            }
        }
    }

    use super::*;

    fn lcg(state: &mut u64) -> u64 {
        *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *state >> 33
    }

    fn check<W: KmerWord>(vals: &[W], universe: u128, probes: &[W]) {
        let ef = EliasFano::<W>::new(vals, universe);
        assert_eq!(ef.len(), vals.len());
        for (i, &v) in vals.iter().enumerate() {
            assert_eq!(ef.select(i), v);
            if i + 1 < vals.len() {
                assert_eq!(ef.select_pair(i), (v, vals[i + 1]));
            }
        }
        for &x in vals.iter().chain(probes) {
            // predecessor (last index with v <= x)
            let pp = vals.partition_point(|&v| v <= x);
            let expect = if pp == 0 { None } else { Some((pp - 1, vals[pp - 1], vals.get(pp).copied())) };
            assert_eq!(ef.pred_pair(x), expect, "pred_pair({x:?})");
            let rank = vals.partition_point(|&v| v < x);
            assert_eq!(ef.rank(x), rank, "rank({x:?})");
            let expect = if rank < vals.len() && vals[rank] == x { Some(rank) } else { None };
            assert_eq!(ef.contains(x), expect, "contains({x:?})");
        }
    }

    #[test]
    fn ef_u64() {
        let mut st = 1u64;
        for &(n, ubits) in &[(0usize, 10u32), (1, 10), (10, 4), (1000, 36), (1000, 12), (5000, 62), (3000, 20)] {
            let u = 1u128 << ubits;
            let mut vals: Vec<u64> = (0..n).map(|_| (lcg(&mut st) << 31 ^ lcg(&mut st)) % u as u64).collect();
            vals.sort();
            let probes: Vec<u64> = (0..500).map(|_| (lcg(&mut st) << 31 ^ lcg(&mut st)) % u as u64).collect();
            check(&vals, u, &probes);
        }
    }

    #[test]
    fn ef_u64_full_universe() {
        let mut vals = vec![0u64, 5, 5, 5, u64::MAX - 1, u64::MAX];
        vals.sort();
        check(&vals, 1u128 << 64, &[1, 4, 6, u64::MAX - 2]);
    }

    #[test]
    fn ef_u128() {
        let mut st = 9u64;
        for &(n, ubits) in &[(1usize, 126u32), (10, 126), (1000, 126), (1000, 70), (2000, 100), (100, 128)] {
            let u = if ubits == 128 { u128::MAX } else { 1u128 << ubits };
            let rnd = |st: &mut u64| -> u128 {
                let a = (lcg(st) as u128) << 96 | (lcg(st) as u128) << 64 | (lcg(st) as u128) << 32 | lcg(st) as u128;
                a % u
            };
            let mut vals: Vec<u128> = (0..n).map(|_| rnd(&mut st)).collect();
            vals.sort();
            let probes: Vec<u128> = (0..300).map(|_| rnd(&mut st)).collect();
            check(&vals, u, &probes);
        }
    }
}
