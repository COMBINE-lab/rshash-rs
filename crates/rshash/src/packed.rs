//! Reading runs of fixed-width bit-packed entries (little-endian words).
//!
//! Eight entries of `width` bits take `width` bytes, so every block of
//! eight starts at the same bit of a byte. With AVX-512 VBMI a block is
//! one 64-byte load, a byte permutation that puts the 8 bytes around each
//! entry into a 64-bit lane, and a per-lane shift. Without it the entries
//! are read one at a time.

/// Largest entry width the fast loops take: an entry and the up to 7 bits
/// before it must fit in 8 bytes.
pub const MAX_WIDTH: usize = 57;

#[inline(always)]
fn entry_mask(width: usize) -> u64 {
    if width >= 64 { !0 } else { (1u64 << width) - 1 }
}

/// One entry by an unaligned 8-byte load.
///
/// # Safety
/// `bit / 8 + 8` must not exceed the length of the allocation at `base`.
#[inline(always)]
unsafe fn read(base: *const u8, bit: usize, mask: u64) -> u64 {
    // SAFETY: the caller guarantees the 8 bytes are readable
    (u64::from_le(unsafe { base.add(bit >> 3).cast::<u64>().read_unaligned() }) >> (bit & 7)) & mask
}

/// The number of entries `i` in `start..start + len` whose 8-byte load
/// stays inside `bytes` bytes, as a prefix of the range.
#[inline(always)]
fn readable(bytes: usize, width: usize, start: usize, len: usize) -> usize {
    if width == 0 || bytes < 8 {
        return 0;
    }
    // entry i is readable iff i * width / 8 + 8 <= bytes
    let last = ((bytes - 8) * 8 + 7) / width;
    len.min((last + 1).saturating_sub(start))
}

#[cfg(all(target_arch = "x86_64", target_feature = "avx512f", target_feature = "avx512vbmi"))]
mod simd {
    use std::arch::x86_64::*;

    /// Calls `block` with entries `start + 8j ..` in the lanes of a vector
    /// (bits above an entry are not cleared), for as many whole blocks as
    /// can be loaded inside `bytes`. Returns the number of entries passed.
    ///
    /// # Safety
    /// `base` must be valid for `bytes` bytes and `width <= MAX_WIDTH`.
    #[inline(always)]
    pub unsafe fn blocks(
        base: *const u8,
        bytes: usize,
        width: usize,
        start: usize,
        len: usize,
        mut block: impl FnMut(__m512i),
    ) -> usize {
        let bit = start * width;
        let (mut byte, phase) = (bit >> 3, bit & 7);
        let mut idx = [0u8; 64];
        let mut shifts = [0u64; 8];
        for j in 0..8 {
            let off = phase + j * width;
            shifts[j] = (off & 7) as u64;
            for b in 0..8 {
                idx[8 * j + b] = ((off >> 3) + b) as u8;
            }
        }
        // SAFETY: plain loads of local arrays
        let (idx, shifts) = unsafe { (_mm512_loadu_si512(idx.as_ptr().cast()), _mm512_loadu_si512(shifts.as_ptr().cast())) };
        let mut done = 0;
        while done + 8 <= len && byte + 64 <= bytes {
            // SAFETY: byte + 64 <= bytes
            let data = unsafe { _mm512_loadu_si512(base.add(byte).cast()) };
            // SAFETY: the features are enabled for the whole build
            block(unsafe { _mm512_srlv_epi64(_mm512_permutexvar_epi8(idx, data), shifts) });
            byte += width;
            done += 8;
        }
        done
    }

    #[inline(always)]
    pub fn hsum(v: __m512i) -> u64 {
        // SAFETY: the features are enabled for the whole build (cfg above)
        unsafe { _mm512_reduce_add_epi64(v) as u64 }
    }
}

/// Over the entries `e` of `start..start + len`, the wrapping sum of
/// `((e >> shift) & mask) + add[e & 1]`: a position field and one of two
/// offsets chosen by the lowest bit. Returns how many entries were read (a
/// prefix; the rest would need loads past `bytes`) and the sum.
///
/// # Safety
/// `base` must be valid for reads of `bytes` bytes.
#[inline(always)]
#[allow(unused_assignments)]
pub unsafe fn sum_fields(
    base: *const u8,
    bytes: usize,
    width: usize,
    start: usize,
    len: usize,
    shift: u32,
    mask: u64,
    add: [u64; 2],
) -> (usize, u64) {
    if width == 0 || width > MAX_WIDTH || cfg!(target_endian = "big") {
        return (0, 0);
    }
    let n = readable(bytes, width, start, len);
    let mask = (entry_mask(width) >> shift) & mask;
    let (mut done, mut acc) = (0usize, 0u64);
    #[cfg(all(target_arch = "x86_64", target_feature = "avx512f", target_feature = "avx512vbmi"))]
    {
        use std::arch::x86_64::*;
        // SAFETY: the features are enabled for the whole build; loads as for this function
        unsafe {
        let (vmask, one) = (_mm512_set1_epi64(mask as i64), _mm512_set1_epi64(1));
        let (a0, a1) = (_mm512_set1_epi64(add[0] as i64), _mm512_set1_epi64(add[1] as i64));
        let count = _mm_cvtsi32_si128(shift as i32);
        let mut vacc = _mm512_setzero_si512();
        done = simd::blocks(base, bytes, width, start, n, |e| {
                let pos = _mm512_and_si512(_mm512_srl_epi64(e, count), vmask);
                let off = _mm512_mask_blend_epi64(_mm512_test_epi64_mask(e, one), a0, a1);
                vacc = _mm512_add_epi64(vacc, _mm512_add_epi64(pos, off));
            });
            acc = simd::hsum(vacc);
        }
    }
    let emask = entry_mask(width);
    for i in start + done..start + n {
        // SAFETY: entry i < start + n is readable
        let e = unsafe { read(base, i * width, emask) };
        acc = acc.wrapping_add(((e >> shift) & mask).wrapping_add(add[(e & 1) as usize]));
    }
    (n, acc)
}

/// Over the entries `x` of `start..start + len`: how many were read (a
/// prefix), their wrapping sum, and the number with `x & m0 == v0` plus
/// the number with `x & m1 == v1`.
///
/// # Safety
/// `base` must be valid for reads of `bytes` bytes.
#[inline(always)]
#[allow(unused_assignments)]
pub unsafe fn sum_flagged(
    base: *const u8,
    bytes: usize,
    width: usize,
    start: usize,
    len: usize,
    (m0, v0): (u64, u64),
    (m1, v1): (u64, u64),
) -> (usize, u64, u64) {
    if width == 0 || width > MAX_WIDTH || cfg!(target_endian = "big") {
        return (0, 0, 0);
    }
    let n = readable(bytes, width, start, len);
    let emask = entry_mask(width);
    let (mut done, mut acc, mut hits) = (0usize, 0u64, 0u64);
    #[cfg(all(target_arch = "x86_64", target_feature = "avx512f", target_feature = "avx512vbmi"))]
    {
        use std::arch::x86_64::*;
        // SAFETY: the features are enabled for the whole build; loads as for this function
        unsafe {
        let vmask = _mm512_set1_epi64(emask as i64);
        let (vm0, vv0) = (_mm512_set1_epi64(m0 as i64), _mm512_set1_epi64(v0 as i64));
        let (vm1, vv1) = (_mm512_set1_epi64(m1 as i64), _mm512_set1_epi64(v1 as i64));
        let mut vacc = _mm512_setzero_si512();
        done = simd::blocks(base, bytes, width, start, n, |e| {
                let x = _mm512_and_si512(e, vmask);
                vacc = _mm512_add_epi64(vacc, x);
                let k0 = _mm512_cmpeq_epi64_mask(_mm512_and_si512(x, vm0), vv0);
                let k1 = _mm512_cmpeq_epi64_mask(_mm512_and_si512(x, vm1), vv1);
                hits += (k0.count_ones() + k1.count_ones()) as u64;
            });
            acc = simd::hsum(vacc);
        }
    }
    for i in start + done..start + n {
        // SAFETY: entry i < start + n is readable
        let x = unsafe { read(base, i * width, emask) };
        acc = acc.wrapping_add(x);
        hits += (x & m0 == v0) as u64 + (x & m1 == v1) as u64;
    }
    (n, acc, hits)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn get(words: &[u64], width: usize, i: usize) -> u64 {
        let (w, o) = (i * width / 64, i * width % 64);
        let mut v = words[w] >> o;
        if o + width > 64 {
            v |= words[w + 1] << (64 - o);
        }
        v & entry_mask(width)
    }

    #[test]
    fn sums_equal_entry_by_entry() {
        let mut s = 0x9e3779b97f4a7c15u64;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for width in 1..=MAX_WIDTH {
            let total = 300;
            let words: Vec<u64> = (0..(total * width).div_ceil(64)).map(|_| next()).collect();
            let bytes = words.len() * 8;
            for (start, len) in [(0, total), (1, 77), (5, 8), (13, 200), (250, 50), (299, 1), (7, 0)] {
                for shift in [0u32, 1, 3] {
                    let mask = entry_mask(width.saturating_sub(shift as usize + 2).max(1));
                    let add = [next() >> 20, next() >> 20];
                    // SAFETY: the words are `bytes` long
                    let (n, acc) = unsafe { sum_fields(words.as_ptr().cast(), bytes, width, start, len, shift, mask, add) };
                    assert!(n <= len);
                    let mut exp = 0u64;
                    for i in start..start + n {
                        let e = get(&words, width, i);
                        exp = exp.wrapping_add(((e >> shift) & mask) + add[(e & 1) as usize]);
                    }
                    assert_eq!(acc, exp, "width {width} start {start} len {len} shift {shift}");
                }
                let (m0, v0, m1, v1) = (3u64, next() & 3, 5u64, next() & 5);
                // SAFETY: as above
                let (n, acc, hits) = unsafe { sum_flagged(words.as_ptr().cast(), bytes, width, start, len, (m0, v0), (m1, v1)) };
                let (mut ea, mut eh) = (0u64, 0u64);
                for i in start..start + n {
                    let x = get(&words, width, i);
                    ea = ea.wrapping_add(x);
                    eh += (x & m0 == v0) as u64 + (x & m1 == v1) as u64;
                }
                assert_eq!((acc, hits), (ea, eh), "width {width} start {start} len {len}");
                // everything but entries at the very end is read by the fast loops
                if start + len + 8 <= total.saturating_sub(64 / width + 8) {
                    assert_eq!(n, len);
                }
            }
        }
    }
}
