//! The core map (upstream `core_map.hpp`): the last level of a locate index
//! with shapes.
//!
//! Every shape contains the kernel (the *core*), so all last-level
//! occurrences a query window can have share its core. The map stores, for
//! every canonical core of the last level, the list of its text positions,
//! and with each position the bases around the core that the shapes read
//! (its *flanks*). A query finds its core with one hash probe and compares
//! its own flanks with the list, without reading the text; every position is
//! stored once for all shapes and both strands.
//!
//! A list is scanned by every query with its core. The cores with long lists
//! (more than `core_limit` positions) and the palindromic cores, which have
//! no orientation, are only marked here (size 0); their shapes are stored in
//! the per-shape tables of the last level.
//!
//! Orientation. An entry is stored in the orientation in which its core is
//! canonical: the text window `T`, or its reverse complement if the core of
//! `T` is larger than its reverse complement (the entry is *flipped*, flag
//! bit of the left word). The query window is turned likewise (`o = 1` if its
//! reverse complement is used). A hit is forward iff the entry and the query
//! were turned alike. Which bases a shape compares depends on `o` and on
//! whether the hit is forward, see [`Layout::new`].

use crate::bits::CompactVec;
use crate::index::ShapeW;
use crate::io::{Reader, Writer, invalid};
use crate::last_level::WordBuildHasher;
use crate::word::{KmerWord, mask64};
use std::collections::HashMap;
use std::io;

/// A comparison of a query with an entry: the compared flank bits, including
/// the bit that says whether the entry stores this placement.
#[derive(Clone, Copy, Debug, Default)]
struct Test {
    left: u64,
    right: u64,
    shape: u8,
    /// Applies to forward hits / to reverse hits (both if the two placements
    /// compare the same bases).
    forward: bool,
    reverse: bool,
}

pub const MAX_TESTS: usize = 2 * crate::query::MAX_SHAPES;

/// What is derived from the shapes (not stored).
#[derive(Clone, Debug)]
pub struct Layout<W: KmerWord> {
    tests: [Vec<Test>; 2],
    left_mask: W,
    right_mask: W,
    left_width: u32,
    right_width: u32,
    /// Bit of the left word set in flipped entries.
    flip_bit: u32,
    kernel: u32,
    window: u32,
}

/// The same bases in the reverse complement of a window of `length` bases.
fn mirror<W: KmerWord>(mask: W, length: u32) -> W {
    let mut out = W::ZERO;
    for i in 0..length {
        let base = (mask >> (2 * i)) & W::from_u64(3);
        out = out | (base << (2 * (length - 1 - i)));
    }
    out
}

impl<W: KmerWord> Layout<W> {
    /// `None` if the shapes do not fit: the core must fit 64 bits and each
    /// flank, with its test bits, a 64-bit word.
    pub fn new(shapes: &[ShapeW<W>], kernel_mask: W, kernel: u32, overlap: u32, window: u32) -> Option<Self> {
        if shapes.is_empty() || kernel > 32 || 2 * shapes.len() > MAX_TESTS {
            return None;
        }
        // (mask, shape, forward, reverse) per orientation of the query.
        // o = 0, the query window v is used: a forward hit is an unflipped
        // entry T with (T ^ v) & w_mask = 0; a reverse hit is a flipped entry
        // rc(T) with (T ^ rc(v)) & w_mask_rev = 0, i.e. rc(T) and v agree on
        // the mirrored reverse mask. o = 1 (rc(v) is used): mirrored likewise.
        let mut masks: [Vec<(W, u8, bool, bool)>; 2] = [Vec::new(), Vec::new()];
        let mut used = W::ZERO;
        for (o, list) in masks.iter_mut().enumerate() {
            for (i, sh) in shapes.iter().enumerate() {
                let fwd = if o == 1 { mirror(sh.w_mask, window) } else { sh.w_mask };
                let rev = if o == 1 { sh.w_mask_rev } else { mirror(sh.w_mask_rev, window) };
                if fwd == rev {
                    list.push((fwd, i as u8, true, true));
                } else {
                    list.push((fwd, i as u8, true, false));
                    list.push((rev, i as u8, false, true));
                }
                used = used | fwd | rev;
            }
        }
        let before = W::mask(2 * overlap);
        let left_mask = used & before;
        let right_mask = used & !before & !kernel_mask;
        let (left_width, right_width) = (left_mask.count_ones(), right_mask.count_ones());
        // the left word also holds the flip bit
        if left_width as usize + masks[0].len() + 1 > 64 || right_width as usize + masks[1].len() > 64 {
            return None;
        }
        let mut tests: [Vec<Test>; 2] = [Vec::new(), Vec::new()];
        for o in 0..2 {
            for (t, &(mask, shape, forward, reverse)) in masks[o].iter().enumerate() {
                let mut test = Test {
                    left: mask.pext(left_mask).low_u64(),
                    right: mask.pext(right_mask).low_u64(),
                    shape,
                    forward,
                    reverse,
                };
                if o == 0 {
                    test.left |= 1 << (left_width as usize + t);
                } else {
                    test.right |= 1 << (right_width as usize + t);
                }
                tests[o].push(test);
            }
        }
        let flip_bit = left_width + tests[0].len() as u32;
        Some(Self { tests, left_mask, right_mask, left_width, right_width, flip_bit, kernel, window })
    }

    fn widths(&self) -> (u32, u32) {
        (self.flip_bit + 1, self.right_width + self.tests[1].len() as u32)
    }

    /// The two words of an entry: the text window `win` whose core is
    /// `flipped` relative to its canonical form, and `stored`, the placements
    /// stored at this position (bit `2i`: forward placement of shape `i`, bit
    /// `2i + 1`: reverse).
    pub fn entry(&self, win: W, flipped: bool, stored: u32) -> (u64, u64) {
        let c = if flipped { win.rc(self.window) } else { win };
        let mut left = c.pext(self.left_mask).low_u64();
        let mut right = c.pext(self.right_mask).low_u64();
        for o in 0..2 {
            for (t, test) in self.tests[o].iter().enumerate() {
                // queries turned like the entry find its forward placement
                let reverse = flipped != (o == 1);
                let applies = if reverse { test.reverse } else { test.forward };
                if applies && (stored >> (2 * test.shape as u32 + reverse as u32)) & 1 == 1 {
                    if o == 0 {
                        left |= 1 << (self.left_width as usize + t);
                    } else {
                        right |= 1 << (self.right_width as usize + t);
                    }
                }
            }
        }
        left |= (flipped as u64) << self.flip_bit;
        (left, right)
    }
}

/// Outcome of a [`CoreMap::query`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Found {
    /// The core is not on the last level, or no position matches.
    Absent,
    Found,
    /// The core's shapes are stored in the per-shape tables.
    InTables,
}

#[derive(Clone, Debug)]
pub struct CoreMap<W: KmerWord> {
    layout: Layout<W>,
    /// Canonical core -> (offset, size) of its list; size 0: in the tables.
    index: HashMap<u64, (u32, u32), WordBuildHasher>,
    left: CompactVec,
    right: CompactVec,
    /// Kernel starts, increasing within a list.
    positions: CompactVec,
}

/// A position of the last level during the build: its canonical core, kernel
/// start, stored placements and whether the core is flipped.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct BuildEntry {
    pub core: u64,
    pub pos: u64,
    pub stored: u32,
    pub flipped: bool,
}

impl<W: KmerWord> CoreMap<W> {
    /// Build from all last-level positions with a stored placement.
    /// `window_at(pos)` reads the text window around the kernel at `pos`.
    /// Returns the map and the entries of the cores that go to the tables.
    pub fn build(
        layout: Layout<W>,
        mut entries: Vec<BuildEntry>,
        core_limit: u32,
        pos_width: u32,
        window_at: impl Fn(u64) -> W,
    ) -> (Self, Vec<BuildEntry>) {
        entries.sort_unstable();
        let k = layout.kernel;
        let mut index = HashMap::default();
        let mut table_entries = Vec::new();
        let (mut left, mut right, mut positions) = (Vec::new(), Vec::new(), Vec::new());
        let mut i = 0;
        while i < entries.len() {
            let core = entries[i].core;
            let mut j = i;
            while j < entries.len() && entries[j].core == core {
                j += 1;
            }
            let palindromic = crate::word::rc64(core, k) == core;
            if j - i > core_limit as usize || palindromic {
                index.insert(core, (0u32, 0u32));
                table_entries.extend_from_slice(&entries[i..j]);
            } else {
                index.insert(core, (positions.len() as u32, (j - i) as u32));
                for e in &entries[i..j] {
                    let (l, r) = layout.entry(window_at(e.pos), e.flipped, e.stored);
                    left.push(l);
                    right.push(r);
                    positions.push(e.pos);
                }
            }
            i = j;
        }
        index.shrink_to_fit();
        let (lw, rw) = layout.widths();
        let map = Self {
            layout,
            index,
            left: CompactVec::from_slice(&left, lw),
            right: CompactVec::from_slice(&right, rw),
            positions: CompactVec::from_slice(&positions, pos_width),
        };
        (map, table_entries)
    }

    /// Whether a list could not be addressed (offsets are 32 bits).
    pub fn fits(num_positions: usize) -> bool {
        num_positions <= u32::MAX as usize
    }

    pub fn num_cores(&self) -> usize {
        self.index.len()
    }

    pub fn num_positions(&self) -> usize {
        self.positions.len()
    }

    /// Look up a query window: `v` and its reverse complement `rc`, their
    /// kernels, and the placements `active` within the query. Calls
    /// `hit(kernel start, forward, shapes)` for every matching position, in
    /// increasing order; with `first`, stops at the first one.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn query(
        &self,
        v: W,
        rc: W,
        kernel: u64,
        kernel_rc: u64,
        active: u32,
        first: bool,
        mut hit: impl FnMut(u64, bool, u8),
    ) -> Found {
        let Some(&(offset, size)) = self.index.get(&kernel.min(kernel_rc)) else { return Found::Absent };
        if size == 0 {
            return Found::InTables;
        }
        let lay = &self.layout;
        let o = (kernel > kernel_rc) as usize;
        let c = if o == 1 { rc } else { v };
        // all test bits are set in the query
        let ql = c.pext(lay.left_mask).low_u64() | !mask64(lay.left_width);
        let qr = c.pext(lay.right_mask).low_u64() | !mask64(lay.right_width);
        let mut tests = [(0u64, 0u64, 0u64, 0u64, 0u8); MAX_TESTS];
        let mut n = 0;
        for t in &lay.tests[o] {
            // a test for both placements: they are the same bases of the query
            if (active >> (2 * t.shape as u32 + !t.forward as u32)) & 1 == 1 {
                tests[n] = (t.left, ql & t.left, t.right, qr & t.right, 1 << t.shape);
                n += 1;
            }
        }
        let tests = &tests[..n];
        let (s, e) = (offset as usize, offset as usize + size as usize);
        self.left.prefetch(s);
        self.right.prefetch(s);
        let mut found = false;
        let narrow = cfg!(target_endian = "little") && self.left.width() <= 57 && self.right.width() <= 57;
        #[cfg(all(
            target_arch = "x86_64",
            target_feature = "avx512f",
            target_feature = "avx512bw",
            target_feature = "avx512dq",
            target_feature = "avx512vbmi",
            target_feature = "bmi2"
        ))]
        if narrow {
            // eight entries at a time (upstream's AVX-512 scan)
            // SAFETY: the target features are enabled for the whole build
            // (see the cfg); loads are masked to the bytes of the entries
            #[allow(unused_unsafe)]
            unsafe {
                use std::arch::x86_64::*;
                let (ul, ur) = (simd::Unpack8::new(&self.left, s), simd::Unpack8::new(&self.right, s));
                let mut j = s;
                while j < e {
                    let size = (e - j).min(8);
                    let valid: __mmask8 = 0xFF >> (8 - size);
                    let (l, r) = (ul.load(j, size), ur.load(j, size));
                    let mut any = 0u8;
                    let mut per_test = [0u8; MAX_TESTS];
                    for (t, &(ml, vl, mr, vr, _)) in tests.iter().enumerate() {
                        let x = _mm512_xor_si512(_mm512_and_si512(l, _mm512_set1_epi64(ml as i64)), _mm512_set1_epi64(vl as i64));
                        let y = _mm512_xor_si512(_mm512_and_si512(r, _mm512_set1_epi64(mr as i64)), _mm512_set1_epi64(vr as i64));
                        let d = _mm512_or_si512(x, y);
                        per_test[t] = _mm512_mask_testn_epi64_mask(valid, d, d);
                        any |= per_test[t];
                    }
                    if any != 0 {
                        if first {
                            return Found::Found;
                        }
                        found = true;
                        let mut lanes = [0u64; 8];
                        _mm512_storeu_si512(lanes.as_mut_ptr().cast(), l);
                        let mut m = any;
                        while m != 0 {
                            let lane = m.trailing_zeros() as usize;
                            m &= m - 1;
                            let mut shapes = 0u8;
                            for (t, test) in tests.iter().enumerate() {
                                shapes |= ((per_test[t] >> lane) & 1) * test.4;
                            }
                            let flipped = (lanes[lane] >> lay.flip_bit) & 1 == 1;
                            hit(self.positions.get(j + lane), flipped == (o == 1), shapes);
                        }
                    }
                    j += 8;
                }
            }
            return if found { Found::Found } else { Found::Absent };
        }
        for j in s..e {
            let (l, r) = if narrow {
                (self.left.get_narrow(j), self.right.get_narrow(j))
            } else {
                (self.left.get(j), self.right.get(j))
            };
            let mut shapes = 0u8;
            for &(ml, vl, mr, vr, bit) in tests {
                if ((l & ml) ^ vl) | ((r & mr) ^ vr) == 0 {
                    shapes |= bit;
                }
            }
            if shapes != 0 {
                if first {
                    return Found::Found;
                }
                found = true;
                let flipped = (l >> lay.flip_bit) & 1 == 1;
                hit(self.positions.get(j), flipped == (o == 1), shapes);
            }
        }
        if found { Found::Found } else { Found::Absent }
    }

    /// Like [`Self::query`], counting only (what upstream's locate does):
    /// adds the number of matching (position, shape) pairs to `count`. Every
    /// matching position is read, but neither its strand nor its shapes are
    /// worked out.
    #[inline]
    pub fn count(&self, v: W, rc: W, kernel: u64, kernel_rc: u64, active: u32, count: &mut u64) -> Found {
        let Some(&(offset, size)) = self.index.get(&kernel.min(kernel_rc)) else { return Found::Absent };
        if size == 0 {
            return Found::InTables;
        }
        let lay = &self.layout;
        let o = (kernel > kernel_rc) as usize;
        let c = if o == 1 { rc } else { v };
        let ql = c.pext(lay.left_mask).low_u64() | !mask64(lay.left_width);
        let qr = c.pext(lay.right_mask).low_u64() | !mask64(lay.right_width);
        let mut tests = [(0u64, 0u64, 0u64, 0u64); MAX_TESTS];
        let mut n = 0;
        for t in &lay.tests[o] {
            if (active >> (2 * t.shape as u32 + !t.forward as u32)) & 1 == 1 {
                tests[n] = (t.left, ql & t.left, t.right, qr & t.right);
                n += 1;
            }
        }
        let tests = &tests[..n];
        let (s, e) = (offset as usize, offset as usize + size as usize);
        self.left.prefetch(s);
        self.right.prefetch(s);
        let mut matches = 0u64;
        let narrow = cfg!(target_endian = "little") && self.left.width() <= 57 && self.right.width() <= 57;
        #[cfg(all(
            target_arch = "x86_64",
            target_feature = "avx512f",
            target_feature = "avx512bw",
            target_feature = "avx512dq",
            target_feature = "avx512vbmi",
            target_feature = "bmi2"
        ))]
        if narrow {
            // SAFETY: as in `query`
            #[allow(unused_unsafe)]
            unsafe {
                use std::arch::x86_64::*;
                let (ul, ur) = (simd::Unpack8::new(&self.left, s), simd::Unpack8::new(&self.right, s));
                let mut j = s;
                while j < e {
                    let size = (e - j).min(8);
                    let valid: __mmask8 = 0xFF >> (8 - size);
                    let (l, r) = (ul.load(j, size), ur.load(j, size));
                    let mut any = 0u8;
                    for &(ml, vl, mr, vr) in tests {
                        let x = _mm512_xor_si512(_mm512_and_si512(l, _mm512_set1_epi64(ml as i64)), _mm512_set1_epi64(vl as i64));
                        let y = _mm512_xor_si512(_mm512_and_si512(r, _mm512_set1_epi64(mr as i64)), _mm512_set1_epi64(vr as i64));
                        let d = _mm512_or_si512(x, y);
                        let m: u8 = _mm512_mask_testn_epi64_mask(valid, d, d);
                        any |= m;
                        matches += m.count_ones() as u64;
                    }
                    while any != 0 {
                        std::hint::black_box(self.positions.get(j + any.trailing_zeros() as usize));
                        any &= any - 1;
                    }
                    j += 8;
                }
            }
            *count += matches;
            return if matches > 0 { Found::Found } else { Found::Absent };
        }
        for j in s..e {
            let (l, r) = if narrow {
                (self.left.get_narrow(j), self.right.get_narrow(j))
            } else {
                (self.left.get(j), self.right.get(j))
            };
            let mut m = 0u64;
            for &(ml, vl, mr, vr) in tests {
                m += (((l & ml) ^ vl) | ((r & mr) ^ vr) == 0) as u64;
            }
            if m > 0 {
                std::hint::black_box(self.positions.get(j));
                matches += m;
            }
        }
        *count += matches;
        if matches > 0 { Found::Found } else { Found::Absent }
    }

    /// Approximate size in bits (the hash table counted as upstream does:
    /// one control byte and one entry per slot).
    pub fn bit_size(&self) -> usize {
        self.index.capacity() * (64 + 64 + 8) + self.left.bit_size() + self.right.bit_size() + self.positions.bit_size()
    }

    pub fn write(&self, w: &mut Writer) -> io::Result<()> {
        // sorted: deterministic files
        let mut cores: Vec<(u64, (u32, u32))> = self.index.iter().map(|(&k, &v)| (k, v)).collect();
        cores.sort_unstable();
        w.u64(cores.len() as u64)?;
        for (k, (offset, size)) in cores {
            w.u64(k)?;
            w.u32(offset)?;
            w.u32(size)?;
        }
        self.left.write(w)?;
        self.right.write(w)?;
        self.positions.write(w)
    }

    pub fn read(r: &mut Reader, layout: Layout<W>) -> io::Result<Self> {
        let n = r.u64()? as usize;
        let mut index = HashMap::with_capacity_and_hasher(n, WordBuildHasher::default());
        for _ in 0..n {
            let k = r.u64()?;
            index.insert(k, (r.u32()?, r.u32()?));
        }
        let left = CompactVec::read(r)?;
        let right = CompactVec::read(r)?;
        let positions = CompactVec::read(r)?;
        if left.len() != positions.len() || right.len() != positions.len() {
            return Err(invalid("core map lists differ in length"));
        }
        Ok(Self { layout, index, left, right, positions })
    }
}

#[cfg(all(
    target_arch = "x86_64",
    target_feature = "avx512f",
    target_feature = "avx512bw",
    target_feature = "avx512dq",
    target_feature = "avx512vbmi",
    target_feature = "bmi2"
))]
mod simd {
    use crate::bits::CompactVec;
    use std::arch::x86_64::*;

    /// Reads 8 consecutive entries of a compact vector (width <= 57) at once
    /// (upstream `Unpack8`). Every 8th entry has the same bit offset within
    /// its byte, so the shuffle is computed once for the entries `first`,
    /// `first + 8`, ...
    pub struct Unpack8 {
        data: *const u8,
        width: usize,
        bytes: __m512i,
        shifts: __m512i,
        mask: __m512i,
    }

    impl Unpack8 {
        #[inline(always)]
        pub fn new(v: &CompactVec, first: usize) -> Self {
            let width = v.width() as usize;
            // SAFETY: the features are enabled for the whole build
            #[allow(unused_unsafe)]
            unsafe {
                let bits = _mm512_add_epi64(
                    _mm512_set1_epi64(((first * width) & 7) as i64),
                    _mm512_mullo_epi64(_mm512_set_epi64(7, 6, 5, 4, 3, 2, 1, 0), _mm512_set1_epi64(width as i64)),
                );
                // the 8 bytes from the first byte of each entry
                let bytes = _mm512_add_epi64(
                    _mm512_mullo_epi64(_mm512_srli_epi64::<3>(bits), _mm512_set1_epi64(0x0101_0101_0101_0101)),
                    _mm512_set1_epi64(0x0706_0504_0302_0100),
                );
                let shifts = _mm512_and_si512(bits, _mm512_set1_epi64(7));
                let mask = _mm512_set1_epi64(crate::word::mask64(width as u32) as i64);
                Self { data: v.as_ptr(), width, bytes, shifts, mask }
            }
        }

        /// The entries `[j, j + n)`, `1 <= n <= 8`, `j = first (mod 8)`.
        ///
        /// # Safety
        /// The entries must exist in the vector this was made for.
        #[inline(always)]
        pub unsafe fn load(&self, j: usize, n: usize) -> __m512i {
            let bit = j * self.width;
            let no_bytes = ((bit & 7) + (n - 1) * self.width) / 8 + 8;
            // SAFETY: only the bytes of the entries (within the vector and
            // its padding word) are read
            #[allow(unused_unsafe)]
            unsafe {
                let x = _mm512_maskz_loadu_epi8(_bzhi_u64(!0, no_bytes as u32), self.data.add(bit >> 3).cast());
                _mm512_and_si512(_mm512_srlv_epi64(_mm512_permutexvar_epi8(self.bytes, x), self.shifts), self.mask)
            }
        }
    }
}
