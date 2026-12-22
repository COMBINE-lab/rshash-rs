//! The last level: k-mers (or gapped k-mers) whose minimisers were too
//! frequent at every minimiser level (port of `last_level`,
//! `process_freq_kmers`, `count_kmers`, `build_level<4>` and `FlatMap`).
//!
//! Tables and keys:
//! * contiguous k-mers: one table of canonical keys `min(fwd, rc)`;
//! * a symmetric shape: one table of canonical keys of its placements;
//! * any other shape: a table of forward keys `pext(window, w_mask)` and one
//!   of reverse keys `pext(window, w_mask_rev)`, probed with the query window
//!   and its reverse complement respectively.
//!
//! Positions are kernel starts.
//!
//! Storage: a hash set (`use_ht && !loc`), a hash map key → bucket
//! (`use_ht && loc`), or an Elias–Fano set whose rank is the bucket
//! (`!use_ht`). With `loc`, buckets delimit the text positions of each key.

use crate::bits::{BitVec, CompactVec, RankSelect};
use crate::ef::EliasFano;
use crate::io::{Reader, Writer, invalid};
use crate::word::KmerWord;
use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasherDefault, Hasher};
use std::io;

/// Fast hasher for packed k-mer keys (murmur3 `fmix64` finaliser, which
/// mixes all input bits into both the low bits used for the bucket index and
/// the high bits used for the control byte).
#[derive(Default, Clone, Copy)]
pub struct WordHasher {
    state: u64,
}

const HASH_K: u64 = 0x9E37_79B9_7F4A_7C15;

impl Hasher for WordHasher {
    #[inline(always)]
    fn finish(&self) -> u64 {
        self.state
    }
    #[inline(always)]
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    #[inline(always)]
    fn write_u64(&mut self, x: u64) {
        let mut h = self.state.rotate_left(5) ^ x;
        h ^= h >> 33;
        h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
        h ^= h >> 33;
        h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        h ^= h >> 33;
        self.state = h.wrapping_add(HASH_K);
    }
    #[inline(always)]
    fn write_u128(&mut self, x: u128) {
        self.write_u64(x as u64);
        self.write_u64((x >> 64) as u64);
    }
}

pub type WordBuildHasher = BuildHasherDefault<WordHasher>;

#[derive(Clone, Debug)]
pub enum Keys<W: KmerWord> {
    Set(HashSet<W, WordBuildHasher>),
    /// key → bucket index
    Map(HashMap<W, u32, WordBuildHasher>),
    Ef(EliasFano<W>),
}

/// One last-level table.
#[derive(Clone, Debug)]
pub struct LastTable<W: KmerWord> {
    pub keys: Keys<W>,
    /// Bucket delimiters (one bit per position + 1, ones at bucket starts).
    pub buckets: Option<RankSelect>,
    /// Text positions (window starts), grouped by bucket.
    pub positions: Option<CompactVec>,
    /// Width in bits of a key (for the Elias–Fano universe).
    pub key_bits: u32,
    /// Derived: whether the values of `Keys::Map` are the start of the key's
    /// bucket in `positions` (they fit 32 bits) instead of the bucket's
    /// number, which saves the select on `buckets` for every found key.
    direct: bool,
    /// Derived (not serialised) one-hash bit filter over the keys (8–16 bits
    /// per key): most probes of absent keys, the common case in streaming
    /// lookups, stop here without touching the table.
    filter: KeyFilter,
}

/// Hint that the memory at `p` is read soon.
#[inline(always)]
fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetching never faults, whatever the address
    unsafe {
        std::arch::x86_64::_mm_prefetch::<{ std::arch::x86_64::_MM_HINT_T0 }>(p as *const i8)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// One-hash bit filter (a Bloom filter with a single hash function).
#[derive(Clone, Debug, Default)]
struct KeyFilter {
    bits: Vec<u64>,
    mask: u64,
}

#[inline(always)]
fn fmix64(mut h: u64) -> u64 {
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    h ^ (h >> 33)
}

impl KeyFilter {
    fn new<W: KmerWord>(keys: impl Iterator<Item = W>, n: usize) -> Self {
        if n == 0 {
            return Self::default();
        }
        let nbits = (8 * n).next_power_of_two().max(64);
        let mut f = Self { bits: vec![0; nbits / 64], mask: nbits as u64 - 1 };
        for k in keys {
            let h = Self::hash(k) & f.mask;
            f.bits[(h / 64) as usize] |= 1 << (h % 64);
        }
        f
    }

    #[inline(always)]
    fn hash<W: KmerWord>(k: W) -> u64 {
        let x = k.to_u128();
        fmix64((x as u64) ^ ((x >> 64) as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
    }

    #[inline(always)]
    fn prefetch<W: KmerWord>(&self, k: W) {
        if !self.bits.is_empty() {
            let h = Self::hash(k) & self.mask;
            prefetch(self.bits.as_ptr().wrapping_add((h / 64) as usize));
        }
    }

    #[inline(always)]
    fn may_contain<W: KmerWord>(&self, k: W) -> bool {
        if self.bits.is_empty() {
            return false;
        }
        let h = Self::hash(k) & self.mask;
        // SAFETY: h <= mask < 64 * bits.len()
        (unsafe { *self.bits.get_unchecked((h / 64) as usize) } >> (h % 64)) & 1 == 1
    }
}

impl<W: KmerWord> LastTable<W> {
    /// Build from `(key, position)` pairs. Keys occurring `>= threshold` times
    /// are dropped (unless `threshold == 0`).
    pub fn build(
        mut pairs: Vec<(W, u64)>,
        key_bits: u32,
        use_ht: bool,
        loc: bool,
        threshold: u16,
        pos_width: u32,
    ) -> Self {
        pairs.sort_unstable();
        pairs.dedup();
        let mut keys: Vec<W> = Vec::new();
        let mut counts: Vec<u32> = Vec::new();
        let mut positions: Vec<u64> = Vec::new();
        let mut i = 0;
        while i < pairs.len() {
            let key = pairs[i].0;
            let mut j = i;
            while j < pairs.len() && pairs[j].0 == key {
                j += 1;
            }
            let occ = j - i;
            if threshold == 0 || occ < threshold as usize {
                keys.push(key);
                counts.push(occ as u32);
                if loc {
                    positions.extend(pairs[i..j].iter().map(|p| p.1));
                }
            }
            i = j;
        }
        drop(pairs);

        let direct = positions.len() <= u32::MAX as usize;
        let keys_struct = if use_ht {
            if loc {
                let mut map = HashMap::with_capacity_and_hasher(keys.len(), WordBuildHasher::default());
                let mut start = 0usize;
                for (b, &k) in keys.iter().enumerate() {
                    map.insert(k, if direct { start } else { b } as u32);
                    start += counts[b] as usize;
                }
                Keys::Map(map)
            } else {
                let mut set = HashSet::with_capacity_and_hasher(keys.len(), WordBuildHasher::default());
                set.extend(keys.iter().copied());
                Keys::Set(set)
            }
        } else {
            Keys::Ef(EliasFano::new(&keys, 1u128.checked_shl(key_bits).unwrap_or(u128::MAX)))
        };

        let (buckets, positions) = if loc {
            let mut bv = BitVec::new(positions.len() + 1);
            bv.set(0);
            let mut j = 0usize;
            for &c in &counts {
                j += c as usize;
                bv.set(j);
            }
            (Some(RankSelect::with_samples(bv, true, false)), Some(CompactVec::from_slice(&positions, pos_width)))
        } else {
            (None, None)
        };

        let filter = KeyFilter::new(keys.iter().copied(), keys.len());
        Self { keys: keys_struct, buckets, positions, key_bits, direct, filter }
    }

    #[inline]
    pub fn contains(&self, key: W) -> bool {
        if !self.filter.may_contain(key) {
            return false;
        }
        match &self.keys {
            Keys::Set(s) => s.contains(&key),
            Keys::Map(m) => m.contains_key(&key),
            Keys::Ef(ef) => ef.contains_clustered(key).is_some(),
        }
    }

    /// The entries stored for `key` (requires `loc`), in increasing order:
    /// text positions, with flag bits below them in canonical tables.
    #[inline]
    pub fn positions(&self, key: W) -> impl Iterator<Item = u64> + '_ {
        self.entries(self.range(key))
    }

    /// The entries of a [`Self::range`].
    #[inline]
    pub fn entries(&self, (s, e): (usize, usize)) -> impl Iterator<Item = u64> + '_ {
        // a range is empty without positions
        let pos = self.positions.as_ref();
        (s..e).map(move |i| unsafe { pos.unwrap_unchecked() }.get(i))
    }

    /// The number of positions of `key`. Every one of them is decoded (their
    /// sum is passed through `black_box`), none is stored.
    #[inline]
    pub fn count_positions(&self, key: W) -> u64 {
        self.count_range(self.range(key))
    }

    /// Of the entries of a [`Self::range`], the number with `x & m0 == v0`
    /// plus the number with `x & m1 == v1`. Every entry is decoded (their
    /// sum is passed through `black_box`).
    #[inline]
    pub fn count_flagged(&self, (s, e): (usize, usize), f0: (u64, u64), f1: (u64, u64)) -> u64 {
        let Some(pos) = self.positions.as_ref() else { return 0 };
        // SAFETY: the pointer and length are those of the vector's words
        let (done, mut acc, mut n) =
            unsafe { crate::packed::sum_flagged(pos.as_ptr(), pos.num_bytes(), pos.width() as usize, s, e - s, f0, f1) };
        for i in s + done..e {
            let x = pos.get(i);
            acc = acc.wrapping_add(x);
            n += (x & f0.0 == f0.1) as u64 + (x & f1.0 == f1.1) as u64;
        }
        std::hint::black_box(acc);
        n
    }

    /// [`Self::count_positions`] for a [`Self::range`].
    #[inline]
    pub fn count_range(&self, (s, e): (usize, usize)) -> u64 {
        let Some(pos) = self.positions.as_ref() else { return 0 };
        // SAFETY: the pointer and length are those of the vector's words
        let (done, mut acc) =
            unsafe { crate::packed::sum_fields(pos.as_ptr(), pos.num_bytes(), pos.width() as usize, s, e - s, 0, !0, [0, 0]) };
        for i in s + done..e {
            acc = acc.wrapping_add(pos.get(i));
        }
        std::hint::black_box(acc);
        (e - s) as u64
    }

    /// Hint that `key` is looked up soon.
    #[inline(always)]
    pub fn prefetch_key(&self, key: W) {
        self.filter.prefetch(key);
    }

    /// [`Self::range`] in steps, for looking up several keys at once. From
    /// a key to its entries is a chain of six or seven cache misses (the
    /// filter, the keys with their select sample, upper and lower bits, the
    /// bucket bounds with theirs, the positions). A window of a shape set
    /// asks for one key per shape and strand; with every step taken for all
    /// keys before the next, their chains run side by side.
    ///
    /// Second step, after [`Self::prefetch_key`]: whether `key` may be
    /// held. If so, the first hint for its lookup.
    #[inline(always)]
    pub fn may_hold(&self, key: W) -> bool {
        if self.buckets.is_none() || self.positions.is_none() || !self.filter.may_contain(key) {
            return false;
        }
        match &self.keys {
            Keys::Set(_) => false,
            Keys::Map(_) => true,
            Keys::Ef(ef) => {
                ef.prefetch(key);
                true
            }
        }
    }

    /// Third step: the second hint for the lookup of `key`.
    #[inline(always)]
    pub fn prefetch_bucket(&self, key: W) {
        if let Keys::Ef(ef) = &self.keys {
            ef.prefetch_bucket(key);
        }
    }

    /// Fourth step: the slot of `key` if it is held, and the first hint
    /// for its bounds.
    #[inline(always)]
    pub fn slot(&self, key: W) -> Option<usize> {
        let buckets = self.buckets.as_ref()?;
        let slot = match &self.keys {
            Keys::Set(_) => return None,
            Keys::Map(m) => *m.get(&key)? as usize,
            Keys::Ef(ef) => ef.contains_clustered(key)?,
        };
        if self.direct && matches!(self.keys, Keys::Map(_)) {
            buckets.prefetch_bits(slot + 1);
            if let Some(p) = &self.positions {
                p.prefetch(slot);
            }
        } else {
            buckets.prefetch_select1(slot);
        }
        Some(slot)
    }

    /// Fifth step: the second hint for the bounds of a [`Self::slot`].
    #[inline(always)]
    pub fn prefetch_bounds(&self, slot: usize) {
        if !(self.direct && matches!(self.keys, Keys::Map(_)))
            && let Some(buckets) = &self.buckets
        {
            buckets.prefetch_select1_bits(slot);
        }
    }

    /// Last step: the entries of a [`Self::slot`], as [`Self::range`] gives
    /// them for its key.
    #[inline(always)]
    pub fn bounds(&self, slot: usize) -> (usize, usize) {
        let Some(buckets) = &self.buckets else { return (0, 0) };
        if self.direct && matches!(self.keys, Keys::Map(_)) {
            (slot, buckets.next_one(slot + 1))
        } else {
            buckets.select1_pair(slot)
        }
    }

    /// Hint that the entries of a [`Self::range`] are read soon.
    #[inline(always)]
    pub fn prefetch_entries(&self, (s, e): (usize, usize)) {
        if s < e
            && let Some(p) = &self.positions
        {
            p.prefetch(s);
        }
    }

    /// The entries `[start, end)` of `positions` stored for `key`, see
    /// [`Self::entry`].
    #[inline]
    pub fn range(&self, key: W) -> (usize, usize) {
        let (Some(buckets), Some(_)) = (&self.buckets, &self.positions) else { return (0, 0) };
        if !self.filter.may_contain(key) {
            return (0, 0);
        }
        let b = match &self.keys {
            Keys::Set(_) => return (0, 0),
            Keys::Map(m) => match m.get(&key) {
                Some(&s) if self.direct => return (s as usize, buckets.next_one(s as usize + 1)),
                Some(&b) => b as usize,
                None => return (0, 0),
            },
            Keys::Ef(ef) => match ef.contains_clustered(key) {
                Some(b) => b,
                None => return (0, 0),
            },
        };
        buckets.select1_pair(b)
    }

    pub fn len(&self) -> usize {
        match &self.keys {
            Keys::Set(s) => s.len(),
            Keys::Map(m) => m.len(),
            Keys::Ef(ef) => ef.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn num_positions(&self) -> usize {
        self.positions.as_ref().map_or(0, |p| p.len())
    }

    /// Approximate size in bits.
    pub fn bit_size(&self) -> usize {
        let keys = match &self.keys {
            // one control byte + key per slot (as `print_info` does for gtl)
            Keys::Set(s) => s.capacity() * (W::BITS as usize + 8),
            Keys::Map(m) => m.capacity() * (W::BITS as usize + 32 + 8),
            Keys::Ef(ef) => ef.bit_size(),
        };
        keys + 64 * self.filter.bits.len()
            + self.buckets.as_ref().map_or(0, |b| b.bit_size())
            + self.positions.as_ref().map_or(0, |p| p.bit_size())
    }

    fn sorted_keys(&self) -> Vec<W> {
        let mut keys: Vec<W> = match &self.keys {
            Keys::Set(s) => s.iter().copied().collect(),
            Keys::Map(m) => {
                let mut v: Vec<(u32, W)> = m.iter().map(|(&k, &b)| (b, k)).collect();
                v.sort_unstable();
                return v.into_iter().map(|x| x.1).collect();
            }
            Keys::Ef(ef) => return ef.iter().collect(),
        };
        keys.sort_unstable();
        keys
    }

    pub fn write(&self, w: &mut Writer) -> io::Result<()> {
        w.u32(self.key_bits)?;
        match &self.keys {
            Keys::Set(_) | Keys::Map(_) => {
                w.u8(if matches!(self.keys, Keys::Set(_)) { 0 } else { 1 })?;
                // keys in sorted (= bucket) order: deterministic files
                let keys = self.sorted_keys();
                w.u64(keys.len() as u64)?;
                for k in keys {
                    write_word(w, k)?;
                }
            }
            Keys::Ef(ef) => {
                w.u8(2)?;
                ef.write(w)?;
            }
        }
        w.bool(self.buckets.is_some())?;
        if let (Some(b), Some(p)) = (&self.buckets, &self.positions) {
            b.write(w)?;
            p.write(w)?;
        }
        Ok(())
    }

    pub fn read(r: &mut Reader) -> io::Result<Self> {
        let key_bits = r.u32()?;
        let mut map_keys: Vec<W> = Vec::new();
        let keys = match r.u8()? {
            tag @ (0 | 1) => {
                let n = r.u64()? as usize;
                let mut keys = Vec::with_capacity(n);
                for _ in 0..n {
                    keys.push(read_word::<W>(r)?);
                }
                if tag == 0 {
                    let mut set = HashSet::with_capacity_and_hasher(n, WordBuildHasher::default());
                    set.extend(keys);
                    Keys::Set(set)
                } else {
                    // values are set once the buckets are known (below)
                    map_keys = keys;
                    Keys::Map(HashMap::default())
                }
            }
            2 => Keys::Ef(EliasFano::read(r)?),
            _ => return Err(invalid("bad last-level tag")),
        };
        let (buckets, positions) = if r.bool()? {
            (Some(RankSelect::read_with_samples(r, true, false)?), Some(CompactVec::read(r)?))
        } else {
            (None, None)
        };
        let direct = positions.as_ref().is_some_and(|p: &CompactVec| p.len() <= u32::MAX as usize);
        let keys = if let Keys::Map(_) = keys {
            let mut map = HashMap::with_capacity_and_hasher(map_keys.len(), WordBuildHasher::default());
            match &buckets {
                Some(b) if direct => {
                    // bucket i starts at the i-th one of the delimiters
                    let mut starts = b.bits().ones();
                    for k in map_keys {
                        let s = starts.next().ok_or_else(|| invalid("last-level buckets"))?;
                        map.insert(k, s as u32);
                    }
                }
                _ => {
                    for (b, k) in map_keys.into_iter().enumerate() {
                        map.insert(k, b as u32);
                    }
                }
            }
            Keys::Map(map)
        } else {
            keys
        };
        let mut t = Self { keys, buckets, positions, key_bits, direct, filter: KeyFilter::default() };
        let n = t.len();
        t.filter = KeyFilter::new(t.sorted_keys().into_iter(), n);
        Ok(t)
    }
}

pub fn write_word<W: KmerWord>(w: &mut Writer, x: W) -> io::Result<()> {
    if W::BITS == 64 { w.u64(x.low_u64()) } else { w.u128(x.to_u128()) }
}

pub fn read_word<W: KmerWord>(r: &mut Reader) -> io::Result<W> {
    Ok(if W::BITS == 64 { W::from_u64(r.u64()?) } else { W::from_u128_trunc(r.u128()?) })
}
