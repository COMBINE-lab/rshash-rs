//! The RSHash index (port of `class RSHash`, `build.cpp` and `io.cpp`).

use crate::bits::{BitVec, CompactVec, RankSelect};
use crate::ef::EliasFano;
use crate::hash::SEEDS;
use crate::io::{Reader, Writer, invalid};
use crate::last_level::{LastTable, WordBuildHasher};
use crate::core_map::{BuildEntry, CoreMap, Layout};
use crate::minimizer::{MinimizerParams, min_occurrences, window_minimizers};
use crate::params::{Geometry, ParamError, Params};
use crate::query::UniqueRuns;
use crate::shape::Borders;
use crate::text::Text;
use crate::word::{KmerWord, canonical};
use std::collections::{HashMap, HashSet};
use std::io;

/// One minimiser level: `R` (kept minimisers), `S` (bucket delimiters) and the
/// offsets (global text positions of the minimiser occurrences).
#[derive(Clone, Debug)]
pub struct Level {
    pub mp: MinimizerParams,
    pub threshold: u16,
    pub r: EliasFano<u64>,
    pub s: RankSelect,
    pub offsets: CompactVec,
}

impl Level {
    /// Occurrence index range `[start, end)` of the bucket with rank `rank`.
    #[inline(always)]
    pub fn bucket(&self, rank: usize) -> (usize, usize) {
        self.s.select1_pair(rank)
    }

    /// Number of distinct kept minimisers.
    pub fn num_minimizers(&self) -> usize {
        self.r.len()
    }

    /// Number of stored minimiser occurrences.
    pub fn num_occurrences(&self) -> usize {
        self.offsets.len()
    }

    fn write(&self, w: &mut Writer) -> io::Result<()> {
        self.r.write(w)?;
        self.s.write(w)?;
        self.offsets.write(w)
    }

    fn read(r: &mut Reader, mp: MinimizerParams, threshold: u16) -> io::Result<Self> {
        let rr = EliasFano::read(r)?;
        let s = RankSelect::read_with_samples(r, true, false)?;
        let offsets = CompactVec::read(r)?;
        if s.count_ones() != rr.len() + 1 || s.len() != offsets.len() + 1 {
            return Err(invalid("level size mismatch"));
        }
        Ok(Self { mp, threshold, r: rr, s, offsets })
    }
}

/// A shape placed in the window, with masks converted to the window type
/// (see [`crate::shape::AlignedShape`]).
#[derive(Clone, Copy, Debug)]
pub struct ShapeW<W: KmerWord> {
    /// Forward placement: mask and span `[start, end)` within the text window.
    pub w_mask: W,
    pub start: u32,
    pub end: u32,
    /// Reverse placement (compared against the reverse complement of the
    /// query window): mask and span `[rev_start, rev_end)`.
    pub w_mask_rev: W,
    pub rev_start: u32,
    pub rev_end: u32,
    pub weight: u32,
    /// Symmetric shape: the reverse key of a query window is the reverse
    /// complement of its forward key, so the last level stores canonical keys
    /// in one table and is probed once.
    pub canonical: bool,
    /// Index of the shape's first last-level table: the canonical table, or
    /// the forward table followed by the reverse table.
    pub table: usize,
}

impl<W: KmerWord> ShapeW<W> {
    /// Mask and span `(mask, start, len)` of the forward or reverse placement.
    #[inline(always)]
    pub fn placement(&self, forward: bool) -> (W, u32, u32) {
        if forward {
            (self.w_mask, self.start, self.end - self.start)
        } else {
            (self.w_mask_rev, self.rev_start, self.rev_end - self.rev_start)
        }
    }

    /// Canonical form of a key of this shape (`weight` bases).
    #[inline(always)]
    pub fn canonical_key(&self, key: W) -> W {
        canonical(key, key.rc(self.weight))
    }
}

/// Build statistics (reported by `print_info`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BuildStats {
    /// Number of kernel k-mers in the text.
    pub text_kmers: u64,
    /// Number of kernel k-mers that ended up in the last level.
    pub last_level_kmers: u64,
    /// Non-ACGT input characters converted to `A`.
    pub non_acgt: u64,
}

/// The RSHash dictionary over windows of type `W` (`u64` for windows of up to
/// 32 bases, `u128` up to 63).
#[derive(Clone, Debug)]
pub struct RsHash<W: KmerWord> {
    pub(crate) params: Params,
    pub(crate) geo: Geometry,
    pub(crate) text: Text,
    pub(crate) levels: Vec<Level>,
    /// Last-level tables: one canonical table without shapes; per shape one
    /// canonical table (symmetric shapes) or a forward and a reverse table
    /// (`ShapeW::table`). Positions are kernel starts.
    pub(crate) last: Vec<LastTable<W>>,
    /// Locate index with shapes: the cores of the last level with their
    /// positions; the tables then only hold the shapes of the cores marked
    /// there (see [`crate::core_map`]).
    pub(crate) core: Option<CoreMap<W>>,
    pub(crate) shapes: Vec<ShapeW<W>>,
    /// Placements within a query per window (query ends).
    pub(crate) borders: Borders,
    /// The deepest level's minimisers of the kernels stored on the last
    /// level. A query kernel reaches the last level when its minimisers are in
    /// no `R`, which holds both for kernels of the last level and for kernels
    /// that are not in the text at all; only the former have their minimiser
    /// in this (small) set, so the others skip the last-level tables. Not in
    /// the C++ implementation; answers are unaffected.
    pub(crate) last_minimizers: HashSet<u64, WordBuildHasher>,
    pub(crate) kernel_mask: W,
    pub(crate) window_mask: W,
    pub(crate) stats: BuildStats,
    /// Where the windows of the text are unique, if stored with the index
    /// ([`Self::store_unique_runs`]).
    pub(crate) unique: Option<UniqueRuns>,
}

/// What [`RsHash::read_header`] finds.
#[derive(Clone, Copy, Debug)]
pub struct Header {
    /// Size of the window type in bits (64 or 128).
    pub word_bits: u32,
    version: u32,
}

#[derive(Debug, thiserror::Error)]
pub enum BuildError {
    #[error(transparent)]
    Params(#[from] ParamError),
    #[error("window of {0} bases does not fit the {1}-bit word type")]
    Word(u32, u32),
}

/// Positions of a canonical last-level table with locate carry four flag bits
/// below the kernel start, which tell the strand of a match without reading
/// the text: whether the entry stems from the forward placement
/// (`CANON_FWD`) and/or the reverse placement (`CANON_REV`) of the text
/// window, and whether that placement's key is the smaller of the key and its
/// reverse complement (`CANON_FWD_MIN`, `CANON_REV_MIN`). A query key equals
/// the placement's key iff both are, or both are not, the smaller one.
pub(crate) const CANON_FLAG_BITS: u32 = 4;
/// Contiguous k-mers: one flag bit below each position of the last level,
/// set if the text k-mer there is not larger than its reverse complement
/// (it is the canonical key itself).
pub(crate) const KMER_FLAG_BITS: u32 = 1;
pub(crate) const CANON_FWD: u64 = 1;
pub(crate) const CANON_FWD_MIN: u64 = 2;
pub(crate) const CANON_REV: u64 = 4;
pub(crate) const CANON_REV_MIN: u64 = 8;

/// A (minimiser, position) pair of the build-time list, ordered by
/// minimiser then position.
trait Occ: Copy + Ord + Send {
    fn new(v: u64, pos: u64) -> Self;
    fn value(&self) -> u64;
    fn pos(&self) -> u64;
}

/// 12-byte pair for texts whose positions fit in 32 bits (`MinimizerInfo32`).
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Occ32 {
    v_hi: u32,
    v_lo: u32,
    pos: u32,
}

impl Occ for Occ32 {
    #[inline(always)]
    fn new(v: u64, pos: u64) -> Self {
        Self { v_hi: (v >> 32) as u32, v_lo: v as u32, pos: pos as u32 }
    }
    #[inline(always)]
    fn value(&self) -> u64 {
        ((self.v_hi as u64) << 32) | self.v_lo as u64
    }
    #[inline(always)]
    fn pos(&self) -> u64 {
        self.pos as u64
    }
}

impl Occ for (u64, u64) {
    #[inline(always)]
    fn new(v: u64, pos: u64) -> Self {
        (v, pos)
    }
    #[inline(always)]
    fn value(&self) -> u64 {
        self.0
    }
    #[inline(always)]
    fn pos(&self) -> u64 {
        self.1
    }
}

/// `get_minimizers` + `filter_freq_minimizers` + `mark_occurences`: all
/// minimiser occurrences of the fragments, sorted, keeping minimisers with at
/// most `threshold` occurrences and, with a k-mer/shape threshold
/// `kmer_threshold > 0`, fewer than `kmer_threshold` (the others are passed
/// on to the next level). Returns the kept minimisers, the bucket
/// delimiters `S` and the offsets.
#[allow(clippy::too_many_arguments)]
fn collect_minimizers<O: Occ>(
    text: &Text,
    mp: &MinimizerParams,
    frags: &[Fragment],
    threshold: usize,
    kmer_threshold: usize,
    pos_width: u32,
    log: &mut dyn FnMut(&str),
    l: usize,
) -> (Vec<u64>, BitVec, CompactVec) {
    let mut occ: Vec<O> = Vec::new();
    for f in frags {
        min_occurrences(text, mp, f.start, f.end, |v, pos| occ.push(O::new(v, pos)));
    }
    log(&format!("level {}: sorting {} minimizer occurrences...", l + 1, occ.len()));
    occ.sort_unstable();
    // at levels > 1 neighbouring fragments overlap, and an m-mer in the overlap
    // can be the minimiser of k-mers of both: keep distinct positions (as
    // upstream `filter_freq_minimizers`)
    occ.dedup();
    // groups of equal minimisers
    let groups = |mut f: Box<dyn FnMut(usize, usize) + '_>| {
        let mut i = 0;
        while i < occ.len() {
            let v = occ[i].value();
            let mut j = i + 1;
            while j < occ.len() && occ[j].value() == v {
                j += 1;
            }
            if j - i <= threshold && (kmer_threshold == 0 || j - i < kmer_threshold) {
                f(i, j);
            }
            i = j;
        }
    };
    let (mut nkeys, mut npos) = (0usize, 0usize);
    groups(Box::new(|i, j| {
        nkeys += 1;
        npos += j - i;
    }));
    let mut keys = Vec::with_capacity(nkeys);
    let mut s = BitVec::new(npos + 1);
    s.set(0);
    let mut offsets = CompactVec::new(npos, pos_width);
    let mut k = 0usize;
    groups(Box::new(|i, j| {
        keys.push(occ[i].value());
        for o in &occ[i..j] {
            offsets.set(k, o.pos());
            k += 1;
        }
        s.set(k);
    }));
    (keys, s, offsets)
}

/// A maximal run of consecutive k-mers `[start, end)` (global positions, the
/// k-mers are those fully inside the range) handed from one level to the next
/// (`SkmerInfo`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fragment {
    pub start: u64,
    pub end: u64,
}

impl<W: KmerWord> RsHash<W> {
    fn derived(params: &Params) -> Result<(Geometry, Vec<ShapeW<W>>, W, W, Borders), BuildError> {
        let geo = params.geometry()?;
        if geo.window > W::MAX_BASES {
            return Err(BuildError::Word(geo.window, W::BITS));
        }
        let mut table = 0usize;
        let shapes: Vec<ShapeW<W>> = geo
            .shapes
            .as_ref()
            .map(|s| {
                s.shapes
                    .iter()
                    .map(|a| {
                        let sh = ShapeW {
                            w_mask: W::from_u128_trunc(a.w_mask),
                            start: a.start,
                            end: a.end,
                            w_mask_rev: W::from_u128_trunc(a.w_mask_rev),
                            rev_start: a.rev_start,
                            rev_end: a.rev_end,
                            weight: a.shape.weight,
                            canonical: a.symmetric,
                            table,
                        };
                        table += if a.symmetric { 1 } else { 2 };
                        sh
                    })
                    .collect()
            })
            .unwrap_or_default();
        let borders = geo.shapes.as_ref().map_or_else(|| Borders::plain(geo.window), Borders::new);
        let kernel_mask = geo.shapes.as_ref().map_or(W::mask(2 * geo.kernel), |s| W::from_u128_trunc(s.kernel_mask));
        let window_mask = W::mask(2 * geo.window);
        Ok((geo, shapes, kernel_mask, window_mask, borders))
    }

    fn level_params(params: &Params, geo: &Geometry, l: usize) -> MinimizerParams {
        MinimizerParams::new(geo.kernel, params.m[l], SEEDS[l])
    }

    /// Build the index over `text` (`RSHash::build`).
    pub fn build(text: Text, params: &Params) -> Result<Self, BuildError> {
        Self::build_with_log(text, params, &mut |_| {})
    }

    /// Build, reporting progress messages to `log`.
    pub fn build_with_log(text: Text, params: &Params, log: &mut dyn FnMut(&str)) -> Result<Self, BuildError> {
        let (geo, shapes, kernel_mask, window_mask, borders) = Self::derived(params)?;
        let k = geo.kernel as u64;
        let pos_width = 64 - text.end().leading_zeros();

        let mut stats = BuildStats::default();
        let mut frags: Vec<Fragment> = (0..text.num_sequences())
            .map(|i| text.sequence_bounds(i))
            .filter(|&(s, e)| e - s >= k)
            .map(|(start, end)| Fragment { start, end })
            .collect();
        stats.text_kmers = frags.iter().map(|f| f.end - f.start - k + 1).sum();

        let kt = params.threshold as usize;
        let mut levels = Vec::with_capacity(params.levels as usize);
        for l in 0..params.levels as usize {
            let mp = Self::level_params(params, &geo, l);
            log(&format!("level {}: computing minimizers and positions (m={}, t={})...", l + 1, mp.m, params.t[l]));
            // (minimiser, position) pairs; 12-byte pairs when positions fit in
            // 32 bits (MinimizerInfo32 in C++)
            let (keys, s, offsets) = if text.end() <= u32::MAX as u64 {
                collect_minimizers::<Occ32>(&text, &mp, &frags, params.t[l] as usize, kt, pos_width, log, l)
            } else {
                collect_minimizers::<(u64, u64)>(&text, &mp, &frags, params.t[l] as usize, kt, pos_width, log, l)
            };
            log(&format!("level {}: build R ({} minimizers, {} occurrences)...", l + 1, keys.len(), offsets.len()));
            let r = EliasFano::new(&keys, mp.universe());
            drop(keys);
            let s = RankSelect::with_samples(s, true, false);
            let level = Level { mp, threshold: params.t[l], r, s, offsets };

            // get_frequent_skmers: maximal runs of k-mers whose minimiser is not in R
            log(&format!("level {}: collecting k-mers with frequent minimizers...", l + 1));
            let mut next = Vec::new();
            for f in &frags {
                let mut run_start: Option<u64> = None;
                let mut last = u64::MAX;
                let mut last_in = false;
                window_minimizers(&text, &mp, f.start, f.end, |pos, v| {
                    let inr = if v == last { last_in } else { level.r.contains(v).is_some() };
                    last = v;
                    last_in = inr;
                    match (inr, run_start) {
                        (false, None) => run_start = Some(pos),
                        (true, Some(s)) => {
                            next.push(Fragment { start: s, end: pos - 1 + k });
                            run_start = None;
                        }
                        _ => {}
                    }
                });
                if let Some(s) = run_start {
                    next.push(Fragment { start: s, end: f.end });
                }
            }
            frags = next;
            levels.push(level);
        }

        stats.last_level_kmers = frags.iter().map(|f| f.end - f.start - k + 1).sum();
        if params.store_last_level {
            log(&format!("build last level ({} k-mers)...", stats.last_level_kmers));
        } else {
            log(&format!("no last level, dropped {} k-mers", stats.last_level_kmers));
            frags.clear();
        }
        let layout = Self::core_layout(params, &geo, &shapes, kernel_mask);
        let (last, core) = match layout {
            Some(layout) if CoreMap::<W>::fits(stats.last_level_kmers as usize) => {
                let (last, core) =
                    Self::build_core_level(&text, params, &geo, &shapes, &frags, pos_width, layout, kernel_mask);
                log(&format!(
                    "cores: {}, {} positions in lists, {} positions in tables",
                    core.num_cores(),
                    core.num_positions(),
                    last.iter().map(|t| t.num_positions()).sum::<usize>()
                ));
                (last, Some(core))
            }
            _ => (Self::build_last_level(&text, params, &geo, &shapes, &frags, pos_width), None),
        };
        let mut last_minimizers = HashSet::default();
        if let Some(level) = levels.last() {
            for f in &frags {
                window_minimizers(&text, &level.mp, f.start, f.end, |_, v| {
                    last_minimizers.insert(v);
                });
            }
        }

        Ok(Self {
            params: params.clone(),
            geo,
            text,
            levels,
            last,
            core,
            shapes,
            borders,
            last_minimizers,
            kernel_mask,
            window_mask,
            stats,
            unique: None,
        })
    }

    /// The layout of the core map, if this index has one: locate with shapes
    /// and hash tables, `core_limit > 0`, and shapes that fit.
    fn core_layout(params: &Params, geo: &Geometry, shapes: &[ShapeW<W>], kernel_mask: W) -> Option<Layout<W>> {
        if !(params.loc && params.use_ht && params.store_last_level && params.core_limit > 0) {
            return None;
        }
        Layout::new(shapes, kernel_mask, geo.kernel, geo.overlap, geo.window)
    }

    /// The last level with a core map (`build_core_map` + `core_shapes`):
    /// every kernel position of the last level with a stored placement goes
    /// to the list of its core; the positions of the cores without a list go
    /// to the per-shape tables (Elias-Fano, as upstream's bitvector tables).
    #[allow(clippy::too_many_arguments)]
    fn build_core_level(
        text: &Text,
        params: &Params,
        geo: &Geometry,
        shapes: &[ShapeW<W>],
        frags: &[Fragment],
        pos_width: u32,
        layout: Layout<W>,
        kernel_mask: W,
    ) -> (Vec<LastTable<W>>, CoreMap<W>) {
        let (k, l) = (geo.kernel, geo.window);
        let o = geo.overlap as u64;
        // the shape value in query direction of a placement at text window `win`
        let value = |sh: &ShapeW<W>, win: W, reverse: bool| {
            if reverse { win.pext(sh.w_mask_rev).rc(sh.weight) } else { win.pext(sh.w_mask) }
        };
        // calls f(kernel start, window, placements within one sequence) for
        // every kernel position of the last level
        let scan = |f: &mut dyn FnMut(u64, W, u32)| {
            for fr in frags {
                let (_, seq_s, seq_e) = text.locate(fr.start);
                for q in fr.start..=(fr.end - k as u64) {
                    let p = q - o;
                    let mut inside = 0u32;
                    for (i, sh) in shapes.iter().enumerate() {
                        let within = |start: u32, end: u32| p + start as u64 >= seq_s && p + end as u64 <= seq_e;
                        inside |= (within(sh.start, sh.end) as u32) << (2 * i);
                        inside |= (within(sh.rev_start, sh.rev_end) as u32) << (2 * i + 1);
                    }
                    if inside != 0 {
                        f(q, text.window(p, l), inside);
                    }
                }
            }
        };
        let placements = |mask: u32| {
            (0..2 * shapes.len() as u32).filter(move |b| (mask >> b) & 1 == 1).map(|b| ((b / 2) as usize, b % 2 == 1))
        };
        // k-mer/shape threshold: the frequency of a shape value is the number
        // of text spans having it on either strand (see `build_last_level`)
        let mut counts: Vec<HashMap<W, u32>> = vec![HashMap::new(); shapes.len()];
        if params.threshold > 0 {
            scan(&mut |_, win, inside| {
                for (i, reverse) in placements(inside) {
                    *counts[i].entry(value(&shapes[i], win, reverse)).or_default() += 1;
                }
            });
        }
        let mut entries: Vec<BuildEntry> = Vec::new();
        scan(&mut |q, win, inside| {
            let mut stored = inside;
            if params.threshold > 0 {
                for (i, reverse) in placements(inside) {
                    if counts[i][&value(&shapes[i], win, reverse)] >= params.threshold as u32 {
                        stored &= !(1 << (2 * i + reverse as usize));
                    }
                }
            }
            if stored != 0 {
                let kernel = ((win & kernel_mask) >> (2 * geo.overlap)).low_u64();
                let kernel_rc = crate::word::rc64(kernel, k);
                entries.push(BuildEntry { core: kernel.min(kernel_rc), pos: q, stored, flipped: kernel > kernel_rc });
            }
        });
        drop(counts);
        entries.dedup();
        let (core, table_entries) =
            CoreMap::build(layout, entries, params.core_limit, pos_width, |q| text.window(q - o, l));

        let mut tables = Vec::new();
        for (i, sh) in shapes.iter().enumerate() {
            let is_min = |key: W| key <= key.rc(sh.weight);
            let mut fwd: Vec<(W, u64, u64)> = Vec::new();
            let mut rev: Vec<(W, u64, u64)> = Vec::new();
            for e in &table_entries {
                let win: W = text.window(e.pos - o, l);
                if (e.stored >> (2 * i)) & 1 == 1 {
                    let key = win.pext(sh.w_mask);
                    let flags = CANON_FWD | if is_min(key) { CANON_FWD_MIN } else { 0 };
                    fwd.push((if sh.canonical { sh.canonical_key(key) } else { key }, e.pos, flags));
                }
                if (e.stored >> (2 * i + 1)) & 1 == 1 {
                    let key = win.pext(sh.w_mask_rev);
                    if sh.canonical {
                        let flags = CANON_REV | if is_min(key) { CANON_REV_MIN } else { 0 };
                        fwd.push((sh.canonical_key(key), e.pos, flags));
                    } else {
                        rev.push((key, e.pos, 0));
                    }
                }
            }
            debug_assert_eq!(tables.len(), sh.table);
            tables.push(Self::shape_table(sh, fwd, true, false, pos_width));
            if !sh.canonical {
                tables.push(Self::shape_table(sh, rev, true, false, pos_width));
            }
        }
        (tables, core)
    }

    /// A last-level table of a shape from `(key, kernel start, flags)`.
    fn shape_table(
        sh: &ShapeW<W>,
        mut entries: Vec<(W, u64, u64)>,
        loc: bool,
        use_ht: bool,
        pos_width: u32,
    ) -> LastTable<W> {
        if sh.canonical && loc {
            // one position per (key, kernel start), with the flags
            // of its forward and reverse entry
            entries.sort_unstable_by_key(|e| (e.0, e.1));
            let mut pairs: Vec<(W, u64)> = Vec::with_capacity(entries.len());
            let mut last: Option<(W, u64)> = None;
            for e in entries {
                if last == Some((e.0, e.1)) {
                    pairs.last_mut().unwrap().1 |= e.2;
                } else {
                    pairs.push((e.0, (e.1 << CANON_FLAG_BITS) | e.2));
                    last = Some((e.0, e.1));
                }
            }
            LastTable::build(pairs, 2 * sh.weight, use_ht, true, 0, pos_width + CANON_FLAG_BITS)
        } else {
            let pairs = entries.into_iter().map(|e| (e.0, e.1)).collect();
            LastTable::build(pairs, 2 * sh.weight, use_ht, loc, 0, pos_width)
        }
    }

    fn build_last_level(
        text: &Text,
        params: &Params,
        geo: &Geometry,
        shapes: &[ShapeW<W>],
        frags: &[Fragment],
        pos_width: u32,
    ) -> Vec<LastTable<W>> {
        let k = geo.kernel;
        if shapes.is_empty() {
            let mut pairs: Vec<(W, u64)> = Vec::new();
            for f in frags {
                let ranks_start = f.start;
                let mut v: W = text.window(ranks_start, k);
                let mut rc = v.rc(k);
                let mask = W::mask(2 * k);
                let shift = 2 * (k - 1);
                let mut q = f.start;
                loop {
                    // the strand flag tells locate the orientation without reading the text
                    pairs.push((canonical(v, rc), (q << KMER_FLAG_BITS) | (v <= rc) as u64));
                    if q + k as u64 >= f.end {
                        break;
                    }
                    let b = text.base(q + k as u64);
                    v = (v >> 2) | (W::from_u64(b) << shift);
                    rc = ((rc << 2) | W::from_u64(b ^ 3)) & mask;
                    q += 1;
                }
            }
            vec![LastTable::build(pairs, 2 * k, params.use_ht, params.loc, params.threshold, pos_width + KMER_FLAG_BITS)]
        } else {
            // For every kernel k-mer q of the last level and every placement
            // whose span lies in q's sequence: the placement's key of the text
            // window around q, with the kernel start q as its position.
            // (Upstream keys the same windows by the start of the shape's own
            // span and scans the fragments extended by O, which also stores
            // windows whose kernel is not on the last level; those can never
            // be probed, as a key contains its kernel.)
            let o = geo.overlap as u64;
            let l = geo.window;
            let mut tables = Vec::new();
            for sh in shapes {
                // (key, kernel start, shape value in query direction, flags)
                let mut fwd: Vec<(W, u64, W, u64)> = Vec::new();
                let mut rev: Vec<(W, u64, W, u64)> = Vec::new();
                let is_min = |key: W| key <= key.rc(sh.weight);
                for f in frags {
                    let (_, seq_s, seq_e) = text.locate(f.start);
                    for q in f.start..=(f.end - k as u64) {
                        let p = q - o;
                        let inside = |start: u32, end: u32| p + start as u64 >= seq_s && p + end as u64 <= seq_e;
                        let (in_f, in_r) = (inside(sh.start, sh.end), inside(sh.rev_start, sh.rev_end));
                        if !in_f && !in_r {
                            continue;
                        }
                        let win: W = text.window(p, l);
                        if in_f {
                            let key = win.pext(sh.w_mask);
                            let flags = CANON_FWD | if is_min(key) { CANON_FWD_MIN } else { 0 };
                            fwd.push((if sh.canonical { sh.canonical_key(key) } else { key }, q, key, flags));
                        }
                        if in_r {
                            // a query finds this placement with the shape
                            // value of the window's reverse complement
                            let key = win.pext(sh.w_mask_rev);
                            let value = key.rc(sh.weight);
                            if sh.canonical {
                                let flags = CANON_REV | if is_min(key) { CANON_REV_MIN } else { 0 };
                                fwd.push((sh.canonical_key(key), q, value, flags));
                            } else {
                                rev.push((key, q, value, 0));
                            }
                        }
                    }
                }
                // k-mer/shape threshold: the frequency of a shape value is the
                // number of text spans having it on either strand. All
                // occurrences of a value share its kernel (the longest run is
                // the kernel), so they are all here and the count is exact.
                if params.threshold > 0 {
                    let mut count: HashMap<W, u32> = HashMap::new();
                    for &(_, _, v, _) in fwd.iter().chain(&rev) {
                        *count.entry(v).or_default() += 1;
                    }
                    let keep = |e: &(W, u64, W, u64)| count[&e.2] < params.threshold as u32;
                    fwd.retain(keep);
                    rev.retain(keep);
                }
                let build = |entries: Vec<(W, u64, W, u64)>| {
                    let entries = entries.into_iter().map(|e| (e.0, e.1, e.3)).collect();
                    Self::shape_table(sh, entries, params.loc, params.use_ht, pos_width)
                };
                debug_assert_eq!(tables.len(), sh.table);
                tables.push(build(fwd));
                if !sh.canonical {
                    tables.push(build(rev));
                }
            }
            tables
        }
    }

    pub fn params(&self) -> &Params {
        &self.params
    }

    pub fn geometry(&self) -> &Geometry {
        &self.geo
    }

    pub fn text(&self) -> &Text {
        &self.text
    }

    pub fn levels(&self) -> &[Level] {
        &self.levels
    }

    pub fn last_level(&self) -> &[LastTable<W>] {
        &self.last
    }

    pub fn stats(&self) -> &BuildStats {
        &self.stats
    }

    pub fn set_non_acgt(&mut self, n: u64) {
        self.stats.non_acgt = n;
    }

    /// Window length `L` (= k without shapes): the query unit.
    #[inline(always)]
    pub fn window(&self) -> u32 {
        self.geo.window
    }

    /// Kernel length `K` (= k without shapes).
    #[inline(always)]
    pub fn kernel(&self) -> u32 {
        self.geo.kernel
    }

    pub fn has_locate(&self) -> bool {
        self.params.loc
    }

    /// An index with a k-mer/shape threshold only supports locate: lookup
    /// extends hits in the text and would also report the k-mers/shapes that
    /// are not stored (`has_lookup`).
    pub fn has_lookup(&self) -> bool {
        self.params.threshold == 0
    }

    pub fn num_sequences(&self) -> usize {
        self.text.num_sequences()
    }

    /// Placements within a query per window, and the number of query units
    /// (`query_windows`): see [`Borders`].
    pub fn borders(&self) -> &Borders {
        &self.borders
    }

    /// Number of windows a query of `len` bases is scanned with
    /// (`query_windows`): `len - k + 1` for contiguous k-mers; with shapes
    /// every window in which at least one placement lies within the query.
    pub fn num_windows(&self, len: usize) -> u64 {
        self.borders.num_windows(len)
    }

    /// The window of `L` bases starting at global position `pos` (`access`).
    pub fn access(&self, pos: u64) -> W {
        self.text.window(pos, self.geo.window)
    }

    /// Whether a kernel whose deepest-level minimiser is `minimizer` can be on
    /// the last level (see `last_minimizers`).
    #[inline(always)]
    pub(crate) fn last_may_hold(&self, minimizer: u64) -> bool {
        self.last_minimizers.contains(&minimizer)
    }

    /// Kernel (fwd, rc) of a window (fwd, rc).
    #[inline(always)]
    pub(crate) fn kernel_of(&self, v: W, rc: W) -> (W, W) {
        if self.shapes.is_empty() {
            (v, rc)
        } else {
            let sh = 2 * self.geo.overlap;
            if W::BITS > 64 && self.geo.kernel <= 32 && sh > 0 && sh < 64 {
                // the kernel fits a 64-bit word: two 64-bit shifts instead
                // of a variable 128-bit one, which is several times slower
                let m = crate::word::mask64(2 * self.geo.kernel);
                let cut = |x: W| {
                    let x = x.to_u128();
                    W::from_u64((((x as u64) >> sh) | (((x >> 64) as u64) << (64 - sh))) & m)
                };
                (cut(v), cut(rc))
            } else {
                ((v & self.kernel_mask) >> sh, (rc & self.kernel_mask) >> sh)
            }
        }
    }

    // ---------------------------------------------------------------- io

    const MAGIC: &'static [u8; 8] = b"RSHASH01";
    const VERSION: u32 = 3;
    /// Version 3 followed by the unique runs. An index without them is
    /// written as version 3.
    const VERSION_RUNS: u32 = 4;

    pub fn write(&self, out: &mut dyn io::Write) -> io::Result<()> {
        let mut w = Writer::new(out);
        w.bytes(Self::MAGIC)?;
        w.u32(if self.unique.is_some() { Self::VERSION_RUNS } else { Self::VERSION })?;
        w.u32(W::BITS)?;
        self.params.write(&mut w)?;
        w.u64(self.stats.text_kmers)?;
        w.u64(self.stats.last_level_kmers)?;
        w.u64(self.stats.non_acgt)?;
        self.text.write(&mut w)?;
        w.u32(self.levels.len() as u32)?;
        for l in &self.levels {
            l.write(&mut w)?;
        }
        w.u32(self.last.len() as u32)?;
        for t in &self.last {
            t.write(&mut w)?;
        }
        w.bool(self.core.is_some())?;
        if let Some(core) = &self.core {
            core.write(&mut w)?;
        }
        let mut mins: Vec<u64> = self.last_minimizers.iter().copied().collect();
        mins.sort_unstable();
        w.vec_u64(&mins)?;
        if let Some(u) = &self.unique {
            u.write(&mut w)?;
        }
        Ok(())
    }

    /// Read the header up to (and including) the word size.
    pub fn read_header(r: &mut dyn io::Read) -> io::Result<Header> {
        let mut rd = Reader::new(r);
        let mut magic = [0u8; 8];
        rd.bytes(&mut magic)?;
        if &magic != Self::MAGIC {
            return Err(invalid("not an rshash-rs index (bad magic)"));
        }
        let version = rd.u32()?;
        if version != Self::VERSION && version != Self::VERSION_RUNS {
            return Err(invalid(&format!("unsupported index version {version}")));
        }
        Ok(Header { word_bits: rd.u32()?, version })
    }

    /// Read the body after [`Self::read_header`] returned `header`.
    pub fn read_body(input: &mut dyn io::Read, header: Header) -> io::Result<Self> {
        if header.word_bits != W::BITS {
            return Err(invalid("index word size mismatch"));
        }
        let mut r = Reader::new(input);
        let params = Params::read(&mut r)?;
        let (geo, shapes, kernel_mask, window_mask, borders) =
            Self::derived(&params).map_err(|e| invalid(&e.to_string()))?;
        let stats = BuildStats { text_kmers: r.u64()?, last_level_kmers: r.u64()?, non_acgt: r.u64()? };
        let text = Text::read(&mut r)?;
        let nlevels = r.u32()? as usize;
        if nlevels != params.levels as usize {
            return Err(invalid("level count mismatch"));
        }
        let mut levels = Vec::with_capacity(nlevels);
        for l in 0..nlevels {
            levels.push(Level::read(&mut r, Self::level_params(&params, &geo, l), params.t[l])?);
        }
        let ntables = r.u32()? as usize;
        let expected = shapes.last().map_or(1, |sh| sh.table + if sh.canonical { 1 } else { 2 });
        if ntables != expected {
            return Err(invalid("last-level table count mismatch"));
        }
        let mut last = Vec::with_capacity(ntables);
        for _ in 0..ntables {
            last.push(LastTable::read(&mut r)?);
        }
        let core = if r.bool()? {
            let layout = Self::core_layout(&params, &geo, &shapes, kernel_mask)
                .ok_or_else(|| invalid("core map in an index that cannot have one"))?;
            Some(CoreMap::read(&mut r, layout)?)
        } else {
            None
        };
        let last_minimizers = r.vec_u64()?.into_iter().collect();
        let unique = if header.version == Self::VERSION_RUNS { Some(UniqueRuns::read(&mut r)?) } else { None };
        Ok(Self {
            params,
            geo,
            text,
            levels,
            last,
            core,
            shapes,
            borders,
            last_minimizers,
            kernel_mask,
            window_mask,
            stats,
            unique,
        })
    }

    pub fn read(input: &mut dyn io::Read) -> io::Result<Self> {
        let header = Self::read_header(input)?;
        Self::read_body(input, header)
    }
}
