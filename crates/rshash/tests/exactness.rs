//! End-to-end exactness: every query answer (point lookup, streaming lookup,
//! point locate, streaming locate) must equal a brute-force oracle, for all
//! combinations of levels, last-level variants, window sizes and shapes.

use rshash::query::Hit;
use rshash::text::Text;
use rshash::{KmerWord, Params, RsHash};
use std::collections::{BTreeMap, BTreeSet, HashMap};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        // splitmix64
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn random_seq(rng: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

fn rc_seq(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// A text mixing random sequences, repeats (to create frequent minimisers
/// and push k-mers to deeper levels), palindromes and tiny/empty sequences.
fn make_text(seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let mut seqs = Vec::new();
    for _ in 0..6 {
        let n = 50 + rng.below(400) as usize;
        seqs.push(random_seq(&mut rng, n));
    }
    // highly repetitive: a motif repeated with rare mutations
    let motif = random_seq(&mut rng, 23);
    for _ in 0..3 {
        let mut s = Vec::new();
        for _ in 0..30 {
            s.extend_from_slice(&motif);
        }
        for _ in 0..5 {
            let i = rng.below(s.len() as u64) as usize;
            s[i] = b"ACGT"[rng.below(4) as usize];
        }
        seqs.push(s);
    }
    // low-complexity
    seqs.push(b"A".repeat(120));
    seqs.push(b"AC".repeat(70));
    // reverse-complemented copy of a sequence (both strands present)
    let c = rc_seq(&seqs[0]);
    seqs.push(c);
    seqs.push(Vec::new());
    seqs.push(b"ACGTTGCA".to_vec());
    seqs
}

fn make_queries(seqs: &[Vec<u8>], seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let mut qs = Vec::new();
    for s in seqs {
        qs.push(s.clone());
        qs.push(rc_seq(s));
        // mutated copy
        let mut m = s.clone();
        for _ in 0..(s.len() / 40 + 1) {
            if !m.is_empty() {
                let i = rng.below(m.len() as u64) as usize;
                m[i] = b"ACGT"[rng.below(4) as usize];
            }
        }
        qs.push(m);
    }
    // chimera across sequence boundaries (must not match across them)
    let mut chim = seqs[0][seqs[0].len() - 20..].to_vec();
    chim.extend_from_slice(&seqs[1][..20]);
    qs.push(chim);
    for _ in 0..5 {
        qs.push(random_seq(&mut rng, 200));
    }
    qs
}

/// One shape of the oracle, straight from its definition: care offsets in
/// query direction, and where its kernel lies.
struct OShape {
    care: Vec<usize>,
    len: usize,
    /// Offset of the kernel within the shape for a forward match (the first
    /// `K` bases of the longest run) ...
    kernel_fwd: usize,
    /// ... and for a match on the other strand (the last `K` bases of the run).
    kernel_rev: usize,
}

/// Brute-force oracle, independent of the index's aligned windows:
///
/// a shape occurrence of the query at offset `a` matches the text span at `x`
/// (lying in one sequence)
/// * forward if `Q[a + c] == T[x + c]` for all care offsets `c`,
/// * reverse if `Q[a + c] == comp(T[x + len - 1 - c])` for all `c`
///   (the shape in query direction on the other strand of the text).
///
/// The hit is reported for the query window whose kernel is the occurrence's
/// kernel, at the text position of that kernel.
struct Oracle {
    shapes: Vec<OShape>,
    /// per shape: gapped key of every text span → span starts
    fwd: Vec<KeyMap>,
    /// per shape: gapped key of the reverse complement of every text span
    rev: Vec<KeyMap>,
    /// kernel length
    k: usize,
    /// k-mer/shape threshold: occurrences of shape values found `threshold`
    /// times or more in the text (on both strands) are not reported; 0 = all
    threshold: usize,
}

/// Gapped key (the care bases) → starts of the text spans having it.
type KeyMap = HashMap<Vec<u8>, Vec<u64>>;
type Expect = BTreeMap<usize, BTreeSet<Hit>>;

impl Oracle {
    fn new<W: KmerWord>(idx: &RsHash<W>) -> Self {
        let g = idx.geometry();
        let k = g.kernel as usize;
        let shapes: Vec<OShape> = match &g.shapes {
            None => vec![OShape { care: (0..k).collect(), len: k, kernel_fwd: 0, kernel_rev: 0 }],
            Some(s) => s
                .shapes
                .iter()
                .map(|a| {
                    let v = a.shape.value;
                    let len = a.shape.length as usize;
                    let run = a.shape.run;
                    OShape {
                        care: (0..len).filter(|&i| (v >> i) & 1 == 1).collect(),
                        len,
                        kernel_fwd: run.start as usize,
                        kernel_rev: (run.start + run.len) as usize - k,
                    }
                })
                .collect(),
        };
        let text = idx.text();
        let (mut fwd, mut rev) = (Vec::new(), Vec::new());
        for sh in &shapes {
            let (mut mf, mut mr): (KeyMap, KeyMap) = Default::default();
            for i in 0..text.num_sequences() {
                let (s, e) = text.sequence_bounds(i);
                let t = text.ranks(s, e);
                if t.len() < sh.len {
                    continue;
                }
                for x in 0..=t.len() - sh.len {
                    let kf: Vec<u8> = sh.care.iter().map(|&c| t[x + c]).collect();
                    let kr: Vec<u8> = sh.care.iter().map(|&c| t[x + sh.len - 1 - c] ^ 3).collect();
                    mf.entry(kf).or_default().push(s + x as u64);
                    mr.entry(kr).or_default().push(s + x as u64);
                }
            }
            fwd.push(mf);
            rev.push(mr);
        }
        Self { shapes, fwd, rev, k, threshold: idx.params().threshold as usize }
    }

    /// Expected hits per query window (keyed by the kernel's position in the
    /// query); every window with a shape occurrence inside the query has an
    /// entry, possibly empty.
    fn expect(&self, q: &[u8]) -> Expect {
        let r: Vec<u8> = q.iter().map(|&c| rshash::alphabet::rank(c)).collect();
        let mut merged: BTreeMap<usize, BTreeMap<(u64, bool), u8>> = BTreeMap::new();
        for (i, sh) in self.shapes.iter().enumerate() {
            if r.len() < sh.len {
                continue;
            }
            for a in 0..=r.len() - sh.len {
                let key: Vec<u8> = sh.care.iter().map(|&c| r[a + c]).collect();
                let frequency =
                    self.fwd[i].get(&key).map_or(0, |v| v.len()) + self.rev[i].get(&key).map_or(0, |v| v.len());
                let stored = self.threshold == 0 || frequency < self.threshold;
                let wf = merged.entry(a + sh.kernel_fwd).or_default();
                for &x in self.fwd[i].get(&key).into_iter().flatten().filter(|_| stored) {
                    *wf.entry((x + sh.kernel_fwd as u64, true)).or_default() |= 1 << i;
                }
                let wr = merged.entry(a + sh.kernel_rev).or_default();
                for &x in self.rev[i].get(&key).into_iter().flatten().filter(|_| stored) {
                    // the kernel on the text: the first K bases of the reversed run
                    let kernel = x + (sh.len - sh.kernel_rev - self.kernel()) as u64;
                    *wr.entry((kernel, false)).or_default() |= 1 << i;
                }
            }
        }
        merged
            .into_iter()
            .map(|(w, hits)| {
                (w, hits.into_iter().map(|((pos, forward), shapes)| Hit { pos, forward, shapes }).collect())
            })
            .collect()
    }

    fn kernel(&self) -> usize {
        self.k
    }
}

fn check_index<W: KmerWord>(seqs: &[Vec<u8>], params: &Params, queries: &[Vec<u8>]) -> (u64, u64) {
    let text = Text::from_sequences(seqs);
    let idx = RsHash::<W>::build(text, params).unwrap_or_else(|e| panic!("{params:?}: {e}"));
    let oracle = Oracle::new(&idx);
    let l = idx.window() as usize;
    let o = idx.geometry().overlap as usize;
    if std::env::var("RSHASH_TEST_VERBOSE").is_ok() {
        let occ: Vec<usize> = idx.levels().iter().map(|lv| lv.num_occurrences()).collect();
        let last: usize = idx.last_level().iter().map(|t| t.len()).sum();
        eprintln!(
            "L={} K={} levels={} t={:?} ht={} loc={} shapes={} occ={:?} last_kmers={} last_keys={}",
            l,
            idx.kernel(),
            params.levels,
            params.t,
            params.use_ht,
            params.loc,
            params.shapes.len(),
            occ,
            idx.stats().last_level_kmers,
            last
        );
    }
    let mut eng_opt = idx.has_lookup().then(|| idx.streaming_lookup());
    let mut leng = idx.streaming_locate();
    let (mut total, mut positive) = (0u64, 0u64);
    for q in queries {
        let expect = oracle.expect(q);
        let qs = String::from_utf8_lossy(q);
        if idx.has_locate() {
            // counting only gives the numbers of the reported hits
            let mut by_hits = (0u64, 0u64);
            by_hits.0 = idx.streaming_locate().query(q, |_, h| by_hits.1 += h.iter().map(|x| x.shapes.count_ones() as u64).sum::<u64>());
            assert_eq!(idx.streaming_locate().count(q), by_hits, "locate count {params:?} of {qs:?}");
            // the minimiser lookahead (used on large indexes) changes nothing
            let mut ahead = idx.streaming_locate();
            ahead.force_lookahead();
            let (mut plain_hits, mut ahead_hits) = (Vec::new(), Vec::new());
            idx.streaming_locate().query(q, |i, h| plain_hits.push((i, h.to_vec())));
            ahead.query(q, |i, h| ahead_hits.push((i, h.to_vec())));
            assert!(plain_hits == ahead_hits, "lookahead differs {params:?} of {qs:?}");
            ahead.force_lookahead();
            assert_eq!(ahead.count(q), by_hits, "lookahead count {params:?} of {qs:?}");
        }
        assert_eq!(idx.num_windows(q.len()), expect.len() as u64, "number of windows {params:?} of {qs:?}");
        // full windows of the query (all placements within it), by kernel position
        let ranks: Vec<u8> = q.iter().map(|&c| rshash::alphabet::rank(c)).collect();
        let wins: Vec<(usize, W)> =
            rshash::word::windows::<W>(&ranks, l as u32).enumerate().map(|(ws, x)| (ws + o, x.0)).collect();
        let n;
        if idx.has_lookup() {
            // point lookup
            for &(i, v) in &wins {
                assert_eq!(idx.lookup(v), !expect[&i].is_empty(), "point lookup {params:?} window {i} of {qs:?}");
            }
            // streaming lookup
            let mut got: BTreeMap<usize, bool> = BTreeMap::new();
            n = eng_opt
                .as_mut()
                .unwrap()
                .query_with(q, |i, f| assert!(got.insert(i, f).is_none(), "window {i} reported twice"));
            assert_eq!(
                got.keys().collect::<Vec<_>>(),
                expect.keys().collect::<Vec<_>>(),
                "streaming lookup windows {params:?} of {qs:?}"
            );
            for (i, &f) in &got {
                assert_eq!(f, !expect[i].is_empty(), "streaming lookup {params:?} window {i} of {qs:?}");
            }
            assert_eq!(n, expect.values().filter(|e| !e.is_empty()).count() as u64);
            total += expect.len() as u64;
            positive += n;
        } else {
            // locate-only index: count the positive windows from the oracle
            n = expect.values().filter(|e| !e.is_empty()).count() as u64;
            total += expect.len() as u64;
            positive += n;
        }
        if params.loc {
            for &(i, v) in &wins {
                let mut out = Vec::new();
                idx.locate(v, &mut out);
                let got: BTreeSet<Hit> = out.iter().copied().collect();
                assert_eq!(got.len(), out.len(), "duplicate hits");
                assert_eq!(got, expect[&i], "point locate {params:?} window {i} of {qs:?}");
            }
            // per-k-mer engine: every hit must be a true occurrence; jumps and
            // resets interleaved with consecutive runs
            if idx.geometry().shapes.is_none() && !wins.is_empty() && idx.has_lookup() {
                let mut ks = rshash::KmerStream::new(&idx);
                for i in 0..wins.len() {
                    if i % 37 == 5 {
                        ks.reset();
                    }
                    let j = if i % 11 == 3 { (i * 7) % wins.len() } else { i };
                    let v = wins[j].1;
                    let got = ks.lookup(v, v.rc(l as u32));
                    match got {
                        None => assert!(expect[&j].is_empty(), "KmerStream missed {params:?} window {j}"),
                        Some(h) => {
                            assert!(
                                expect[&j].contains(&Hit { pos: h.pos, forward: h.forward, shapes: 1 }),
                                "KmerStream bad hit {params:?} window {j}: {h:?}"
                            );
                            let (sid, s0, e0) = idx.text().locate(h.pos);
                            assert_eq!((sid, s0, e0), (h.seq_id, h.seq_start, h.seq_end));
                        }
                    }
                }
            }
            // whole queries, with and without prefetching
            if idx.geometry().shapes.is_none() && idx.has_lookup() {
                let ranks: Vec<u8> = q.iter().map(|&c| rshash::alphabet::rank(c)).collect();
                let want: Vec<usize> = expect.iter().filter(|(_, e)| !e.is_empty()).map(|(&i, _)| i).collect();
                for ahead in [false, true] {
                    let mut ks = rshash::KmerStream::new(&idx);
                    if ahead {
                        ks.force_lookahead();
                    }
                    let mut got = Vec::new();
                    ks.query(&ranks, |i, h| {
                        let hit = Hit { pos: h.pos, forward: h.forward, shapes: 1 };
                        assert!(expect[&i].contains(&hit), "KmerStream::query bad hit {params:?} window {i}: {h:?}");
                        got.push(i);
                    });
                    assert_eq!(got, want, "KmerStream::query {params:?}, prefetching: {ahead}");
                }
            }
            let mut seen = Vec::new();
            leng.query(q, |i, hits| {
                let got: BTreeSet<Hit> = hits.iter().copied().collect();
                assert_eq!(got.len(), hits.len(), "duplicate hits");
                assert_eq!(got, expect[&i], "streaming locate {params:?} window {i} of {qs:?}");
                seen.push(i);
            });
            assert_eq!(seen, expect.keys().copied().collect::<Vec<_>>(), "streaming locate windows {params:?}");
            // the location of every hit
            let table = rshash::SequenceTable::of_text(idx.text());
            let (mut n, mut sum) = (0, 0u64);
            for h in expect.values().flatten() {
                let ((sequence, position), times) = (idx.hit_position(h), h.shapes.count_ones() as u64);
                n += times;
                sum = sum.wrapping_add(rshash::location::location_hash(sequence as u64, position, h.forward).wrapping_mul(times));
            }
            let mut sink = rshash::LocationSink::<true>::new(&table);
            leng.locate(q, &mut sink);
            assert_eq!((sink.positions, sink.checksum), (n, sum), "locations {params:?} of {qs:?}");
        }
    }
    // serialisation round trip: identical bytes and answers
    let mut bytes = Vec::new();
    idx.write(&mut bytes).unwrap();
    let idx2 = RsHash::<W>::read(&mut &bytes[..]).unwrap();
    let mut bytes2 = Vec::new();
    idx2.write(&mut bytes2).unwrap();
    assert!(bytes == bytes2, "re-serialisation differs");
    if idx.has_lookup() {
        let mut eng2 = idx2.streaming_lookup();
        let mut eng1 = idx.streaming_lookup();
        for q in queries {
            assert_eq!(eng1.query(q), eng2.query(q));
        }
    } else {
        let (mut l1, mut l2) = (idx.streaming_locate(), idx2.streaming_locate());
        for q in queries {
            let (mut a, mut b) = (Vec::new(), Vec::new());
            l1.query(q, |i, h| a.push((i, h.to_vec())));
            l2.query(q, |i, h| b.push((i, h.to_vec())));
            assert_eq!(a, b);
        }
    }
    (total, positive)
}

fn grid<W: KmerWord>(ks: &[(u32, [u32; 3])], shape_sets: &[Vec<u64>], seed: u64) {
    let seqs = make_text(seed);
    let queries = make_queries(&seqs, seed + 1);
    for &(k, m) in ks {
        for shapes in shape_sets {
            for levels in 1..=3 {
                for &t in &[[64u16, 64, 64], [2, 3, 4]] {
                    for &(use_ht, loc) in &[(true, false), (true, true), (false, false), (false, true)] {
                        let params =
                            Params { k, levels, m, t, loc, use_ht, shapes: shapes.clone(), ..Params::default() };
                        if let Ok(g) = params.geometry() {
                            if g.window > W::MAX_BASES
                                || (W::BITS == 128 && g.window <= 32 && shapes.is_empty() && k != 32)
                            {
                                continue;
                            }
                        } else {
                            continue;
                        }
                        let (total, pos) = check_index::<W>(&seqs, &params, &queries);
                        assert!(pos > 0 && pos < total, "degenerate test {params:?}: {pos}/{total}");
                        // the core map (default) against short lists, where most
                        // cores go to the tables, and against no core map
                        if use_ht && loc && !shapes.is_empty() {
                            for core_limit in [2, 0] {
                                let p = Params { core_limit, ..params.clone() };
                                assert_eq!(check_index::<W>(&seqs, &p, &queries), (total, pos), "{p:?}");
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn plain_u64() {
    grid::<u64>(&[(15, [7, 9, 11]), (31, [12, 15, 18]), (32, [16, 20, 31]), (9, [3, 4, 5])], &[vec![]], 1);
}

#[test]
fn plain_u128() {
    grid::<u128>(&[(33, [12, 15, 18]), (47, [15, 20, 25]), (63, [20, 25, 31]), (32, [16, 20, 31])], &[vec![]], 2);
}

#[test]
fn shapes_u64() {
    let sets = vec![
        vec![0b1011101101],                          // palindrome, K=3.. (short)
        vec![0x5FFF_FFFD],                           // benchmark palindrome, L=31
        vec![0b11110111011111],                      // non-palindromic
        vec![0b1101111011, 0b110111111, 0b11111101], // three mixed shapes, different runs
        vec![0b111111111111],                        // contiguous shape
        vec![0b11110111101111],                      // palindrome with tied runs (15855): symmetric, off-centre
        vec![0b111111, 0b1111111101],                // run longer than the kernel
        vec![0b1110110111, 0b1110110111],            // the same shape twice
    ];
    grid::<u64>(&[(0, [3, 4, 5])], &sets, 3);
}

#[test]
fn shapes_u128() {
    let sets = vec![
        vec![0x7FFF_FFF9],                                         // benchmark shape: L=34
        vec![(1u64 << 40) | 0x7FFF_FFFF],                          // long span, weight 32
        vec![0b1011_1111_1111_1111_1111_1111_1111_1111_1101_0111], // non-palindromic long
        vec![0x5FFF_FFFD, 0x7FFF_FFFB],
    ];
    grid::<u128>(&[(0, [7, 9, 11])], &sets, 4);
}

/// The k-mer/shape threshold `-t`: exactly the occurrences of k-mers (shape
/// values) found fewer than `t` times in the text, on both strands, are
/// located, on whichever level they are stored.
#[test]
fn threshold_filters_by_frequency() {
    let seqs = make_text(9);
    let queries = make_queries(&seqs, 10);
    let shape_sets: Vec<Vec<u64>> = vec![
        vec![],                                   // contiguous (odd k)
        vec![0b1011101101],                       // palindromic with tied runs
        vec![0b1101011111011],                    // non-palindromic
        vec![0b1101111011, 0b1011110111, 0b1111], // three shapes with the same run
    ];
    let mut dropped_somewhere = false;
    for shapes in &shape_sets {
        for levels in 1..=3 {
            for &t in &[[64u16, 64, 64], [2, 3, 4]] {
                for &use_ht in &[true, false] {
                    for threshold in [2u16, 3, 6, 40] {
                        let base = Params {
                            k: 15,
                            levels,
                            m: [3, 5, 7],
                            t,
                            loc: true,
                            use_ht,
                            shapes: shapes.clone(),
                            ..Params::default()
                        };
                        // shapes of this test have short kernels
                        let base = if shapes.is_empty() {
                            Params { m: [7, 9, 11], ..base }
                        } else {
                            Params { m: [3, 3, 3], ..base }
                        };
                        let all = check_index::<u64>(&seqs, &base, &queries);
                        let filtered = check_index::<u64>(&seqs, &Params { threshold, ..base.clone() }, &queries);
                        if use_ht && !shapes.is_empty() {
                            for core_limit in [2, 0] {
                                let p = Params { threshold, core_limit, ..base.clone() };
                                assert_eq!(check_index::<u64>(&seqs, &p, &queries), filtered, "{p:?}");
                            }
                        }
                        assert_eq!(all.0, filtered.0);
                        assert!(filtered.1 <= all.1);
                        dropped_somewhere |= filtered.1 < all.1;
                        assert!(filtered.1 > 0, "threshold {threshold} dropped everything: {base:?}");
                    }
                }
            }
        }
    }
    assert!(dropped_somewhere);

    // requirements of the threshold
    let p = Params { k: 15, levels: 1, m: [7, 9, 11], threshold: 3, ..Params::default() };
    assert!(p.geometry().is_err(), "needs locate");
    let p = Params { loc: true, m: [8, 9, 11], ..p };
    assert!(p.geometry().is_err(), "needs odd minimiser lengths");
    let p = Params { m: [3, 3, 3], shapes: vec![0b111111, 0b1111111101], ..p };
    assert!(p.geometry().is_err(), "needs runs equal to the kernel");
}

/// `--first`: a query stops at its first positive window.
/// `--no-last-level`: locate reports exactly the k-mers outside the last level.
#[test]
fn first_hit_and_no_last_level() {
    let seqs = make_text(5);
    let queries = make_queries(&seqs, 6);
    let params = Params { k: 15, levels: 2, m: [7, 9, 11], t: [2, 3, 4], loc: true, ..Params::default() };
    let full = RsHash::<u64>::build(Text::from_sequences(&seqs), &params).unwrap();
    let bare = RsHash::<u64>::build(Text::from_sequences(&seqs), &Params { store_last_level: false, ..params.clone() })
        .unwrap();
    assert!(full.stats().last_level_kmers > 0 && full.last_level().iter().any(|t| !t.is_empty()));
    assert!(bare.last_level().iter().all(|t| t.is_empty()));
    let (mut all, mut first) = (full.streaming_lookup(), full.streaming_lookup());
    first.first_hit = true;
    let mut lost = 0;
    for q in &queries {
        // first hit: 1 iff the query has a positive window, and the scan stops there
        let mut flags = Vec::new();
        let n = all.query_with(q, |i, f| flags.push((i, f)));
        let mut seen = Vec::new();
        let n1 = first.query_with(q, |i, f| seen.push((i, f)));
        assert_eq!(n1, (n > 0) as u64);
        match flags.iter().position(|x| x.1) {
            Some(p) => assert_eq!(seen, flags[..=p]),
            None => assert_eq!(seen, flags),
        }
        // without the last level: a window is found iff it has a hit outside the last level
        let mut hits_full = Vec::new();
        full.streaming_locate().query(q, |i, h| hits_full.push((i, h.to_vec())));
        let mut hits_bare = Vec::new();
        bare.streaming_locate().query(q, |i, h| hits_bare.push((i, h.to_vec())));
        assert_eq!(hits_full.len(), hits_bare.len());
        for (a, b) in hits_full.iter().zip(&hits_bare) {
            // all occurrences of a k-mer are on one level
            assert!(b.1.is_empty() || a == b, "partial window without the last level");
            lost += (b.1.is_empty() && !a.1.is_empty()) as u64;
        }
        // lookup still finds a dropped k-mer when it extends a neighbouring
        // hit in the text (as upstream: the index is not exact)
        let found = bare.streaming_lookup().query(q);
        assert!(found >= hits_bare.iter().filter(|x| !x.1.is_empty()).count() as u64 && found <= n);
    }
    assert!(lost > 0, "the last level held no queried k-mer");
}

/// Larger text (multi-block rank/select, wide offsets) with default-like
/// parameters, plus planted repeats.
#[test]
fn larger_text() {
    let mut rng = Rng(77);
    let mut seqs: Vec<Vec<u8>> = (0..40)
        .map(|_| {
            let n = 1000 + rng.below(20000) as usize;
            random_seq(&mut rng, n)
        })
        .collect();
    let rep = random_seq(&mut rng, 300);
    for s in seqs.iter_mut().take(20) {
        let at = rng.below((s.len() - 300) as u64) as usize;
        s[at..at + 300].copy_from_slice(&rep);
    }
    let mut queries: Vec<Vec<u8>> = Vec::new();
    for s in seqs.iter().take(10) {
        let a = rng.below((s.len() - 500) as u64) as usize;
        let mut q = s[a..a + 500].to_vec();
        q[250] = b'A';
        queries.push(q.clone());
        queries.push(rc_seq(&q));
    }
    queries.push(rep.clone());
    for _ in 0..10 {
        queries.push(random_seq(&mut rng, 300));
    }
    for (params, _) in [
        (Params { k: 31, levels: 2, m: [16, 19, 23], t: [8, 16, 64], ..Params::default() }, 0),
        (Params { k: 31, levels: 3, m: [13, 15, 17], t: [4, 4, 8], loc: true, ..Params::default() }, 0),
        (
            Params {
                k: 0,
                levels: 2,
                m: [16, 19, 23],
                t: [8, 16, 64],
                loc: true,
                use_ht: false,
                shapes: vec![0x5FFF_FFFD, 0x1FFF_FFFF],
                ..Params::default()
            },
            0,
        ),
    ] {
        let (total, pos) = check_index::<u64>(&seqs, &params, &queries);
        assert!(pos > 0 && pos < total);
    }
    let params = Params { k: 45, levels: 2, m: [19, 23, 23], t: [8, 16, 64], loc: true, ..Params::default() };
    check_index::<u128>(&seqs, &params, &queries);
}
