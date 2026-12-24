//! Shape locate over a unitig index, projected to reference coordinates, must
//! equal locate over an index of the references themselves whenever every
//! shape spans at most `k` bases (the order of the graph the unitigs tile the
//! references with).

use rshash::text::Text;
use rshash::unitig::{RefOcc, Tile, UnitigLocate, VecTiling};
use rshash::{Params, RsHash};
use std::collections::{BTreeSet, HashMap, HashSet};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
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

fn canon(s: &[u8]) -> Vec<u8> {
    let r = rc_seq(s);
    if r.as_slice() < s { r } else { s.to_vec() }
}

/// References that share sequence in both orientations, so that unitigs occur
/// several times and on both strands.
fn make_refs(seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let genome = random_seq(&mut rng, 3000);
    let mut refs = vec![genome.clone()];
    // a variant: point mutations and an insertion
    let mut v = genome.clone();
    for _ in 0..12 {
        let i = rng.below(v.len() as u64) as usize;
        v[i] = b"ACGT"[rng.below(4) as usize];
    }
    let ins = random_seq(&mut rng, 150);
    v.splice(1400..1400, ins);
    refs.push(v);
    // the reverse complement of a part of the genome, between random flanks
    let mut r = random_seq(&mut rng, 200);
    r.extend(rc_seq(&genome[500..1700]));
    r.extend(random_seq(&mut rng, 200));
    refs.push(r);
    // a tandem repeat with rare mutations (frequent minimisers, last level)
    let motif = random_seq(&mut rng, 37);
    let mut t: Vec<u8> = motif.iter().cycle().take(37 * 25).copied().collect();
    for _ in 0..6 {
        let i = rng.below(t.len() as u64) as usize;
        t[i] = b"ACGT"[rng.below(4) as usize];
    }
    refs.push(t);
    // a reference shorter than k contributes no unitig
    refs.push(b"ACGTACGT".to_vec());
    refs
}

/// Tile the references with the unitigs of their (node-centric) compacted de
/// Bruijn graph of order `k`: every reference is cut between two consecutive
/// k-mers unless they are each other's only neighbour on that side. Returns
/// the distinct unitigs (in canonical orientation) and where they occur.
///
/// The test does not depend on these being exactly the unitigs: any cut
/// points give pieces that overlap by `k - 1` bases and contain every k-mer.
fn unitigs(refs: &[Vec<u8>], k: usize) -> (Vec<Vec<u8>>, VecTiling) {
    let mut kmers: HashSet<Vec<u8>> = HashSet::new();
    for r in refs {
        for w in r.windows(k) {
            kmers.insert(canon(w));
        }
    }
    let has = |s: &[u8]| kmers.contains(&canon(s));
    // number of k-mers of the graph following / preceding an oriented k-mer
    let out_degree = |x: &[u8]| b"ACGT".iter().filter(|&&c| has(&[&x[1..], &[c]].concat())).count();
    let in_degree = |x: &[u8]| b"ACGT".iter().filter(|&&c| has(&[&[c], &x[..k - 1]].concat())).count();
    let mut ids: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    let mut occ: Vec<(usize, Tile)> = Vec::new();
    for (ref_id, r) in refs.iter().enumerate() {
        if r.len() < k {
            continue;
        }
        let last = r.len() - k;
        let mut start = 0usize;
        for i in 0..=last {
            let cut = i == last || out_degree(&r[i..i + k]) != 1 || in_degree(&r[i + 1..i + 1 + k]) != 1;
            if cut {
                let piece = &r[start..i + k];
                let c = canon(piece);
                let forward = c.as_slice() == piece;
                let id = *ids.entry(c.clone()).or_insert_with(|| {
                    seqs.push(c);
                    seqs.len() - 1
                });
                occ.push((id, Tile { ref_id: ref_id as u32, pos: start as u64, forward }));
                start = i + 1;
            }
        }
    }
    let n = seqs.len();
    (seqs, VecTiling::new(n, occ))
}

fn make_queries(refs: &[Vec<u8>], seed: u64) -> Vec<Vec<u8>> {
    let mut rng = Rng(seed);
    let mut qs = Vec::new();
    for r in refs {
        if r.len() < 120 {
            qs.push(r.clone());
            continue;
        }
        for _ in 0..6 {
            let a = rng.below((r.len() - 120) as u64) as usize;
            let mut q = r[a..a + 120].to_vec();
            qs.push(q.clone());
            qs.push(rc_seq(&q));
            for _ in 0..3 {
                let i = rng.below(q.len() as u64) as usize;
                q[i] = b"ACGT"[rng.below(4) as usize];
            }
            qs.push(q.clone());
            qs.push(rc_seq(&q));
        }
        // whole references: every unitig junction is crossed
        qs.push(r.clone());
    }
    for _ in 0..3 {
        qs.push(random_seq(&mut rng, 150));
    }
    // shorter than any window
    qs.push(b"ACGTAC".to_vec());
    qs
}

/// Locate over the reference index, as reference occurrences.
fn reference_occurrences(idx: &RsHash<u64>, q: &[u8]) -> BTreeSet<RefOcc> {
    reference_occurrences_up_to(idx, q, u64::MAX).0
}

/// Those of the windows with at most `max` of them, and the number of other
/// windows (filtered here, not by the engine).
fn reference_occurrences_up_to(idx: &RsHash<u64>, q: &[u8], max: u64) -> (BTreeSet<RefOcc>, u64) {
    let mut out = BTreeSet::new();
    let mut skipped = 0;
    let mut eng = idx.streaming_locate();
    eng.query(q, |kernel_pos, hits| {
        if hits.iter().map(|h| h.shapes.count_ones() as u64).sum::<u64>() > max {
            skipped += 1;
            return;
        }
        for hit in hits {
            idx.occurrences(kernel_pos, hit, |o| {
                let (ref_id, start, _) = idx.text().locate(o.pos);
                out.insert(RefOcc {
                    ref_id: ref_id as u32,
                    forward: o.forward,
                    pos: o.pos - start,
                    query_pos: o.query_pos,
                    shape: o.shape,
                });
            });
        }
    });
    (out, skipped)
}

/// Returns (reference occurrences, occurrences found through unitigs, number
/// of tiles, largest number of tiles of one unitig).
fn run(k: usize, params: &Params, seed: u64) -> (usize, usize, usize, usize) {
    let refs = make_refs(seed);
    let (useqs, tiling) = unitigs(&refs, k);
    // the tiling spells the references
    for (u, s) in useqs.iter().enumerate() {
        use rshash::unitig::Tiling;
        tiling.tiles(u, &mut |t| {
            let r = &refs[t.ref_id as usize][t.pos as usize..t.pos as usize + s.len()];
            assert_eq!(r, if t.forward { s.clone() } else { rc_seq(s) }.as_slice());
        });
    }
    let ref_idx = RsHash::<u64>::build(Text::from_sequences(&refs), params).unwrap();
    let uni_idx = RsHash::<u64>::build(Text::from_sequences(&useqs), params).unwrap();
    let ref_lens: Vec<u64> = refs.iter().map(|r| r.len() as u64).collect();
    let mut eng = UnitigLocate::new(&uni_idx, &tiling, &ref_lens, k);
    // shift closure must report the same occurrences as searching every window
    let unique = uni_idx.unique_windows(2);
    let mut shift = UnitigLocate::new(&uni_idx, &tiling, &ref_lens, k);
    shift.set_unique(Some(rshash::unitig::Unique::Bits(&unique)));
    let runs = unique.runs();
    let mut sparse = UnitigLocate::new(&uni_idx, &tiling, &ref_lens, k);
    sparse.set_unique(Some(rshash::unitig::Unique::Runs(&runs)));
    // 64-bit positions, as for references of 4 billion bases and more
    let mut eng_wide = UnitigLocate::new_wide(&uni_idx, &tiling, &ref_lens, k);
    let mut out2 = Vec::new();
    let (mut expected, mut got_total) = (0usize, 0usize);
    let mut out = Vec::new();
    for q in make_queries(&refs, seed + 1) {
        let expect = reference_occurrences(&ref_idx, &q);
        out.clear();
        let windows = eng.query(&q, &mut out);
        assert_eq!(eng.count(&q), (windows, out.len() as u64), "count differs from the occurrences reported");
        let table = rshash::SequenceTable::of_lengths(&ref_lens);
        let sum = out.iter().fold(0u64, |s, o| {
            s.wrapping_add(rshash::location::location_hash(o.ref_id as u64, o.pos, o.forward))
        });
        for e in [&mut eng, &mut eng_wide] {
            let mut sink = rshash::LocationSink::<true>::new(&table);
            e.locate(&q, &mut sink);
            assert_eq!((sink.positions, sink.checksum), (out.len() as u64, sum), "locations differ from the occurrences reported");
        }
        out2.clear();
        assert_eq!(eng_wide.query(&q, &mut out2), windows, "64-bit positions: windows");
        assert_eq!(eng_wide.count(&q), (windows, out.len() as u64), "64-bit positions: count");
        let (mut a, mut b) = (out.clone(), out2.clone());
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b, "64-bit positions differ");
        out2.clear();
        assert_eq!(shift.query(&q, &mut out2), windows, "shift closure: windows");
        assert_eq!(shift.count(&q), (windows, out.len() as u64), "shift closure: count");
        assert_eq!(sparse.count(&q), (windows, out.len() as u64), "shift closure with runs: count");
        let (mut a, mut b) = (out.clone(), out2.clone());
        a.sort_unstable();
        b.sort_unstable();
        assert_eq!(a, b, "shift closure differs {params:?} k={k} query {:?}", String::from_utf8_lossy(&q));
        let got: BTreeSet<RefOcc> = out.iter().copied().collect();
        assert_eq!(got.len(), out.len(), "duplicate occurrences");
        // through unitigs nothing false is ever reported ...
        assert!(got.is_subset(&expect), "false occurrence {params:?} k={k}: {:?}", got.difference(&expect).next());
        expected += expect.len();
        got_total += got.len();
        // ... and nothing is missed if all shapes span at most k bases
        let max_span = (0..params.shapes.len().max(1) as u32).map(|i| uni_idx.shape_span(i)).max().unwrap();
        if max_span as usize <= k {
            assert_eq!(got, expect, "{params:?} k={k} query {:?}", String::from_utf8_lossy(&q));
            // A limit on the occurrences of a window. With a run longer than
            // the kernel, the two strands of a span belong to different
            // windows, and a unitig may be stored on either strand: windows
            // then have other occurrences than on the references, so only
            // the engines are compared.
            let same_windows = params.shapes.iter().all(|&s| {
                let run = (0..64).scan(0, |n, i| { *n = if s >> i & 1 == 1 { *n + 1 } else { 0 }; Some(*n) }).max();
                run == Some(uni_idx.kernel())
            });
            for max in [0, 1, 2, 5, 30] {
                let mut want = same_windows.then(|| reference_occurrences_up_to(&ref_idx, &q, max));
                for e in [&mut eng, &mut shift, &mut sparse, &mut eng_wide] {
                    let before = e.skipped();
                    e.set_max_hits(Some(max));
                    out2.clear();
                    assert_eq!(e.query(&q, &mut out2), windows, "limit {max}: windows");
                    e.set_max_hits(None);
                    let got: BTreeSet<RefOcc> = out2.iter().copied().collect();
                    assert_eq!(out2.len(), got.len());
                    assert!(got.is_subset(&expect) && (max > 0 || got.is_empty()));
                    let (occ, skipped) = want.get_or_insert((got.clone(), e.skipped() - before));
                    assert_eq!(e.skipped() - before, *skipped, "limit {max}: skipped");
                    assert!(got == *occ, "limit {max}: occurrences");
                }
            }
        }
    }
    let mut per_unitig = vec![0usize; useqs.len()];
    {
        use rshash::unitig::Tiling;
        for (u, n) in per_unitig.iter_mut().enumerate() {
            tiling.tiles(u, &mut |_| *n += 1);
        }
    }
    (expected, got_total, tiling.num_tiles(), per_unitig.into_iter().max().unwrap_or(0))
}

fn shape_sets() -> Vec<Vec<u64>> {
    vec![
        vec![],                                                                   // contiguous k-mers
        vec![0b1_1011_1111_1111_1011],                                            // symmetric, span 17
        vec![0b110_1011_1111_1111_1101],                                          // non-palindromic, span 19
        vec![0b1_1011_1111_1111_1011, 0b11_0111_1111_1110_1101, 0b111_1111_1111], // mixed spans and runs
        vec![0b1111_1111_1101, 0b1011_1111_1111_1111],                            // run longer than the kernel
    ]
}

#[test]
fn projection_is_exact_for_shapes_within_k() {
    let k = 21;
    // contiguous k-mers of the graph's own order take the lookup route
    for (shapes, pk) in shape_sets().into_iter().map(|s| (s, 19)).chain([(vec![], 21)]) {
        for &(levels, t) in &[(1u32, [64u16, 64, 64]), (2, [2, 3, 4])] {
            for &use_ht in &[true, false] {
                let params = Params {
                    k: pk,
                    levels,
                    m: [7, 9, 11],
                    t,
                    loc: true,
                    use_ht,
                    shapes: shapes.clone(),
                    ..Params::default()
                };
                let (expected, got, tiles, max_tiles) = run(k, &params, 11);
                assert_eq!(expected, got);
                assert!(expected > 1000, "degenerate test: {expected} occurrences");
                // the graph is not trivial: unitigs are shared between references
                assert!(tiles > 20 && max_tiles >= 2, "degenerate tiling: {tiles} tiles, max {max_tiles}");
            }
        }
    }
}

/// Shapes wider than `k`: still nothing false, but occurrences crossing a
/// unitig junction are missed. This pins down the documented limitation.
#[test]
fn wider_shapes_miss_junction_crossing_occurrences() {
    let params = Params {
        levels: 1,
        m: [7, 9, 11],
        loc: true,
        shapes: vec![0b1_1011_1111_1111_1011, 0b1101_1111_1111_1111_1111_1011],
        ..Params::default()
    };
    let (expected, got, _, _) = run(15, &params, 11);
    assert!(got > 0 && got < expected, "expected some but not all occurrences: {got} of {expected}");
}

/// Shift closure against searching every window on a text of near-repeats,
/// where most windows collide with others in some shape and reads leave a
/// match and come back to it. Shapes whose longest run is longer than the
/// kernel span different bases of a window on the two strands, so a shifted
/// match on one strand does not fix the keys of the other strand.
#[test]
fn shift_closure_equals_search_on_repeats() {
    let mut sets = shape_sets();
    sets.push(vec![0b101_0101_1111_1111_0101_0101, 0b110_0110_1111_1111_0110_0011, 0b100_1101_1111_1111_1101_1001]);
    for seed in 0..4u64 {
        let mut rng = Rng(100 + seed);
        let unit = random_seq(&mut rng, 70);
        let mut seqs = Vec::new();
        for _ in 0..6 {
            let mut s = Vec::new();
            for _ in 0..12 {
                let mut u = unit.clone();
                for _ in 0..3 {
                    let i = rng.below(u.len() as u64) as usize;
                    u[i] = b"ACGT"[rng.below(4) as usize];
                }
                s.extend(if rng.below(4) == 0 { rc_seq(&u) } else { u });
            }
            seqs.push(s);
        }
        let mut queries = Vec::new();
        for s in &seqs {
            for _ in 0..8 {
                let a = rng.below((s.len() - 150) as u64) as usize;
                let mut q = s[a..a + 150].to_vec();
                for _ in 0..4 {
                    let i = rng.below(q.len() as u64) as usize;
                    q[i] = b"ACGT"[rng.below(4) as usize];
                }
                queries.push(rc_seq(&q));
                queries.push(q);
            }
        }
        for shapes in &sets {
            let params =
                Params { k: 19, levels: 2, m: [5, 7, 9], loc: true, shapes: shapes.clone(), ..Params::default() };
            let mut idx = RsHash::<u64>::build(Text::from_sequences(&seqs), &params).unwrap();
            let unique = idx.unique_windows(2);
            // stored with the index: read back the same, and an index
            // without them is still written as before
            {
                let bytes = |i: &RsHash<u64>| {
                    let mut b = Vec::new();
                    i.write(&mut b).unwrap();
                    b
                };
                let plain = bytes(&idx);
                assert!(RsHash::<u64>::read(&mut &plain[..]).unwrap().unique_runs().is_none());
                idx.store_unique_runs(2);
                let with = bytes(&idx);
                assert_eq!(plain[12..], with[12..plain.len()], "only the version differs");
                assert!(RsHash::<u64>::read(&mut &with[..with.len() - 1]).is_err(), "truncated");
                idx = RsHash::<u64>::read(&mut &with[..]).unwrap();
                assert!(bytes(&idx) == with, "re-serialisation differs");
            }
            // the runs say "unique" exactly where both strand bits are set
            let runs = idx.unique_runs().unwrap().clone();
            {
                use rshash::Uniqueness;
                for pos in 0..idx.text().end() + 3 {
                    let (lo, hi, u) = runs.run(true, pos);
                    assert!(lo <= pos && pos < hi);
                    let both = pos < idx.text().end() && unique.get(true, pos) && unique.get(false, pos);
                    assert_eq!(u, both, "position {pos}");
                }
            }
            let mut sparse = idx.streaming_locate();
            // the minimiser lookahead of large indexes changes nothing
            sparse.force_lookahead();
            let (mut search, mut shift) = (idx.streaming_locate(), idx.streaming_locate());
            let mut skipped_total = 0;
            for q in &queries {
                let collect = |h: &[rshash::Hit]| {
                    let mut h = h.to_vec();
                    h.sort_by_key(|x| (x.pos, x.forward));
                    h
                };
                let (mut a, mut b) = (Vec::new(), Vec::new());
                let na = search.query(q, |i, h| a.push((i, collect(h))));
                let nb = shift.query_shift(q, &unique, |i, h| b.push((i, collect(h))));
                assert_eq!(na, nb);
                // handed out as they are read: the same shapes at the same
                // positions, each once, searched or shifted
                struct Each(Vec<(usize, u64, bool, u32)>);
                impl rshash::HitSink for Each {
                    fn run(&mut self, k: usize, shapes: u8, hits: impl Iterator<Item = (u64, bool)>) -> u64 {
                        let mut n = 0;
                        for (pos, fwd) in hits {
                            n += 1;
                            self.0.extend((0..8).filter(|s| shapes >> s & 1 == 1).map(|s| (k, pos, fwd, s)));
                        }
                        n
                    }
                }
                let mut all = Each(Vec::new());
                for (k, hits) in &a {
                    for h in hits {
                        rshash::HitSink::run(&mut all, *k, h.shapes, std::iter::once((h.pos, h.forward)));
                    }
                }
                all.0.sort_unstable();
                let (mut each, mut each_shift, mut n) = (Each(Vec::new()), Each(Vec::new()), rshash::CountSink::default());
                assert_eq!(search.locate(q, &mut each), na);
                assert_eq!(shift.locate_shift(q, &runs, &mut each_shift), na);
                assert_eq!(shift.locate_shift(q, &runs, &mut n), na);
                each.0.sort_unstable();
                each_shift.0.sort_unstable();
                assert!(each.0 == all.0 && each_shift.0 == all.0, "sink differs: shapes {shapes:?}");
                assert_eq!(n.positions, all.0.len() as u64);
                // a limit on the hits of a window: as if the windows with
                // more had none
                for max in [0u64, 1, 2, 5, 30] {
                    let many = |h: &Vec<rshash::Hit>| h.iter().map(|x| x.shapes.count_ones() as u64).sum::<u64>() > max;
                    let skipped = a.iter().filter(|x| many(&x.1)).count() as u64;
                    skipped_total += skipped;
                    let kept: Vec<_> =
                        a.iter().map(|x| (x.0, if many(&x.1) { Vec::new() } else { x.1.clone() })).collect();
                    let few: std::collections::HashSet<usize> = kept.iter().filter(|x| !x.1.is_empty()).map(|x| x.0).collect();
                    let expect: Vec<_> = all.0.iter().filter(|x| few.contains(&x.0)).copied().collect();
                    for (e, shifting) in [(&mut search, false), (&mut shift, true)] {
                        let before = e.skipped;
                        e.set_max_hits(Some(max));
                        let (mut slices, mut sink) = (Vec::new(), Each(Vec::new()));
                        if shifting {
                            assert_eq!(e.query_shift(q, &runs, |i, h| slices.push((i, collect(h)))), na);
                            assert_eq!(e.locate_shift(q, &runs, &mut sink), na);
                        } else {
                            assert_eq!(e.query(q, |i, h| slices.push((i, collect(h)))), na);
                            assert_eq!(e.locate(q, &mut sink), na);
                        }
                        e.set_max_hits(None);
                        assert_eq!(e.skipped - before, 2 * skipped, "limit {max}, shift {shifting}");
                        sink.0.sort_unstable();
                        assert!(slices == kept && sink.0 == expect, "limit {max}, shift {shifting}: hits differ");
                    }
                }
                let mut c = Vec::new();
                assert_eq!(sparse.query_shift(q, &runs, |i, h| c.push((i, collect(h)))), na);
                assert!(a == c, "shift closure with runs differs: shapes {shapes:?} query {}", String::from_utf8_lossy(q));
                assert!(a == b, "shift closure differs: shapes {shapes:?} query {}", String::from_utf8_lossy(q));
            }
            assert!(shift.shifted > 0, "no window was shifted");
            assert!(skipped_total > 0, "no window was skipped");
        }
    }
}
