# Deviations from the C++ implementation

The port follows the C++ RSHash on branch `multishapes` at `dadafb0`
("use bitvectors for the shapes of very frequent cores, vectorise the core lists (locate)", 2026-12-03).
It was first written against `b273cea`; the entries below say what changed upstream since then.

- **What stays the same:** everything that defines the data structure, and the meaning of a shape match.
- **What was fixed:** behaviour that is a bug, undefined, or unfinished upstream follows the *intended* semantics.
- **What is not ported yet:** listed under [Not yet ported](#not-yet-ported).

File and line references are to `rshash/source/` at `dadafb0`. Statements about upstream come from reading that code; the ones backed by a run say so.

## Kept identical

- **Alphabet and text layout.**
  - Alphabet is seqan3 `dna4`: A=0, C=1, G=2, T=3; complement is `^3`; non-ACGT input becomes A.
  - k-mer bit layout: the first base is in the lowest bits.
  - The text is a packed concatenation of sequences with a leading 32-base `T` padding word. Global position = 32 + offset.
- **Hashing.**
  - Minimiser hash `mixer_64`: `x * 0x517cc1b727220a95 ^ MurmurHash2_64(seed)`.
  - Per-level seeds are `1`, `0x296DBD3332568C64` and `0xE59A385F0376C9F6`. The magics were checked against the C++ build.
  - The canonical m-mer score is `min(h(fwd) & mask, h(rc) & mask)`. The score itself is the key stored in `R`.
- **Query-side minimiser** (`find_minimiser` / `update_minimiser`): leftmost/rightmost tie tracking, scan order, and rolling update are ported verbatim.
- **Level cascade.**
  - A k-mer belongs to the first level whose bucket for its minimiser was kept (≤ `t_l` occurrences). There is no fallback to deeper levels.
  - Deeper levels only see the maximal runs of k-mers whose minimisers were frequent.
  - `R` is Elias–Fano over universe `4^m`. `S` is a bitvector of bucket delimiters. Offsets are bit-packed global positions of the minimiser occurrences.
- **Candidate positions** (`check` / `check_minimiser_pos(2)`): left candidate forward and reverse-complement, the right candidate too when the minimum is tied, in the same order.
- **Streaming lookup** (Algorithm 1): extension in the text by one base, per-level rolling minimisers, caches for the current bucket and the last negative minimiser. Last-level hits do not seed extensions.
- **Shape geometry** (`shape64_create`, `align_shapes`).
  - Shapes are integer masks: bit *i* = base *i* of the window.
  - The kernel is the shortest of the shapes' longest runs of ones; ties go to the lowest-bit run. Minimisers are computed on the kernel.
  - The window has `L = K + 2·O` bases with `O = max_i (max(overlap_left_i, overlap_right_i) + run_i − K)`.
  - Each shape has a forward placement (the shape, `O − overlap_right` bases into the window) and a reverse placement (the bit-reversed shape, `O − overlap_left` bases in).
- **Shape matching.** A query window `W` matches a text window `T` if, for some shape,
  - `T` and `W` agree on the forward placement's care positions, or
  - `T` and `rc(W)` agree on the reverse placement's care positions,

  and the placement's span lies in one sequence. The shape is thus applied in query direction and the text is double-stranded.
- **Query ends** (`ShapeBorders`): a query is scanned as if padded, and each window uses only the placements lying within the query. The number of query windows is the number of windows with at least one such placement (`query_windows`).
- **Last-level tables for shapes:** one table of canonical keys for a symmetric shape (palindromic, longest run equal to the kernel), otherwise a forward and a reverse table.
- **Locate positions** are kernel starts (C++ `window_pos + overlap`).
- **Command line.** Subcommands `build | lookup | locate | bench` with the same options and defaults; `--shape` is accepted as well as `--shapes`. `--ht` is inverted as in C++: it selects Elias–Fano for the last level. The report labels are kept.

### Parity evidence

`parity/parity.sh` against the `dadafb0` build, E. coli, 100k reads, comparing per read the number of windows and of positive windows:

- contiguous k-mers, six configurations (1–3 levels, `--loc`): identical;
- a symmetric 35-base shape and a non-palindromic 36-base shape, each with 1 and 2 levels and with the Elias–Fano last level: identical;
- two and three shapes of different spans and runs (partial placements at the query ends): identical;
- a symmetric shape with tied runs (15855), with parameters under which no hit is extended: identical.

The number of extensions is identical in every one of these runs as well.

`parity/parity_modes.sh` compares the totals the two binaries report in the other modes (19 configurations): `locate` with and without `-t` (k-mers, one and two shapes, both last-level variants), `lookup --first`, and `--no-last-level` with lookup and locate. The number of windows, of positive windows, and of positions (locate) or found queries (lookup) are identical in all of them.

Every count also equals the brute-force oracle (`rshash-tools hashtable --aligned`).
Shapes whose window has at most 32 bases differ where upstream extends hits; see D14.

## Fixed upstream since `b273cea`

These entries of the earlier list no longer apply:

- **D3** (point lookup used `m1` at every level): fixed, `lookup.cpp:395`.
- **D4** (point lookup ignored sequence boundaries and all shapes but the first): fixed, `lookup.cpp:364-365`.
- **D5** (Elias–Fano last level missed every k-mer): fixed; structures are built per placement.
- **D8** (last-level keys disagreed with levels 1–3 on strands): fixed by the reverse placements above. The port previously applied the shape in *text* direction; it now follows upstream.
- **D9** (window overlap too small for runs longer than the kernel): fixed; the port uses the same formula.

## Deviations

### D1 — Build-time minimiser occurrences (`xor_minimiser_and_positions`)

Upstream fixed the stale value of tied minima (`minimiser_views.hpp:397`) and now sorts and deduplicates the positions of a bucket (`build.cpp:67-89`). Still open upstream: a range shorter than the window emits one bogus `{0, 0}` item (`minimiser_views.hpp:274-287`).

The port emits every m-mer occurrence that is a (possibly tied) minimum of at least one k-mer, exactly once, with its true value (`minimizer::min_occurrences`). Short ranges emit nothing. Buckets are sorted by (minimiser, position).

The super-k-mer view is replaced by a sliding-window minimum (`minimizer::window_minimizers`) with the same minimiser values.

Answers and extension counts are identical (see the parity evidence).

### D2 — Threshold widths

`--t1/--t2/--t3` are parsed as `uint16_t` (`main.cpp:34`), but the `RSHash` constructors take `uint8_t` (`rshash.hpp:271,287`). `--t1 256` silently becomes 0. The port keeps them `u16`.

### D6 — Locate returns positions

Upstream locate now covers the last level, but still returns no positions: every `positions.push_back` is a comment and the value goes to `do_not_optimize` (`locate.cpp:108,123,134,348`, `core_map.hpp:199,210`). Only the counts are real.

The port returns `Hit { pos, forward, shapes }` per query window:

- `pos`: text position of the kernel start;
- `forward`: the window matched the query or its reverse complement;
- `shapes`: bit mask of the shapes matching there in that orientation.

Hits are deduplicated per window. `num_positions` counts one position per set bit, which is what upstream counts.
`rshash locate --output` writes `(query, kernel position in the query, sequence id, kernel offset, strand, shapes)`.

### D7 — Last-level positions

Upstream stores last-level positions in 32 bits (`KeyValue.value`, `flat_map.hpp:18`). The port stores them with `bit_width(text length)` bits.

Upstream keys a last-level entry by the start of the shape's own span and scans the last-level fragments extended by `O`. That also stores windows whose kernel is not on the last level. Such entries can never be found, because a key contains its kernel and a query only reaches the last level with a last-level kernel.
The port stores, for every last-level kernel, the keys of the placements whose span lies in the kernel's sequence, with the kernel start as position. Answers are the same; the tables are smaller.

### D10 — Robustness

Still open upstream:

- **Empty level.** `filter_freq_minimizers` reads `minimizers[0]` of an empty vector (`build.cpp:68,80,98`). With the old build, E. coli with `-k 31 --level 2` segfaulted; not re-run on `dadafb0`.
- **Short sequences.** `record.size() - k + 1` underflows in `mark_sequences` (`build.cpp:16`).
- **Uninitialised state.** `cur_freq, freq` in `get_frequent_skmers` (`build.cpp:260`); the fields of the plain-mode sentinel `Shape64` (`shape.hpp:322-331`); the member `overlap`, which is serialised but never set (`io.cpp:145`).
- **`bench` negatives.** `rand_kmers` computes `compute_mask(2*(k - 32))`, which underflows for k < 32 (`main.cpp:7`).

The port handles empty levels, skips short sequences, supports empty ones, represents plain mode as "no shapes", and reports actual sizes in `print_info`.

### D11 — Generalisations

- **Windows:** up to 63 bases for contiguous k-mers and for shapes (upstream: k ≤ 32 without shapes, windows ≤ 64 with shapes). Shape weight ≤ 32 and m ≤ 31 as upstream.
- **Even k:** allowed. Upstream now requires odd k without shapes, so that no k-mer is its own reverse complement (`main.cpp:80`). The port reports such a k-mer on both strands at its position.
- **Shapes:** up to 8 (upstream: 4, `rshash.hpp:304`). The order given is kept; upstream sorts symmetric shapes first.
- **Shape syntax:** u64 values in decimal, `0x…` or `0b…`, repeated or comma-separated.

### D12 — Index file format

Own little-endian format: magic `RSHASH01`, version 3 (earlier files are rejected; version 3 adds a strand bit to the last-level positions of contiguous k-mers, so that locate does not read the text for them), parameters, then every component. Hash-table keys are written sorted, so files are deterministic. Select and hash structures are rebuilt on load. C++ cereal files cannot be read.

### D13 — Implementation substitutions (no semantic effect)

| C++ | Port |
|---|---|
| sux `EliasFano` fork | `ef::EliasFano`: same `l = floor(log2(u/n))` layout, `contains → rank`, `select`, `select(r, &next)`, predecessor |
| sux `SimpleSelect`/`SimpleSelectZeroHalf`, sdsl `bit_vector` | `bits::RankSelect`: rank9-style directory plus a sux-style select inventory |
| pthash `compact_vector` | `bits::CompactVec` |
| gtl `flat_hash_set`/`FlatMap` | std hash set/map with a murmur3-`fmix64` hasher behind a one-hash bit filter; locate buckets as bitvector plus packed positions |
| unmatchable query words for inactive placements (`disable_placements`) | a bit mask of active placements checked before comparing |
| locate reads sequence bounds for every occurrence of a bucket (`fill_buffer2`) | bounds are checked only for windows that match |
| a canonical last-level table gives positions without their strand (upstream reports none) | each position of a canonical table with locate carries four flag bits that tell the strand of a match (`CANON_FWD` in `index.rs`) |
| every kernel without a kept minimiser probes the last-level tables | a set of the deepest level's minimisers of the last-level kernels is checked first (`last_minimizers`); kernels absent from the text skip the tables |
| seqan3 `sequence_file_input` | needletail (FASTA/FASTQ, gz/bz2/xz/zstd) |
| kxsort | `sort_unstable` on 12-byte or 16-byte (minimiser, position) pairs |
| cereal | own serialisation (D12) |

Further differences without effect on answers:

- The streaming engines keep their caches across query records.
- `rshash lookup` and `locate` load the index before the queries.
- `no distinct minimiser{i}` prints the number of occurrences; C++ prints `s.size()`, which is one more.

### D15 — `-t` with runs longer than the kernel

The k-mer/shape threshold `-t` is ported as upstream defines it: minimisers with ≥ t occurrences are passed on to the next level, the values reaching the last level are counted on both strands and dropped at ≥ t, and the index is locate-only. A shape occurrence is located exactly if its value occurs fewer than t times in the text.

The port additionally requires every shape's longest run to be the kernel. With a longer run, the forward occurrences of a value are grouped under the first `K` bases of the run and the reverse ones under the last `K`. Those are different kernels, possibly on different levels, so neither the minimiser bound of levels 1–3 nor the last-level count covers all occurrences of the value. Upstream accepts such shapes and counts whatever windows the scanned fragments contain (`for_each_shape_window`, `build.cpp:319-344`); the result is not a function of the value's frequency.

Without shapes the port counts a k-mer equal to its reverse complement once per position (upstream excludes this case by requiring odd k).

### D14 — Hit extension with windows of at most 32 bases (upstream bug)

The shape constructor sets `windowshift(2 * (shapes.length-33))` (`rshash.hpp:296`), which wraps for windows shorter than 33 bases. `extend_in_text` then places the new base outside the window word.

Evidence from `parity/parity.sh` (E. coli, 100k reads), where the port equals the brute-force oracle in every row:

| shape | window | C++ extensions | C++ positive | oracle and port | reads differing |
|---|---:|---:|---:|---:|---:|
| `0x5FFFFFFD` | 31 | 4,215,180 | 7,022,539 | 7,013,210 | 8,049 |
| `268435445` | 32 | 6,483,896 | 7,426,128 | 7,423,306 | 2,119 |
| `15855` | 24 | 0 | 11,248,987 | 11,248,987 | 0 |
| symmetric, 35 bases | 35 | 6,242,230 | 6,627,124 | 6,627,124 | 0 |

C++ reports more positive windows than exist exactly in the configurations that both have a short window and extend hits. The forward branch of `extend_in_text` (`lookup.cpp:452-453`) writes the next text base to the high word, while a window of at most 32 bases lies in the low word: the last base of the extended text window is read as `A`. A query that continues with `A` where the text does not is accepted (false positive), and a text that continues with `C`, `G` or `T` is not extended (the window is searched instead, which is correct but slower).

A minimal reproducer is a 400-base text, shape `1610612733` and two 32-base queries, one copied from the text and one with its last base changed to `A`: upstream reports the changed one as found. The fix is to write the base to the low word, at `2 * (window_size - 1)`, for windows of at most 32 bases. With it, upstream matches the oracle and the port in both rows above, in hits and in extension counts (run `parity/parity.sh` with `CPP_BUILD` pointing at the patched build; `parity/cpp/CMakeLists.txt` takes the patched sources through `RSHASH_SOURCE_DIR`).

## Not yet ported

- **Parallel last-level build** (`--threads`).

## Additions

- **Core map details** (`rshash::core_map`, `--core-limit`): ported as upstream's (`core_map.hpp`), with these differences. Each entry carries one more bit, saying whether it is stored reverse-complemented, because the port reports the strand of every hit and upstream only counts. The tables of the cores without a list are the port's Elias–Fano tables instead of `BitvectorMap`. The build scans the last level twice instead of keeping per-shape entry lists. The 8-at-a-time list scan needs AVX-512 (F, BW, DQ, VBMI) at compile time, as upstream; otherwise entries are compared one by one.

- **Unitig projection** (`rshash::unitig`): shape occurrences found in an index over unitigs are reported in reference coordinates through a table of unitig occurrences. Exact when every shape spans at most `k` bases of the graph; see the module documentation. A span lying in the bases two adjacent unitig occurrences share is reported through the leftmost one only, so nothing is reported twice and nothing is sorted. `UnitigLocate::count` computes the reference occurrences one by one without storing them (what upstream's locate measures on a reference text). Contiguous k-mers of the graph's order take the extending lookup (`KmerStream`) instead of locate. The occurrence list of a unitig is decoded once while consecutive hits stay in it.
- **Shift closure** (`RsHash::unique_windows`, `StreamingLocate::query_shift`; not in upstream): one bit per text position and strand says whether the window there is the only hit of any query matching it with all shapes. It is computed by locating the text and its reverse complement in the index itself. A query window is first compared with the previous match shifted by one base, on the care bases of every placement of both orientations (a shape whose longest run is longer than the kernel spans different bases of the window on the two strands). If it agrees and the bit is set, that is the only hit; otherwise the window is searched as usual. At the ends of a query only some placements of a shape set lie in it (with four shapes of 39 bases in a window of 59, 40 of the 58 windows of a 76-base read); such a window is compared on the care bases of those placements only, and the bit applies to it as well, since its keys are among those of the full window. The shifted position is kept through mismatches. `UniqueWindows::runs` stores them as the boundaries of runs of positions marked on both strands, in an Elias–Fano sequence (`UniqueRuns`); on the kestrel k = 39 graph this takes 0.05 bits per position instead of 2, with the same results. The runs can be kept in the index file (`RsHash::store_unique_runs`; `build --shift`, or `unique` for a file that exists). They follow the index of format version 3, and such a file has version 4; files without runs are written as before, and both are read. The space report gives their size next to the total, which is compared with upstream's.
- **Limit on the hits of a window** (`StreamingLocate::set_max_hits`, `UnitigLocate::set_max_hits`, `locate --max-hits`; not in upstream, off unless set): a window with more hits than the limit is reported as if it had none, and counted. Hits are counted per shape, as `num_positions` is. The number is known before any position is read, from the bucket bounds of the shape tables or from the headers of the unitigs' occurrence lists, so the long lists are never touched; only the core lists (at most `--core-limit` entries) are read to count their matches. On both routes the same windows are skipped if the longest run of every shape is the kernel; with a longer run the two strands of a span belong to neighbouring windows, and which one depends on the strand a unitig is stored on.
- **Projection tables** (`unitig::UnitigLocate`; not in upstream): from a hit in a unitig to the reference positions of that unitig takes two dependent loads. A block of one cache line per 2^shift text positions (shift at most 8, less if unitigs are short enough that more than seven could start in a block) says which unitig a position is in, where that unitig starts and where its occurrence list is. A list is a five-word header and the positions of the unitig's occurrences in the references laid end to end, forward occurrences first, so a hit adds one offset to a run of words and reverses nothing per position. In each orientation the occurrences that no earlier one of their reference overlaps come first; a span within the `k - 1` bases two adjacent occurrences share is reported through those only, which is how an occurrence is reported once without sorting. A window with several hits is resolved in three steps, one per following window (its blocks are asked for, then its lists, then the lists are read): a window in a repeat has hits in many unitigs, and the search of the next windows runs meanwhile. The last-level hits are taken one per shape and strand, not joined per position, in shift closure as well, since every shape is projected by itself. Positions are 32-bit words if the references together have fewer than 2^32 bases and 64-bit words otherwise; block and list offsets are 64 bits in both cases. There is one way from a hit to its occurrences (`UnitigLocate::locate`, which hands runs of positions to a `RunSink`); storing (`query`) and counting (`count`) differ in the sink only. On human (k = 39 graph) the blocks and lists take 6.23 bits per reference window; piscem's own occurrence table takes 3.27.
- **Locate query speed** (not in upstream; results unchanged):
  - *Handing out hits as they are read.* The last level passes the positions of every (shape, strand) to a `HitSink` as an iterator over the packed entries. Nothing is collected or merged unless the caller asks for the hits of a window as a slice (`StreamingLocate::query`).
  - *Long buckets in last-level keys.* Keys of repeat cores share their high bits and fall thousands to a bucket of the Elias–Fano sequence. Lookups there bisect the bucket unless it ends within a few bits of the first word (`contains_clustered`). Minimiser sets keep the linear scan, which is faster for their short buckets.
  - *Keys of one window side by side.* A window of a shape set asks the shape tables for one key per shape and strand, and from a key to its entries is a chain of six or seven cache misses. Every step of the lookup is taken for all keys before the next (`RsHash::last_ranges`, `LastTable::may_hold` and following), so the chains overlap instead of following one another. A long bucket of the key sequence is bisected three steps at a time, with the seven values those steps can read asked for together (`EliasFano::bisect`).
  - *Reading position lists.* A position is one unaligned load, a shift and a mask, as in upstream's `compact_vector::access`. The address, width and mask of the vector stay in registers over a run (`CompactVec::narrow_range`); read through the reference they were loaded again for every position, because of the barrier in `util::touch`. Runs are deliberately not summed eight at a time: see *Counting locate*.
  - *Loading on huge pages.* Each vector of an index file is allocated once at its final size and read in place. Vectors grown while reading were moved by the allocator, and the kernel then backed about a quarter of a 16 GB index with transparent huge pages (upstream: nearly all), so most lookups missed the TLB.
  - *Core lists.* The left flanks, right flanks and positions of eight entries are unpacked together, one vector load each (the loads are not masked to the bytes of the entries, so a `CompactVec` has 64 bytes of padding in memory). The tests of all shapes run on the eight lanes and leave one byte of shapes per lane, whatever the number of shapes. The matching positions are then handed on one by one (`HitList`, `HitSink::list`).
  - *Windows in blocks.* On an index whose first-level minimiser set is larger than 2^29 bits, `StreamingLocate::query` works out the windows and first-level minimisers of up to 128 positions in one loop and searches them in a second (`prepare`). The memory for the lookup of all new minimisers of the block is prefetched between the two, and the first half of the lookup (the start of the bucket in the Elias–Fano sequence) is done there and not repeated (`EliasFano::bucket`, `contains_from`). On smaller indexes there is nothing to prefetch, and every window is worked out when it is searched, as in C++: blocks would cost up to 10% there. In both cases every window is worked out once. With shift closure the minimisers run 8 windows ahead instead (`Lookahead`), so that nothing is prefetched while windows are being shifted.
- **Counting locate** (`CountSink`; `StreamingLocate::count`, `UnitigLocate::count`, the CLI's `locate` without `--output`): there is no code that only counts. The hits take the way every other sink gets them, and `CountSink` computes each position on its own and keeps none. Upstream does the same: it decodes each position and passes it to `do_not_optimize`, an empty assembly statement that needs the value in a register, and `util::touch` is that statement. Neither side can skip a position, and each is put in a register and counted on its own. One step differs: in the core lists the port unpacks the packed positions of eight entries with one vector load (as both programs do for the flanks) before going through the matching ones, where upstream unpacks each matching position by itself. The tables and level buckets are read one position at a time in both. Until 2026-12-22 the port summed the positions with AVX-512 on both routes, which is not; locate times measured before that with long position lists (cod above all) are too low and must not be compared with upstream.
- **`KmerStream`**: a per-k-mer streaming engine with positions, for contiguous k-mers. `KmerStream::query` looks up all k-mers of a query. On an index whose first-level minimiser set is larger than 2^29 bits it works out the first-level minimisers of several k-mers ahead and prefetches their memory, as `StreamingLocate::query` does. A k-mer found by extension needs no minimiser, so a block is prepared only when a search is due; it starts at 8 k-mers after a hit and doubles up to 128 while nothing is found.
