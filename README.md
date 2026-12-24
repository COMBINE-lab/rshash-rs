# rshash-rs

A pure Rust implementation of the **RSHash** k-mer dictionary, ported from the upstream C++ implementation at **[jonsmcode/rshash](https://github.com/jonsmcode/rshash)** (branch `multishapes`, commit [`b273cea`](https://github.com/jonsmcode/rshash/commit/b273ceac0d2ef8499ea474ed1d1bb93e02ee43e1)).

RSHash is a compressed, exact k-mer dictionary:
- It replaces the minimal perfect hash functions of SSHash with Elias–Fano bitvectors that support rank and select.
- It handles skewed minimiser distributions with up to three minimiser levels plus a last level for the remaining k-mers.
- It answers membership queries (point and streaming) and, optionally, *locate* queries.

This port includes the gapped k-mer / k-mer pattern (**shapes**) support of the upstream `multishapes` branch. It is also generic over windows of up to 63 bases.
- **Kept identical to C++:** everything that defines the data structure (hash functions and seeds, minimiser rules, level cascade, text layout, shape alignment).
- **Fixed:** bugs and unfinished code paths on that branch now follow their intended semantics.
- **Documented:** every difference is listed in [DEVIATIONS.md](DEVIATIONS.md).

## Citation

If you use RSHash, please cite the original paper:

> Jonas Schulte-Mattler and Knut Reinert. **RSHash: a fast and space-efficient hash table for k-mers.**
> *Bioinformatics* 42(Suppl 2):btag440, 2026. doi:[10.1093/bioinformatics/btag440](https://doi.org/10.1093/bioinformatics/btag440)
> (PMID [42635238](https://pubmed.ncbi.nlm.nih.gov/42635238/), [PMC13501323](https://pmc.ncbi.nlm.nih.gov/articles/PMC13501323/))

```bibtex
@article{schulte-mattler2026rshash,
  author  = {Schulte-Mattler, Jonas and Reinert, Knut},
  title   = {{RSHash}: a fast and space-efficient hash table for k-mers},
  journal = {Bioinformatics},
  volume  = {42},
  number  = {Supplement_2},
  pages   = {btag440},
  year    = {2026},
  doi     = {10.1093/bioinformatics/btag440}
}
```

## Build

```bash
cargo build --release           # binaries: target/release/{rshash, rshash-tools}
cargo test --release            # unit tests + brute-force exactness tests
```

`.cargo/config.toml` builds with `-C target-cpu=native`, like the C++ `-march=native`, so the BMI2 `pext`/`pdep` instructions are used. Portable fallbacks exist. It also aligns loops to cache lines (`-C llvm-args=-align-loops=64`). A crate that uses the library builds with its own flags: set both there too, the first above all.

## Command line

The command line matches the C++ binary:

```bash
# contiguous 31-mers, 2 minimiser levels
rshash build  -i genome.fa -d genome.rsh -k 31 --level 2 --m1 18 --m2 21 --t1 64 --t2 64
rshash lookup -d genome.rsh -q reads.fq            # streaming lookup
rshash lookup -d genome.rsh -q reads.fq --dump per_read.tsv
rshash locate -d genome.rsh -q reads.fq --output hits.tsv   # needs --loc at build
rshash unique -d genome.rsh --threads 16                    # makes locate --shift start at once
rshash bench  -d genome.rsh                        # random positive/negative point lookups

# gapped k-mers: one or more shapes (repeat --shapes or use commas)
rshash build -i genome.fa -d gapped.rsh --shapes 0x5FFFFFFD --shapes 0x1FFFFFFF --loc
```

| Option | Default | Meaning |
|---|---|---|
| `-k` | 31 | k-mer length (1–63); ignored with `--shapes` |
| `--level` | 2 | number of minimiser levels (1–3) |
| `--m1 --m2 --m3` | 18 21 23 | minimiser length per level (≤ 31, ≤ kernel length) |
| `--t1 --t2 --t3` | 64 | maximum bucket size per level; minimisers occurring more often move to the next level |
| `-t` | 0 | locate only: store and locate only the k-mers/shapes occurring fewer than `t` times in the text, on both strands (0 = all). Needs `--loc`, odd minimiser lengths and, with shapes, longest runs equal to the kernel |
| `--loc` | off | build locate support |
| `--ht` | off | last level as Elias–Fano instead of hash tables (inverted, as in C++) |
| `--no-last-level` | off | build: drop the k-mers/shapes with frequent minimisers on all levels (smaller, not exact) |
| `--shift` | off | locate: skip the search where a match continues in a unique part of the text (same results). build, with `--loc`: store the unique parts in the index, which `locate --shift` otherwise works out at every start; `rshash unique -d index.rsh` adds them to an existing file |
| `--threads` | 1 | threads for finding the unique parts |
| `--max-hits` | – | locate: report no hits of a window that has more than this many |
| `--locations` | off | locate without `--output`: work out the sequence, the position in it and the strand of every hit. Without this option, the position is one in all sequences laid end to end |
| `--checksum` | off | locate `--locations`: also print a checksum of the locations, to compare two programs (slower) |
| `--first` | off | lookup: stop a query at its first positive window |
| `--shapes` (or `--shape`) | – | shape masks: decimal, `0x…` or `0b…` |

### Shapes

Bit *i* of a shape (from the least significant bit) marks base *i* of the window as a care position. Because windows store their first base in the lowest bits, the binary literal reads right-to-left in sequence order.

For example, `0x5FFFFFFD` = `1011111111111111111111111111101` is a palindromic shape:

- window length 31;
- 27-base contiguous kernel;
- weight 29.

With several shapes:

- The kernel `K` is the shortest of their longest runs of ones.
- Every shape is aligned so that its run starts at the kernel.
- The common window has `L = K + 2·O` bases.
- Minimisers are computed on the kernel only.

A shape describes care positions of the query, in query direction, and the text is double-stranded (as upstream since `dadafb0`). A window matches if, for at least one shape, the query's care bases equal those of a text span lying in one input sequence, read on either strand. Take the shape `###-#` (base 3 is a wildcard) and the text `GATCC`:

| read | | result |
|---|---|---|
| `GATAC` | forward strand, error at read base 3 | hit |
| `GGAAC` | reverse strand (`GGATC`), error at read base 3 | hit |
| `GAATC` | reverse strand, error at read base 1 | miss |

Near the ends of a query, a shape shorter than the window still counts wherever it fits in the query. `locate` reports the text position of the kernel of each match, its strand, and which shapes matched there.

For an index over unitigs, `rshash::unitig` reports shape occurrences in reference coordinates, given a table of where each unitig occurs. This is exact when every shape spans at most `k` bases of the de Bruijn graph. Two things make this fast on reads that follow a unitig. Contiguous k-mers of the graph's own order are found with the extending lookup, since each occurs at one place in the unitigs. For shapes, `RsHash::unique_windows` marks the unitig windows whose shapes match nowhere else, and `StreamingLocate::query_shift` (`UnitigLocate::set_unique`) then shifts the previous match by one base and searches the index only if the shifted window does not match or is not marked ("shift closure"). The results are the same as searching every window.

### Tools (`rshash-tools`)

Ports of the upstream `test/` programs:

| Tool | Purpose |
|---|---|
| `hashtable` | Brute-force hash-set oracle. `--aligned` uses the index's shape semantics; without it, the C++ tool's per-shape, forward-only semantics. |
| `datasets` | Plants `-n` random reads of length `-l` into a text, then mutates them with `-e`% errors ("artificial ds for gapped kmers"). |
| `preproc` | Splits sequences at non-ACGT characters, keeping runs of at least k bases. |
| `ministats` | Minimiser frequency / k-mer coverage table. |

## Library

```rust
use rshash::{AnyIndex, Params, input};

let (text, _non_acgt) = input::read_text("genome.fa")?;
let params = Params { k: 31, levels: 2, m: [18, 21, 23], t: [64, 64, 64], loc: true, ..Params::default() };
let index = AnyIndex::build(text, &params)?;     // u64 windows up to 32 bases, u128 up to 63
index.save_file("genome.rsh")?;

rshash::with_index!(&index, idx => {
    let mut engine = idx.streaming_lookup();     // reusable across reads
    let hits = engine.query(b"ACGT...");         // number of windows present
    let mut loc = idx.streaming_locate();
    loc.query(b"ACGT...", |window, hits| { /* Hit { pos, forward } */ });
});
```

`RsHash<W>` is the index over `u64` or `u128` windows. `AnyIndex` picks the word type from the window length.

## Layout

```
crates/rshash/src/        library (one module per C++ component)
  alphabet.rs  word.rs    dna4 encoding, packed windows, rc, pext/pdep (util.hpp, kmerview)
  hash.rs                 MurmurHash2_64 + mixer_64 (minimiser_views.hpp)
  shape.rs                shapes and their alignment (shape.hpp)
  text.rs                 packed text + sequence endpoints (build.cpp, rshash.hpp)
  bits.rs  ef.rs          rank/select bitvector, packed ints, Elias–Fano (EliasFano.hpp, compact_vector.hpp)
  minimizer.rs            query-side and build-side minimisers
  index.rs                RSHash, build, serialisation (rshash.hpp, build.cpp, io.cpp)
  last_level.rs           hash-set / hash-map / Elias–Fano last level (flat_map.hpp)
  location.rs             sequence, position and strand of every hit
  query.rs                point/streaming lookup and locate (lookup.cpp, locate.cpp)
  stats.rs                print_info report
crates/rshash/tests/      brute-force exactness tests
crates/rshash-cli/        `rshash` binary (main.cpp)
crates/rshash-tools/      `rshash-tools` binary (test/*.cpp)
parity/                   C++ oracle build, data preparation, parity harness
```

## Testing

- **Unit tests.** They cover:
  - the MurmurHash magics against golden values (verified against the C++ build);
  - reverse complements and rolling windows against naive implementations;
  - `pext`/`pdep` fallbacks against BMI2;
  - rank/select on uniform and skewed densities;
  - Elias–Fano (`contains`, `rank`, `select`, predecessor) including 128-bit universes;
  - shape geometry;
  - query-side and build-side minimisers against brute force.
- **Exactness tests** (`crates/rshash/tests/exactness.rs`). Every answer is compared with a brute-force oracle, per window:
  - point lookup;
  - streaming lookup;
  - point locate;
  - streaming locate.

  The grid covers:
  - levels 1–3;
  - large and tiny thresholds (so deep levels and the last level are populated);
  - hash-table vs Elias–Fano last level, with and without `--loc`;
  - k ∈ {9, 15, 31, 32, 33, 47, 63};
  - single, multiple, palindromic, non-palindromic, off-centre and >32-base shapes.

  The inputs include repeats, low-complexity sequences, both strands, empty and short sequences, and chimeric queries across sequence boundaries. Save/load is also checked: answers must be identical and re-serialisation byte-identical.

### Parity with the C++ implementation

```bash
parity/prepare_data.sh [--large]                 # E. coli (+ C. elegans) and sampled reads
module load gcc/14.2.0 cmake/3.29.2              # C++20 toolchain for the reference
git -C ../rshash submodule update --init --recursive
cmake -S parity/cpp -B parity/work/cpp-build -DCMAKE_BUILD_TYPE=Release -DRSHASH_SRC=$PWD/../rshash
cmake --build parity/work/cpp-build -j
parity/parity.sh                                 # builds both indexes, compares every read
```

`parity/cpp` builds the unmodified upstream sources plus a small driver (`cpp_dump.cpp`) that prints per-read window and hit counts. `parity.sh` compares those counts with `rshash lookup --dump` and with the `hashtable --aligned` oracle.

For upstream at `dadafb0`, build into a separate directory and tell the script how upstream spells the shape option:

```bash
cmake -S parity/cpp -B parity/work/cpp-build-dadafb0 -DCMAKE_BUILD_TYPE=Release -DRSHASH_SRC=$PWD/../rshash
cmake --build parity/work/cpp-build-dadafb0 -j
CPP_BUILD=$PWD/parity/work/cpp-build-dadafb0 CPP_SHAPES_FLAG=--shape parity/parity.sh
```

Results against `dadafb0` on E. coli K-12 split into 3,036 unitig-like chunks, with 100k 150-bp reads (1% errors, 20% random). "Reads differing" counts reads whose number of windows or of positive windows differs:

| config | oracle | C++ | Rust | reads differing |
|---|---:|---:|---:|---:|
| `-k 31 --level 1` (also `--t1 8`) | 6,873,370 | 6,873,370 | 6,873,370 | 0 |
| `-k 31 --level 2 --t1 4 --t2 8` | 6,873,370 | 6,873,370 | 6,873,370 | 0 |
| `-k 31 --level 3 --t1 2 --t2 2 --t3 4` | 6,873,370 | 6,873,370 | 6,873,370 | 0 |
| `-k 25 --level 2 --t1 3 --t2 3` | 7,696,248 | 7,696,248 | 7,696,248 | 0 |
| `-k 21 --loc` | 8,288,636 | 8,288,636 | 8,288,636 | 0 |
| symmetric shape, 35-base window (levels 1, 2, `--ht`) | 6,627,124 | 6,627,124 | 6,627,124 | 0 |
| non-palindromic shape, 36-base window (levels 1, 2, `--ht`) | 6,500,017 | 6,500,017 | 6,500,017 | 0 |
| both of these shapes | 6,758,743 | 6,758,743 | 6,758,743 | 0 |
| three shapes (adds 28 contiguous bases), 2 levels | 7,411,781 | 7,411,781 | 7,411,781 | 0 |
| `--shapes 15855` (24-base window, no extensions) | 11,248,987 | 11,248,987 | 11,248,987 | 0 |
| `--shapes 0x5FFFFFFD` (31-base window) | 7,013,210 | 7,022,539 | 7,013,210 | 8,049 (D14) |
| `--shapes 268435445` (32-base window) | 7,423,306 | 7,426,128 | 7,423,306 | 2,119 (D14) |

The last two rows are an upstream problem with hit extension in windows of at most 32 bases (DEVIATIONS.md, D14). Upstream no longer builds `-k 32` (it requires odd k).

### Performance

`parity/bench.sh` builds each index with both binaries and reports the median query time of repeated runs, the index size, and build time and peak memory. Measured on 2026-12-23 (the transcriptome table: 2026-12-15) against upstream `dadafb0` with the hit-extension fix of DEVIATIONS D14 applied (without it, upstream's lookups with windows of at most 32 bases are wrong and about twice as slow), single-threaded on one pinned core of an AMD EPYC 9555; C++ built with gcc 14.2 `-O3 -march=native`. Both binaries report identical answers in every row. `locate` without `--output` does what upstream does: it goes through the positions one at a time and stores none. One difference: positions in the core lists of shape indexes are unpacked eight per vector load before they are handed on one by one (DEVIATIONS.md, core lists).

Times are ns per query window (median of 7 runs); sizes are bits per k-mer. The shapes are a symmetric one with a 35-base window, a non-palindromic one with a 36-base window, and one with a 31-base window (`1610612733`).

| E. coli (100k reads) | C++ ns | Rust ns | C++ bits | Rust bits |
|---|---:|---:|---:|---:|
| `-k 31 --level 1`, lookup | 9.2 | 9.1 | 7.79 | 7.75 |
| `-k 31`, 3 levels, lookup | 20.2 | 17.3 | 6.50 | 6.49 |
| `-k 21 --loc`, lookup | 14.4 | 12.7 | 10.77 | 10.03 |
| symmetric shape, lookup | 17.9 | 18.0 | 9.18 | 9.26 |
| non-palindromic shape, lookup | 18.8 | 17.8 | 8.65 | 8.73 |
| both shapes, lookup | 21.4 | 18.1 | 9.25 | 9.37 |
| 31-base window, lookup | 15.9 | 13.9 | 8.11 | 8.12 |
| `-k 31 --loc`, locate | 24.5 | 24.4 | 7.79 | 7.75 |
| 31-base window, locate | 34.0 | 27.7 | 8.14 | 8.14 |
| symmetric shape, locate | 37.5 | 35.0 | 9.20 | 9.24 |
| both shapes, locate | 39.8 | 39.9 | 9.20 | 9.25 |
| both shapes, locate, `--core-limit 0` | 42.9 | 39.9 | 9.35 | 9.44 |

| C. elegans (500k reads) | C++ ns | Rust ns | C++ bits | Rust bits |
|---|---:|---:|---:|---:|
| `-k 31`, lookup | 22.5 | 19.9 | 7.66 | 7.68 |
| `-k 31 --loc`, locate | 60.9 | 54.2 | 8.11 | 8.09 |
| symmetric shape, lookup | 43.9 | 40.2 | 11.20 | 11.46 |
| symmetric shape, locate | 104.4 | 90.5 | 11.62 | 11.74 |
| 31-base window, lookup | 33.8 | 30.3 | 9.58 | 9.65 |
| 31-base window, locate | 87.5 | 72.1 | 9.97 | 10.04 |
| both shapes, lookup | 50.5 | 39.9 | 12.14 | 12.79 |
| both shapes, locate | 109.9 | 98.0 | 11.82 | 11.94 |
| both shapes, locate, `--core-limit 0` | 119.1 | 98.0 | 14.12 | 14.29 |

C. elegans builds take 3.4–5.1 s and 421–657 MB in C++, and 3.9–5.2 s and 335–525 MB in Rust (one thread; the C++ last level uses one thread per structure).

A larger, repetitive text: the human transcriptome (GENCODE, 641 Mbp, about 27 occurrences per k-mer) and its unitigs (129 Mbp), all with `--loc`, 100k reads, median of 3 runs. "Core 27" is the 31-base-window shape above; "core 21" is `738197482`. The Rust locate times of this table are from before 2026-12-22, when positions were still summed with AVX-512, and are too low to be compared with upstream (DEVIATIONS.md, counting locate).

| transcriptome | text | C++ lookup | Rust lookup | C++ locate | Rust locate | C++ bits | Rust bits |
|---|---|---:|---:|---:|---:|---:|---:|
| `-k 31` | references | 54.4 | 30.9 | 251.9 | 213.6 | 9.14 | 9.26 |
| `-k 31` | unitigs | 21.7 | 18.5 | 67.1 | 64.2 | 9.08 | 9.07 |
| core 27 | references | 63.2 | 52.1 | 335.7 | 278.5 | 10.95 | 11.07 |
| core 27 | unitigs | 27.9 | 24.1 | 92.2 | 83.1 | 10.83 | 10.91 |
| core 21 | references | 68.5 | 67.2 | 468.6 | 406.6 | 18.02 | 18.23 |
| core 21 | unitigs | 33.5 | 34.5 | 159.2 | 156.5 | 18.77 | 19.27 |

The port is level with upstream (within 1%) or faster in every row but one, core-21 lookup on the transcriptome unitigs (3% slower); the transcriptome locate columns are left out of this. Indexes are within 3% of upstream's size, except lookup-only indexes with several shapes (5% larger on C. elegans). The remaining difference is mostly the port's rank/select structures, which take 0.1–0.4 bits per k-mer more, and one strand bit per last-level position in locate indexes of contiguous k-mers.

A benchmark on a genome times one mix of work, so an operation that is slower than in C++ can go unnoticed until another data set has more of it. `parity/regimes.sh` therefore times locate on synthetic texts, one kind of work at a time: families of 1 to 6,000 copies with 0, 3 or 10% divergence, contiguous 31-mers, one shape and four shapes, and reads that match, have errors or do not match. It fails if any of the 180 cells differs from C++ in its counts or takes more than 1.05 times as long. It keeps about 25 GB of texts and indexes. Run it after every change to the search:

```bash
CPP=$PWD/parity/work/cpp-build-dadafb0/rshash WORK=/path/with/space parity/regimes.sh
```

On 2026-12-23 all 180 cells pass: the times are 0.80 of those of C++ in the geometric mean, 1.02 in the worst cell.

## License

rshash-rs is distributed under the BSD 3-Clause license (see [LICENSE](LICENSE)). It is a port of the upstream RSHash, which is © 2026 Jonas Schulte-Mattler and distributed under the MIT license. That license is reproduced in [LICENSE-UPSTREAM](LICENSE-UPSTREAM).
