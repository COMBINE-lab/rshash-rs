//! `rshash` command line (port of `source/main.cpp`).
//!
//! Same positional command, options, defaults and report labels as the C++
//! `rsindex` binary:
//!
//! ```text
//! rshash build  -i text.fa -d index.rsh [-k 31] [--level 2] [--m1 18 --m2 21 --m3 23]
//!               [--t1 64 --t2 64 --t3 64] [-t 0] [--loc] [--ht] [--shapes S ...]
//! rshash lookup -d index.rsh -q reads.fq
//! rshash locate -d index.rsh -q reads.fq [--output hits.tsv]
//! rshash bench  -d index.rsh
//! rshash unique -d index.rsh [--threads 8]
//! ```

use anyhow::{Context, Result, bail};
use clap::{Parser, ValueEnum};
use rshash::{
    AnyIndex, CountSink, Hit, KmerWord, LocationSink, Params, RsHash, SequenceTable, UniqueRuns, input, with_index,
};
use std::io::Write;
use std::path::PathBuf;
use std::time::Instant;

#[derive(Clone, Copy, Debug, ValueEnum, PartialEq, Eq)]
enum Cmd {
    Build,
    Lookup,
    Locate,
    Bench,
    Unique,
}

fn parse_shape(s: &str) -> Result<u64, String> {
    let s = s.trim();
    let r = if let Some(h) = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X")) {
        u64::from_str_radix(&h.replace('_', ""), 16)
    } else if let Some(b) = s.strip_prefix("0b").or_else(|| s.strip_prefix("0B")) {
        u64::from_str_radix(&b.replace('_', ""), 2)
    } else {
        s.parse::<u64>()
    };
    r.map_err(|e| format!("invalid shape '{s}': {e}"))
}

#[derive(Parser, Debug)]
#[command(name = "rshash", version, about = "RSHash: a k-mer dictionary based on rank/select bitvectors (Rust port)")]
struct Args {
    /// command: build, lookup, locate, bench, unique (adds what `locate --shift`
    /// needs to an index file, as `build --shift` does)
    #[arg(value_enum)]
    cmd: Cmd,
    /// input file (FASTA/FASTQ, optionally compressed)
    #[arg(short = 'i', long = "input")]
    input: Option<PathBuf>,
    /// query file (FASTA/FASTQ, optionally compressed)
    #[arg(short = 'q', long = "query")]
    query: Option<PathBuf>,
    /// index file
    #[arg(short = 'd', long = "dict")]
    dict: PathBuf,
    /// k-mer length (ignored with --shapes)
    #[arg(short = 'k', long = "k-mer", default_value_t = 31)]
    k: u32,
    /// number of minimiser levels (1..3)
    #[arg(long = "level", default_value_t = 2)]
    level: u32,
    /// minimiser1 length
    #[arg(long = "m1", default_value_t = 18)]
    m1: u32,
    /// minimiser2 length
    #[arg(long = "m2", default_value_t = 21)]
    m2: u32,
    /// minimiser3 length
    #[arg(long = "m3", default_value_t = 23)]
    m3: u32,
    /// threshold1 (max minimiser bucket size of level 1)
    #[arg(long = "t1", default_value_t = 64)]
    t1: u16,
    /// threshold2
    #[arg(long = "t2", default_value_t = 64)]
    t2: u16,
    /// threshold3
    #[arg(long = "t3", default_value_t = 64)]
    t3: u16,
    /// locate only (needs --loc; the index does not support lookup): only store and
    /// locate the k-mers/shapes occurring fewer than t times in the text, on both
    /// strands (0 = all). Minimiser lengths must be odd, and with shapes every
    /// longest run must be the kernel. Minimisers occurring >= t times are passed
    /// on to the next level
    #[arg(short = 't', default_value_t = 0)]
    t: u16,
    /// enable locate
    #[arg(long = "loc")]
    loc: bool,
    /// do not use hashtable on last level (use Elias-Fano instead)
    #[arg(long = "ht")]
    ht: bool,
    /// shape values (repeat the option or separate by commas; decimal, 0x.., 0b..);
    /// bit i = base i of the window (first base = least significant bit)
    #[arg(long = "shapes", alias = "shape", value_parser = parse_shape, value_delimiter = ',', num_args = 1..)]
    shapes: Vec<u64>,
    /// build: do not store the k-mers/shapes with frequent minimisers on all levels
    /// (no last level; the index is then not exact)
    #[arg(long = "no-last-level")]
    no_last_level: bool,
    /// build with --loc and shapes: the cores (the part all shapes share) with frequent
    /// minimisers on all levels are stored with lists of their positions if they occur
    /// at most this often, the shapes of the other cores in tables. 0: all shapes in
    /// hash tables
    #[arg(long = "core-limit", default_value_t = 3000)]
    core_limit: u32,
    /// lookup: stop the search in a query at its first found k-mer/shape
    #[arg(long = "first")]
    first: bool,
    /// locate: write every hit as TSV (query, kernel position in the query, sequence,
    /// kernel offset in the sequence, strand, bit mask of the matching shapes)
    #[arg(long = "output")]
    output: Option<PathBuf>,
    /// locate, without --output: work out the sequence, the position in it and the strand
    /// of every hit, not only its position in the sequences laid end to end
    #[arg(long = "locations")]
    locations: bool,
    /// locate --locations: also print a checksum of the locations (slower)
    #[arg(long = "checksum", requires = "locations")]
    checksum: bool,
    /// locate: do not search windows that continue a match in a unique part of the
    /// text (shift closure); the unique parts are worked out after loading unless they
    /// are stored in the index. build (with --loc): store them
    #[arg(long = "shift")]
    shift: bool,
    /// locate: report no hits of a window with more than this many (skipped windows are
    /// among the positive ones, and their number is printed)
    #[arg(long = "max-hits")]
    max_hits: Option<u64>,
    /// threads for working out the unique parts (all else uses one)
    #[arg(long = "threads", default_value_t = 1)]
    threads: usize,
    /// lookup: write per-record counts as TSV (record, length, windows, hits),
    /// the format of parity/cpp/cpp_dump.cpp
    #[arg(long = "dump")]
    dump: Option<PathBuf>,
    /// bench: number of k-mers per round
    #[arg(long = "bench-kmers", default_value_t = 1_000_000)]
    bench_kmers: usize,
}

fn main() {
    let args = Args::parse();
    let r = match args.cmd {
        Cmd::Build => build(&args),
        Cmd::Lookup => lookup(&args),
        Cmd::Locate => locate(&args),
        Cmd::Bench => bench(&args),
        Cmd::Unique => unique(&args),
    };
    if let Err(e) = r {
        eprintln!("[ERROR] {e:#}");
        std::process::exit(1);
    }
}

fn build(args: &Args) -> Result<()> {
    let Some(input_path) = &args.input else { bail!("provide input file.") };
    let params = Params {
        k: args.k,
        levels: args.level,
        m: [args.m1, args.m2, args.m3],
        t: [args.t1, args.t2, args.t3],
        threshold: args.t,
        loc: args.loc,
        use_ht: !args.ht,
        shapes: args.shapes.clone(),
        store_last_level: !args.no_last_level,
        core_limit: args.core_limit,
    };
    if args.shift && !args.loc {
        bail!("--shift needs --loc");
    }
    let geo = params.geometry()?;
    if let Some(s) = &geo.shapes {
        println!("{s}");
    }
    println!("loading text...");
    let t0 = Instant::now();
    let (text, non_acgt) = input::read_text(input_path).with_context(|| format!("reading {}", input_path.display()))?;
    println!("text length: {}", text.len());
    println!("no sequences: {}", text.num_sequences());
    if non_acgt > 0 {
        eprintln!("warning: {non_acgt} non-ACGT characters were converted to A");
    }
    println!("building dict...");
    let mut index = AnyIndex::build_with_log(text, &params, &mut |m| println!("{m}"))?;
    index.set_non_acgt(non_acgt);
    if args.shift {
        println!("finding unique windows...");
        index.store_unique_runs(args.threads);
    }
    println!("{}", index.report());
    index.save_file(&args.dict).with_context(|| format!("writing {}", args.dict.display()))?;
    eprintln!("build time: {:.2}s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn load(args: &Args) -> Result<AnyIndex> {
    AnyIndex::load_file(&args.dict).with_context(|| format!("loading {}", args.dict.display()))
}

/// Adds the unique runs to an index file. The new file takes the place of the
/// old one once it is complete.
fn unique(args: &Args) -> Result<()> {
    let mut index = load(args)?;
    if !index.has_locate() {
        bail!("index does not support locate");
    }
    let t0 = Instant::now();
    index.store_unique_runs(args.threads);
    print_runs(index.unique_runs().unwrap(), &format!("computed in {:.1} s", t0.elapsed().as_secs_f64()));
    let mut tmp = args.dict.clone().into_os_string();
    tmp.push(format!(".{}.tmp", std::process::id()));
    let tmp = PathBuf::from(tmp);
    let written = index.save_file(&tmp).and_then(|()| std::fs::rename(&tmp, &args.dict));
    if written.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    written.with_context(|| format!("writing {}", args.dict.display()))
}

fn print_runs(runs: &UniqueRuns, how: &str) {
    println!("unique windows: {} runs, {} bits, {how}", runs.num_runs(), runs.bit_size());
}

fn lookup(args: &Args) -> Result<()> {
    let Some(qpath) = &args.query else { bail!("provide query file.") };
    // load the index before the queries (see `locate`)
    let index = load(args)?;
    if !index.has_lookup() {
        bail!("index built with the k-mer/shape threshold -t {} only supports locate", index.params().threshold);
    }
    println!("loaded index...");
    println!("loading queries...");
    let queries = input::read_sequences(qpath).with_context(|| format!("reading {}", qpath.display()))?;
    println!("querying...");
    let mut dump: Option<Box<dyn Write>> = match &args.dump {
        Some(p) => Some(Box::new(std::io::BufWriter::new(std::fs::File::create(p)?))),
        None => None,
    };
    let (kmers, found, found_queries, extensions, ns) = with_index!(&index, idx => {
        let mut eng = idx.streaming_lookup();
        eng.first_hit = args.first;
        let mut found_queries = 0u64;
        let t0 = Instant::now();
        let mut found = 0u64;
        let mut kmers = 0u64;
        for (i, q) in queries.iter().enumerate() {
            let h = eng.query(q);
            let w = idx.num_windows(q.len());
            if let Some(d) = dump.as_mut() {
                writeln!(d, "{i}\t{}\t{w}\t{h}", q.len())?;
            }
            found += h;
            found_queries += (h > 0) as u64;
            kmers += w;
        }
        (kmers, found, found_queries, eng.extensions, t0.elapsed().as_nanos())
    });
    if let Some(d) = dump.as_mut() {
        d.flush()?;
    }
    println!("==== query report:");
    println!("num_kmers = {kmers}");
    println!("num_positive_kmers = {found} ({}%)", found as f64 / kmers as f64 * 100.0);
    println!("time_per_kmer = {}", ns as f64 / kmers as f64);
    println!("extensions = {extensions}");
    let reads = queries.len();
    println!("num_reads = {reads}");
    println!("num_found_queries = {found_queries} ({}%)", found_queries as f64 / reads as f64 * 100.0);
    println!("time_per_read = {}", ns as f64 / reads as f64);
    println!("first_hit = {}", args.first as u8);
    Ok(())
}

fn locate(args: &Args) -> Result<()> {
    let Some(qpath) = &args.query else { bail!("provide query file.") };
    // load the index before the queries: its large arrays then get better
    // (transparent huge page) placement, measurably speeding up queries
    println!("loading dict...");
    let index = load(args)?;
    println!("loading queries...");
    let queries = input::read_sequences(qpath).with_context(|| format!("reading {}", qpath.display()))?;
    if !index.has_locate() {
        bail!("index does not support locate");
    }
    let mut out: Option<Box<dyn Write>> = match &args.output {
        Some(p) => Some(Box::new(std::io::BufWriter::new(std::fs::File::create(p)?))),
        None => None,
    };
    println!("locating...");
    let mut checksum = None;
    let (kmers, found, positions, skipped, ns) = with_index!(&index, idx => {
        let mut eng = idx.streaming_locate();
        eng.set_max_hits(args.max_hits);
        let computed = (args.shift && idx.unique_runs().is_none()).then(|| {
            let t = Instant::now();
            let runs = idx.unique_windows(args.threads).runs();
            print_runs(&runs, &format!("computed in {:.1} s", t.elapsed().as_secs_f64()));
            runs
        });
        let runs = if args.shift { computed.as_ref().or(idx.unique_runs()) } else { None };
        if let (Some(r), None) = (runs, &computed) {
            print_runs(r, "from the index");
        }
        let table = args.locations.then(|| SequenceTable::of_text(idx.text()));
        let t0 = Instant::now();
        let (mut found, mut kmers, mut positions) = (0u64, 0u64, 0u64);
        if let Some(o) = out.as_mut() {
            for (qi, q) in queries.iter().enumerate() {
                kmers += idx.num_windows(q.len());
                let write = |wi: usize, hits: &[Hit]| {
                    // as upstream: one position per matching shape and orientation
                    positions += hits.iter().map(|h| h.shapes.count_ones() as u64).sum::<u64>();
                    for h in hits {
                        let (sid, off) = idx.hit_position(h);
                        let strand = if h.forward { '+' } else { '-' };
                        let _ = writeln!(o, "{qi}\t{wi}\t{sid}\t{off}\t{strand}\t{:#b}", h.shapes);
                    }
                };
                found += match runs {
                    Some(r) => eng.query_shift(q, r, write),
                    None => eng.query(q, write),
                };
            }
        } else {
            // every position (or location) is computed, none is kept
            macro_rules! visit {
                ($sink:expr) => {{
                    let mut sink = $sink;
                    for q in &queries {
                        kmers += idx.num_windows(q.len());
                        found += match runs {
                            Some(r) => eng.locate_shift(q, r, &mut sink),
                            None => eng.locate(q, &mut sink),
                        };
                    }
                    positions = sink.positions;
                    sink
                }};
            }
            match (&table, args.checksum) {
                // as upstream until dadafb0
                (None, _) => {
                    visit!(CountSink::default());
                }
                (Some(t), false) => {
                    visit!(LocationSink::<false>::new(t));
                }
                (Some(t), true) => checksum = Some(visit!(LocationSink::<true>::new(t)).checksum),
            }
        }
        (kmers, found, positions, eng.skipped, t0.elapsed().as_nanos())
    });
    if let Some(o) = out.as_mut() {
        o.flush()?;
    }
    println!("==== query report:");
    println!("num_kmers = {kmers}");
    println!("num_positive_kmers = {found}");
    println!("num_positions = {positions}");
    if let Some(c) = checksum {
        println!("checksum = {c}");
    }
    if args.max_hits.is_some() {
        println!("num_skipped_kmers = {skipped}");
    }
    println!("time_per_kmer = {}", ns as f64 / kmers as f64);
    Ok(())
}

/// Repeat timed rounds like the C++ `bench` until the running error is below
/// 5% of the mean (at least 10, at most 51 rounds). Returns (mean, sd, last count).
fn bench_rounds(label: &str, mut round_fn: impl FnMut(u64) -> (u64, f64)) -> (f64, f64, u64) {
    let mut error = 0.0;
    let mut times = Vec::new();
    let mut sum = 0.0;
    let mut round = 0u64;
    let mut found = 0;
    while (round < 10 || error / round as f64 > 0.05 * (sum / round as f64)) && round <= 50 {
        let (f, ns) = round_fn(round + 1);
        found = f;
        sum += ns;
        round += 1;
        error += ((sum / round as f64) - ns).abs();
        times.push(ns);
        println!(
            "round {round} {label}found {found} time per kmer: {ns}, avg: {}, error: {}",
            sum / round as f64,
            error / round as f64
        );
    }
    let mean = times.iter().sum::<f64>() / times.len() as f64;
    let avg = sum / round as f64;
    let sd = (times.iter().map(|x| (x - avg) * (x - avg)).sum::<f64>() / times.len() as f64).sqrt();
    (mean, sd, found)
}

fn bench_index<W: KmerWord>(idx: &RsHash<W>, n: usize) {
    // an index with a k-mer/shape threshold only supports locate
    if idx.has_lookup() {
        println!("bench pos lookup...");
        let (mean, sd, found) = bench_rounds("", |r| {
            let kmers = idx.random_text_windows(n, r);
            let t0 = Instant::now();
            let f = idx.lookup_many(&kmers);
            (f, t0.elapsed().as_nanos() as f64 / kmers.len() as f64)
        });
        println!("==== positive lookup:");
        println!("num_kmers = {n}");
        println!("num_positive_kmers = {found} ({}%)", found as f64 / n as f64 * 100.0);
        println!("pos_time_per_kmer = {mean}");
        println!("pos_time_per_kmer_variance = {sd}");

        println!("bench neg lookup...");
        let (mean, sd, found) = bench_rounds("", |r| {
            let kmers = idx.random_windows(n, r);
            let t0 = Instant::now();
            let f = idx.lookup_many(&kmers);
            (f, t0.elapsed().as_nanos() as f64 / kmers.len() as f64)
        });
        println!("==== negative lookup:");
        println!("num_kmers = {n}");
        println!("num_negative_kmers = {found} ({}%)", found as f64 / n as f64 * 100.0);
        println!("neg_time_per_kmer = {mean}");
        println!("neg_time_per_kmer_variance = {sd}");
    }

    if idx.has_locate() {
        println!("bench locate...");
        let mut hits = Vec::new();
        for (label, positive) in [("pos", true), ("neg", false)] {
            println!("bench {label} locate...");
            let (mean, sd, found) = bench_rounds("", |r| {
                let kmers = if positive { idx.random_text_windows(n, r) } else { idx.random_windows(n, r) };
                let t0 = Instant::now();
                let mut f = 0u64;
                for &v in &kmers {
                    hits.clear();
                    idx.locate(v, &mut hits);
                    f += hits.len() as u64;
                }
                (f, t0.elapsed().as_nanos() as f64 / kmers.len() as f64)
            });
            println!("==== locate:");
            println!("num_kmers = {n}");
            let what = if positive { "positive" } else { "negative" };
            println!("num_{what}_positions = {found} ({}%)", found as f64 / n as f64 * 100.0);
            println!("{label}_locate_time_per_kmer = {mean}");
            println!("{label}_locate_time_per_kmer_variance = {sd}");
        }
    }
}

fn bench(args: &Args) -> Result<()> {
    println!("loading dict...");
    let index = load(args)?;
    with_index!(&index, idx => bench_index(idx, args.bench_kmers));
    Ok(())
}
