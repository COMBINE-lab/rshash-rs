#!/usr/bin/env bash
# Parity harness: build the same index with the C++ reference and the Rust
# port, run streaming lookup of the same reads, and compare per-record hit
# counts (byte-identical TSV) plus the totals.
#
# usage: parity/parity.sh [text.fa] [reads.fq]
# Requires the C++ build (see parity/cpp/CMakeLists.txt) in parity/work/cpp-build
# and the data from parity/prepare_data.sh.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$here/work"
text="${1:-$work/data/ecoli_chunks.fa}"
reads="${2:-$work/data/reads.fq}"
R="$here/../target/release/rshash"
# CPP_BUILD selects the C++ build directory and CPP_SHAPES_FLAG the spelling of
# its shape option (upstream renamed --shapes to --shape after b273cea)
cppb="${CPP_BUILD:-$work/cpp-build}"
C="$cppb/rshash"
D="$cppb/rshash_dump"
T="$here/../target/release/rshash-tools"
mkdir -p "$work/runs"
if command -v module >/dev/null 2>&1 || [ -f /usr/share/Modules/init/bash ]; then
    source /usr/share/Modules/init/bash && module load gcc/14.2.0 >/dev/null 2>&1 || true
fi

# Configurations where the C++ implementation (upstream >= dadafb0) is expected
# to be correct: streaming lookup of contiguous k-mers (odd k) and of shapes
# whose aligned window is longer than 32 bases. Levels > 1 need frequent
# minimisers (C++ crashes on an empty level), hence low thresholds.
configs=(
  "k31_l1|-k 31 --level 1"
  "k31_l1_t8|-k 31 --level 1 --t1 8"
  "k31_l2_t4|-k 31 --level 2 --m1 16 --m2 19 --t1 4 --t2 8"
  "k31_l3_t2|-k 31 --level 3 --m1 15 --m2 17 --m3 20 --t1 2 --t2 2 --t3 4"
  "k25_l2_t3|-k 25 --level 2 --m1 13 --m2 15 --t1 3 --t2 3"
  "k21_l1_loc|-k 21 --level 1 --m1 11 --t1 16 --loc"
  # symmetric shape, window 35
  "pal35_l1|--shapes 24696061933 --level 1 --m1 16"
  "pal35_l2_t4|--shapes 24696061933 --level 2 --m1 15 --m2 18 --t1 4 --t2 8"
  "pal35_l1_ef|--shapes 24696061933 --level 1 --m1 16 --t1 4 --ht"
  # non-palindromic shape, window 36: forward and reverse placements differ
  "non36_l1|--shapes 57982058477 --level 1 --m1 16"
  "non36_l2_t4|--shapes 57982058477 --level 2 --m1 15 --m2 18 --t1 4 --t2 8"
  "non36_l1_ef|--shapes 57982058477 --level 1 --m1 16 --t1 4 --ht"
  # several shapes with different spans and runs: partial placements at the query ends
  "multi2_l1|--shapes 24696061933 57982058477 --level 1 --m1 16"
  "multi3_l2_t4|--shapes 24696061933 57982058477 268435455 --level 2 --m1 15 --m2 18 --t1 4 --t2 8"
  # symmetric shape with tied runs, window 24; no hit is extended with these parameters
  "shape15855_l1|--shapes 15855 --level 1 --m1 3 --t1 64"
  # expected to differ: windows of at most 32 bases, where upstream's hit
  # extension accepts false positives (windowshift = 2*(length-33) underflows)
  "xfail_shape5FFFFFFD|--shapes 1610612733 --level 1 --m1 16"
  "xfail_shape_nonpal|--shapes 268435445 --level 1 --m1 16"
)

# The C++ spelling of the options: with CPP_SHAPES_FLAG=--shape every shape
# value gets its own flag (upstream >= dadafb0 takes one value per --shape).
cpp_opts() {
  local flag="${CPP_SHAPES_FLAG:---shapes}" out="" in_shapes=0 w
  for w in $1; do
    if [ "$w" = "--shapes" ]; then
      in_shapes=1
      [ "$flag" = "--shapes" ] && out+=" --shapes"
    elif [ "$in_shapes" = 1 ] && [[ "$w" != -* ]]; then
      if [ "$flag" = "--shapes" ]; then out+=" $w"; else out+=" $flag $w"; fi
    else
      in_shapes=0
      out+=" $w"
    fi
  done
  echo "$out"
}

status=0
printf "%-22s %14s %14s %14s %8s %12s %12s\n" config oracle cpp_hits rust_hits records cpp_ext rust_ext
for c in "${configs[@]}"; do
  name="${c%%|*}"; opts="${c#*|}"
  run="$work/runs/$name"
  # shellcheck disable=SC2086
  "$C" build -i "$text" -d "$run.cpp.idx" $(cpp_opts "$opts") > "$run.cpp.build.log" 2>&1 || { echo "$name: C++ build failed"; status=1; continue; }
  # shellcheck disable=SC2086
  "$R" build -i "$text" -d "$run.rs.idx" $opts > "$run.rs.build.log" 2>&1
  "$D" "$run.cpp.idx" "$reads" 2> "$run.cpp.err" | grep -v "^loaded" > "$run.cpp.tsv"
  "$R" lookup -d "$run.rs.idx" -q "$reads" --dump "$run.rs.tsv" > "$run.rs.log"
  ch=$(awk '{s+=$4} END {print s}' "$run.cpp.tsv")
  rh=$(awk '{s+=$4} END {print s}' "$run.rs.tsv")
  ce=$(sed -n 's/.*extensions \([0-9]*\)/\1/p' "$run.cpp.err")
  re=$(sed -n 's/^extensions = //p' "$run.rs.log")
  # records whose number of windows or of positive windows differs
  diffs=$(paste "$run.cpp.tsv" "$run.rs.tsv" | awk '$3 != $7 || $4 != $8' | wc -l)
  # brute-force oracle with the same k-mer / shape semantics
  if [[ "$opts" == *--shapes* ]]; then
    shp=$(sed -E 's/.*--shapes ([0-9 ]+[0-9]).*/\1/' <<< "$opts")
    oracle=$("$T" hashtable -i "$text" -q "$reads" --shapes $shp --aligned | sed -n 's/^num_positive_kmers = \([0-9]*\).*/\1/p')
  else
    kk=$(sed -E 's/.*-k ([0-9]+).*/\1/' <<< "$opts")
    oracle=$("$T" hashtable -i "$text" -q "$reads" -k "$kk" | sed -n 's/^num_positive_kmers = \([0-9]*\).*/\1/p')
  fi
  [ "$oracle" = "$rh" ] || { echo "$name: Rust ($rh) != oracle ($oracle)"; status=1; }
  printf "%-22s %14s %14s %14s %8s %12s %12s" "$name" "$oracle" "$ch" "$rh" "$diffs" "$ce" "$re"
  if [[ "$name" == xfail_* ]]; then
    if [ "$diffs" -ne 0 ]; then echo "  differs (expected)"; else echo "  ok (expected to differ)"; fi
  elif [ "$diffs" -ne 0 ]; then echo "  MISMATCH"; status=1; else echo "  ok"; fi
done
exit $status
