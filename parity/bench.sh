#!/usr/bin/env bash
# Performance comparison of the C++ binary (upstream >= dadafb0) and the Rust
# port: build time and peak memory, index size, and the median query time of
# REPS runs, single-threaded on one pinned core.
#
# usage: CPP_BUILD=parity/work/cpp-build-dadafb0 parity/bench.sh [ecoli|celegans|all] [config name regex]
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$here/work"
R="${RUST_BIN:-$here/../target/release/rshash}"
C="${CPP_BUILD:-$work/cpp-build-dadafb0}/rshash"
REPS="${REPS:-7}"
CORE="${CORE:-8}"
which="${1:-all}"
filter="${2:-.}"
out="$work/bench"
mkdir -p "$out"
if [ -f /usr/share/Modules/init/bash ]; then
    source /usr/share/Modules/init/bash && module load gcc/14.2.0 >/dev/null 2>&1 || true
fi
pal35=24696061933   # symmetric shape, 35-base window
non36=57982058477   # non-palindromic shape, 36-base window
w31=1610612733      # 31-base window (wildcards at 1 and 29); upstream needs the extension fix (DEVIATIONS D14)

# dataset | name | query | build options (Rust spelling) | extra build options (both binaries)
configs=(
  "ecoli|k31_l1|lookup|-k 31 --level 1|"
  "ecoli|k31_l3|lookup|-k 31 --level 3 --m1 15 --m2 17 --m3 20 --t1 2 --t2 2 --t3 4|"
  "ecoli|k21_loc|lookup|-k 21 --level 1 --m1 11 --t1 16 --loc|"
  "ecoli|pal35|lookup|--shapes $pal35 --level 1 --m1 16|"
  "ecoli|non36|lookup|--shapes $non36 --level 1 --m1 16|"
  "ecoli|two_shapes|lookup|--shapes $pal35 $non36 --level 1 --m1 16|"
  "ecoli|w31|lookup|--shapes $w31 --level 1 --m1 16|"
  "ecoli|k31_loc|locate|-k 31 --level 1 --loc|"
  "ecoli|w31_loc|locate|--shapes $w31 --level 1 --m1 16 --loc|"
  "ecoli|pal35_loc|locate|--shapes $pal35 --level 1 --m1 16 --loc|"
  "ecoli|two_shapes_loc|locate|--shapes $pal35 $non36 --level 1 --m1 16 --loc|"
  "ecoli|two_shapes_loc_nocore|locate|--shapes $pal35 $non36 --level 1 --m1 16 --loc|--core-limit 0"
  "celegans|k31|lookup|-k 31|"
  "celegans|k31_loc|locate|-k 31 --loc|"
  "celegans|pal35|lookup|--shapes $pal35|"
  "celegans|pal35_loc|locate|--shapes $pal35 --loc|"
  "celegans|pal35_loc_nocore|locate|--shapes $pal35 --loc|--core-limit 0"
  "celegans|w31|lookup|--shapes $w31|"
  "celegans|w31_loc|locate|--shapes $w31 --loc|"
  "celegans|two_shapes|lookup|--shapes $pal35 $non36|"
  "celegans|two_shapes_loc|locate|--shapes $pal35 $non36 --loc|"
  "celegans|two_shapes_loc_nocore|locate|--shapes $pal35 $non36 --loc|--core-limit 0"
)

cpp_opts() {   # one --shape per value
  local o="" in_shapes=0 w
  for w in $1; do
    if [ "$w" = "--shapes" ]; then in_shapes=1
    elif [ "$in_shapes" = 1 ] && [[ "$w" != -* ]]; then o+=" --shape $w"
    else in_shapes=0; o+=" $w"; fi
  done
  echo "$o"
}
median() { sort -g | awk '{a[NR]=$1} END {if (NR) print a[int((NR+1)/2)]; else print "-"}'; }
field() { sed -n "s/^$1 = \([0-9.e+-]*\).*/\1/p" "$2" | head -1; }

printf "%-9s %-22s %-7s | %8s %8s | %9s %9s | %8s %8s | %7s %7s | %s\n" \
  data config query cpp_ns rust_ns cpp_bits rust_bits cpp_bld_s rs_bld_s cpp_MB rust_MB check
for c in "${configs[@]}"; do
  IFS='|' read -r data name query opts cppextra <<< "$c"
  [ "$which" = all ] || [ "$which" = "$data" ] || continue
  [[ "$name" =~ $filter ]] || continue
  if [ "$data" = ecoli ]; then text="$work/data/ecoli_chunks.fa"; reads="$work/data/reads.fq"
  else text="$work/data/celegans.fa"; reads="$work/data/celegans_reads.fq"; fi
  run="$out/${data}_$name"
  # shellcheck disable=SC2086
  /usr/bin/time -f "%e %M" -o "$run.cpp.time" taskset -c "$CORE" "$C" build -i "$text" -d "$run.cpp.idx" $(cpp_opts "$opts") $cppextra > "$run.cpp.build.log" 2>&1 \
    || { echo "$data $name: C++ build failed"; continue; }
  # shellcheck disable=SC2086
  /usr/bin/time -f "%e %M" -o "$run.rs.time" taskset -c "$CORE" "$R" build -i "$text" -d "$run.rs.idx" $opts $cppextra > "$run.rs.build.log" 2>&1 \
    || { echo "$data $name: Rust build failed"; continue; }
  : > "$run.cpp.ns"; : > "$run.rs.ns"
  for _ in $(seq "$REPS"); do
    taskset -c "$CORE" "$C" "$query" -d "$run.cpp.idx" -q "$reads" > "$run.cpp.log" 2>&1 && field time_per_kmer "$run.cpp.log" >> "$run.cpp.ns"
    taskset -c "$CORE" "$R" "$query" -d "$run.rs.idx" -q "$reads" > "$run.rs.log" 2>&1 && field time_per_kmer "$run.rs.log" >> "$run.rs.ns"
  done
  # same answers?
  if [ "$query" = locate ]; then extra=num_positions; else extra=extensions; fi
  a="$(field num_kmers "$run.cpp.log")/$(field num_positive_kmers "$run.cpp.log")/$(field $extra "$run.cpp.log")"
  b="$(field num_kmers "$run.rs.log")/$(field num_positive_kmers "$run.rs.log")/$(field $extra "$run.rs.log")"
  [ "$a" = "$b" ] && check="same ($a)" || check="DIFFERENT cpp=$a rust=$b"
  cbits=$(sed -n 's/^total: //p' "$run.cpp.build.log" | tail -1)
  rbits=$(sed -n 's/^total: //p' "$run.rs.build.log" | tail -1)
  read -r cs cm < "$run.cpp.time"; read -r rs rm < "$run.rs.time"
  printf "%-9s %-22s %-7s | %8.1f %8.1f | %9.2f %9.2f | %8s %8s | %7d %7d | %s\n" \
    "$data" "$name" "$query" "$(median < "$run.cpp.ns")" "$(median < "$run.rs.ns")" "$cbits" "$rbits" "$cs" "$rs" "$((cm / 1024))" "$((rm / 1024))" "$check"
  rm -f "$run.cpp.idx" "$run.rs.idx"
done
