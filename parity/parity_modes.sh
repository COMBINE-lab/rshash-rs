#!/usr/bin/env bash
# Parity of the totals reported by the modes parity.sh does not cover: locate
# (with and without the k-mer/shape threshold -t), lookup --first and
# --no-last-level. Compares the report lines of the C++ binary (upstream >=
# dadafb0) and of the Rust port.
#
# usage: CPP_BUILD=parity/work/cpp-build-dadafb0 parity/parity_modes.sh [text.fa] [reads.fq]
set -uo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
work="$here/work"
text="${1:-$work/data/ecoli_chunks.fa}"
reads="${2:-$work/data/reads.fq}"
R="$here/../target/release/rshash"
C="${CPP_BUILD:-$work/cpp-build-dadafb0}/rshash"
mkdir -p "$work/runs"
if [ -f /usr/share/Modules/init/bash ]; then
    source /usr/share/Modules/init/bash && module load gcc/14.2.0 >/dev/null 2>&1 || true
fi
pal35=24696061933   # symmetric shape, 35-base window
non36=57982058477   # non-palindromic shape, 36-base window
non35=28991029229   # non-palindromic shape with the same run as pal35 (-t needs equal runs)

# name | query command and options | build options (Rust spelling)
configs=(
  "loc_k31_l1|locate|-k 31 --level 1 --m1 15 --loc"
  "loc_k31_l2|locate|-k 31 --level 2 --m1 15 --m2 17 --t1 4 --t2 8 --loc"
  "loc_k31_l2_ef|locate|-k 31 --level 2 --m1 15 --m2 17 --t1 4 --t2 8 --loc --ht"
  "loc_k21_t4|locate|-k 21 --level 1 --m1 11 --t1 16 --loc -t 4"
  "loc_k21_l2_t3|locate|-k 21 --level 2 --m1 9 --m2 11 --t1 4 --t2 8 --loc -t 3"
  "loc_k21_l2_t3_ef|locate|-k 21 --level 2 --m1 9 --m2 11 --t1 4 --t2 8 --loc -t 3 --ht"
  "loc_pal35|locate|--shapes $pal35 --level 1 --m1 15 --t1 4 --loc"
  "loc_pal35_t3|locate|--shapes $pal35 --level 1 --m1 15 --t1 4 --loc -t 3"
  "loc_non36|locate|--shapes $non36 --level 1 --m1 15 --t1 4 --loc"
  "loc_non36_t3|locate|--shapes $non36 --level 2 --m1 15 --m2 17 --t1 4 --t2 8 --loc -t 3"
  "loc_two_t3|locate|--shapes $pal35 $non35 --level 1 --m1 15 --t1 4 --loc -t 3"
  "loc_two_t3_ef|locate|--shapes $pal35 $non35 --level 1 --m1 15 --t1 4 --loc -t 3 --ht"
  "loc_two|locate|--shapes $pal35 $non36 --level 1 --m1 15 --t1 4 --loc"
  "first_k31|lookup --first|-k 31 --level 1"
  "first_non36|lookup --first|--shapes $non36 --level 1 --m1 16"
  "nolast_k31|lookup|-k 31 --level 2 --m1 16 --m2 19 --t1 4 --t2 8 --no-last-level"
  "nolast_k21_loc|locate|-k 21 --level 1 --m1 11 --t1 4 --loc --no-last-level"
  "nolast_non36|lookup|--shapes $non36 --level 1 --m1 15 --t1 4 --no-last-level"
  "nolast_two|lookup|--shapes $pal35 $non36 --level 1 --m1 15 --t1 4 --no-last-level"
)

cpp_opts() {   # one --shape per value
  local out="" in_shapes=0 w
  for w in $1; do
    if [ "$w" = "--shapes" ]; then in_shapes=1
    elif [ "$in_shapes" = 1 ] && [[ "$w" != -* ]]; then out+=" --shape $w"
    else in_shapes=0; out+=" $w"; fi
  done
  echo "$out"
}
field() { sed -n "s/^$1 = \([0-9]*\).*/\1/p" "$2" | head -1; }

status=0
printf "%-18s %-16s %12s %12s %14s %14s %10s %10s\n" config query cpp_kmers rust_kmers cpp_positive rust_positive cpp_extra rust_extra
for c in "${configs[@]}"; do
  IFS='|' read -r name query opts <<< "$c"
  run="$work/runs/modes_$name"
  # shellcheck disable=SC2086
  "$C" build -i "$text" -d "$run.cpp.idx" $(cpp_opts "$opts") > "$run.cpp.build.log" 2>&1 || { echo "$name: C++ build failed"; status=1; continue; }
  # shellcheck disable=SC2086
  "$R" build -i "$text" -d "$run.rs.idx" $opts > "$run.rs.build.log" 2>&1 || { echo "$name: Rust build failed"; status=1; continue; }
  # shellcheck disable=SC2086
  "$C" $query -d "$run.cpp.idx" -q "$reads" > "$run.cpp.log" 2>&1 || { echo "$name: C++ query failed"; status=1; continue; }
  # shellcheck disable=SC2086
  "$R" $query -d "$run.rs.idx" -q "$reads" > "$run.rs.log" 2>&1 || { echo "$name: Rust query failed"; status=1; continue; }
  # extra: positions for locate, found queries for lookup
  if [[ "$query" == locate* ]]; then extra=num_positions; else extra=num_found_queries; fi
  ck=$(field num_kmers "$run.cpp.log"); rk=$(field num_kmers "$run.rs.log")
  cp=$(field num_positive_kmers "$run.cpp.log"); rp=$(field num_positive_kmers "$run.rs.log")
  ce=$(field $extra "$run.cpp.log"); re=$(field $extra "$run.rs.log")
  printf "%-18s %-16s %12s %12s %14s %14s %10s %10s" "$name" "$query" "$ck" "$rk" "$cp" "$rp" "$ce" "$re"
  if [ "$ck" = "$rk" ] && [ "$cp" = "$rp" ] && [ "$ce" = "$re" ] && [ -n "$cp" ]; then echo "  ok"; else echo "  MISMATCH"; status=1; fi
done
exit $status
