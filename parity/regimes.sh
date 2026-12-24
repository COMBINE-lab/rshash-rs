#!/usr/bin/env bash
# Locate against the C++ program, one kind of work at a time.
#
# The time of a query is the sum over the kinds of work (windows, minimiser lookups, buckets, core lists, tables) of
# amount x cost. A run on a genome only checks the sum, for the mix of that genome: a kind of work that is slower than
# in C++ stays hidden until some other data set has more of it. Here every cell is dominated by one kind; EVERY cell
# must have the counts of C++ and at most MAX times its time. Run this, not only genomes, after changes to the search.
#
#   parity/regimes.sh [out]        CPP=<C++ rshash> RS=<rshash> WORK=<dir, ~25 GB> MAX=1.05 JOBS=40
#
# Texts and indexes are kept in WORK. Timed runs: 8 streams, one per L3 cache (cores 1, 9, ...); both programs alternate
# in a cell; medians of 5. A cell above MAX is measured once more on its own core with 11 runs before it counts.
set -u
here=$(cd "$(dirname "$0")" && pwd)
export here CPP=${CPP:-$here/work/cpp-build-patched/rshash} RS=${RS:-$here/../target/release/rshash} WORK=${WORK:-$here/work/regimes} MAX=${MAX:-1.05}

args() { # config, text -> A (C++) and B (Rust)
  local big=${2%%.*} p
  case $1 in
    k31) A="-k 31 --level 1 --m1 17 --t1 128"; B=$A; return;;
    s1) A="--shape 549754826455";;
    s4) A="--shape 536149491687 --shape 509952393215 --shape 549754925919 --shape 463856438135";;
  esac
  p="--level 2 --m1 13 --m2 15 --t1 64 --t2 128"; [ "$big" = big ] && p="--level 2 --m1 15 --m2 17 --t1 64 --t2 128"
  B="${A//--shape /--shapes } $p"; A="$A $p"
}
build() { # program, text, config
  cd "$WORK"; args $3 $2; local i=$2.$3
  if [ $1 = cpp ]; then [ -s $i.cpp ] || { "$CPP" build -i $2.fa -d $i.cpp~ $A --loc >$i.cpp.log 2>&1 && mv $i.cpp~ $i.cpp; }
  else [ -s $i.rs ] || { "$RS" build -i $2.fa -d $i.rs~ $B --loc >$i.rs.log 2>&1 && mv $i.rs~ $i.rs; }; fi
}
val() { sed -n "s/^$1 = \([0-9.e+-]*\).*/\1/p" $2 | head -1; }
median() { sort -g | awk '{a[NR]=$1}END{print a[int((NR+1)/2)]}'; }
cell() { # core, runs, text, config, reads
  cd "$WORK"; local i=$3.$4 o=$3.$4.$5 s=same n
  [ -s $i.cpp ] && [ -s $i.rs ] || { echo "$4 $3 $5 0 0 9.99 0 NOINDEX"; return; }
  : >$o.ct; : >$o.rt
  for ((n = 0; n < $2; n++)); do
    taskset -c $1 "$CPP" locate -d $i.cpp -q $3.$5.fq >$o.co 2>&1; val time_per_kmer $o.co >>$o.ct
    taskset -c $1 "$RS" locate -d $i.rs -q $3.$5.fq >$o.ro 2>&1; val time_per_kmer $o.ro >>$o.rt
  done
  for n in num_kmers num_positive_kmers num_positions; do [ -n "$(val $n $o.co)" ] && [ "$(val $n $o.co)" = "$(val $n $o.ro)" ] || s=DIFF; done
  awk -v x=$(median <$o.ct) -v y=$(median <$o.rt) -v p=$(val num_positions $o.co) -v w=$(val num_kmers $o.co) -v c="$4 $3 $5" -v s=$s \
    'BEGIN{printf "%s %.1f %.1f %.3f %.1f %s\n",c,x,y,y/x,p/w,s}'
}
stream() { # core; cells on stdin
  while read -r t c r; do
    l=$(cell $1 5 $t $c $r); [ "$(awk -v m=$MAX '{print ($6>m)}' <<<"$l")" = 1 ] && [[ $l != *NOINDEX ]] && l=$(cell $1 11 $t $c $r); echo "$l"
  done
}
export -f args build val median cell stream

mkdir -p "$WORK"; cd "$WORK"
T="big.1.0"; for c in 1 8 40 100 400 1500 6000; do for d in 0 3 10; do [ $c = 1 ] && [ $d != 0 ] || T="$T g.$c.$d"; done; done
for t in $T; do [ -s $t.miss.fq ] || echo $t; done | xargs -r -P 16 -I{} bash -c 'IFS=. read a c d <<<{}; u=4; [ $a = big ] && u=600; python3 "$here/regimes_gen.py" {} $c $d $u'
for t in $T; do for c in k31 s1 s4; do echo cpp $t $c; echo rs $t $c; done; done | xargs -P ${JOBS:-40} -L 1 bash -c 'build "$@"' _
for t in $T; do for c in k31 s1 s4; do for r in hit err miss; do echo $t $c $r; done; done; done >cells
out=${1:-$WORK/regimes.out}; tmp=$(mktemp -d -p "$WORK")
for s in 0 1 2 3 4 5 6 7; do awk -v s=$s 'NR%8==s' cells | stream $((s * 8 + 1)) >$tmp/$s & done; wait
{ echo "config text(copies.divergence) reads cpp_ns rust_ns ratio hits/window counts"; cat $tmp/? | sort -k1,1 -k2,2V -k3,3; } | column -t >"$out"; rm -r "$tmp"
awk -v m=$MAX 'NR>1{n++; if($6>m||$8!="same"){b++; print} s+=log($6); if($6>w)w=$6} END{printf "%d cells, %d above %s or with other counts; geometric mean of the ratios %.3f, worst %.3f\n",n,b,m,exp(s/n),w; exit b>0}' "$out"
