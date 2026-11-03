#!/bin/bash
# Time selscan on the .hap/.map files written by make_data.R.
#
# Usage: bash benchmarks/bench_selscan.sh <selscan binary> <stem> <out_dir> \
#          [threads="1 4"] [stats="ihs nsl xpehh xpnsl ihh12"]
# where <stem> is e.g. <data_dir>/L.chr1 (files <stem>.a.hap, <stem>.b.hap,
# <stem>.map). iHS, nSL and iHH12 use population a; XP statistics compare a
# with b.
# selscan's default parameters are used. Prints one line per run: statistic,
# threads, wall time (s), peak memory (KB), load average before the run.
set -e
SS=$1
STEM=$2
OUT=$3
THREADS=${4:-"1 4"}
STATS=${5:-"ihs nsl xpehh xpnsl ihh12"}
mkdir -p "$OUT"
base=$(basename "$STEM")
for st in $STATS; do
  case $st in
    ihs|nsl|ihh12) inp=(--hap "$STEM.a.hap" --map "$STEM.map") ;;
    xpehh|xpnsl) inp=(--hap "$STEM.a.hap" --ref "$STEM.b.hap" --map "$STEM.map") ;;
    *) echo "unknown statistic $st"; exit 1 ;;
  esac
  for th in $THREADS; do
    load=$(cut -d' ' -f1 /proc/loadavg)
    /usr/bin/time -f "%e %M" -o "$OUT/time.txt" \
      "$SS" --$st "${inp[@]}" --threads "$th" --out "$OUT/$base.$st.t$th" \
      > "$OUT/$base.$st.t$th.stdout" 2>&1
    read -r wall mem < "$OUT/time.txt"
    echo "$base $st threads=$th wall=${wall}s maxrss=${mem}KB load=$load"
  done
done
