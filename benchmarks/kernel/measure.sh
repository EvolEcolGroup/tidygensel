#!/bin/bash
# perf stat of the kernel alone (the driver), one line per captured scan.
#
# usage: benchmarks/kernel/measure.sh <driver> <reps> <args.bin...>
#
# Counts user-space instructions, cycles and branch misses at 1 thread,
# averaged over <reps> runs, and prints the load average at the start, since
# the machine may be shared. On CPUs affected by the JCC erratum, compare
# instructions as well as cycles (dev_notes/implementation.md, section 3.1).
drv=$1; r=$2; shift 2
[ -x "$drv" ] && [ $# -gt 0 ] || { echo "usage: $0 <driver> <reps> <args.bin...>"; exit 2; }
for a in "$@"; do
  la=$(cut -d' ' -f1 /proc/loadavg)
  perf stat -x, -e instructions:u,cycles:u,branch-misses:u,task-clock -r "$r" -- \
    env QUIET=1 "$drv" "$a" 1 1 2>&1 > /dev/null |
    awk -F, -v n="$(basename "$drv")" -v s="$(basename "$a" .bin)" -v la="$la" '
      /instructions/ {i=$1} /cycles/ {c=$1} /branch-misses/ {b=$1} /task-clock/ {t=$1}
      END {printf "%-12s %-10s instr %7.3f G  cycles %7.3f G  brmiss %7.2f M  cpu %6.3f s  load %s\n",
                  n, s, i/1e9, c/1e9, b/1e6, t/1e3, la}'
done
