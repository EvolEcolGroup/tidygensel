#!/bin/bash
# Timing of gensel's reader fixes (branch perf/reader-serial) against dev:
# whole runs of `gensel ihs` with the genetic map on the benchmark's chr19 and
# chr1 (filtered VCFs and maps of the paper's benchmark), at 8 threads on the
# P-cores 0-7 and at 1 thread on core 2, in balanced rounds; then the phase
# timers (timer builds) of dev and of the branch at 8 threads. The read time
# is the whole run minus gensel's own scan time, as in the benchmark.
#
# Run detached on manica01 (nohup bash reader_job.sh > job.out 2>&1 &); it
# writes $P/DONE (with its exit code) at the end, and its results in
# $P/results/. Env: P (work dir), REPO (gensel clone, made if missing), F
# (filtered data), DATASETS, IDLE_LOAD, SKIP_IDLE_WAIT, ROUNDS8, ROUNDS1.
set -uo pipefail
P=${P:-$HOME/project_temp/claude/gensel}
REPO=${REPO:-$HOME/git/gensel_reader}
F=${F:-$HOME/project_temp/claude/tidygensel/bench/filtered}
DATASETS=${DATASETS:-"chr19 chr1"}
ROUNDS8=${ROUNDS8:-3}; ROUNDS1=${ROUNDS1:-2}
IDLE_LOAD=${IDLE_LOAD:-1.0}
JD=$(cd "$(dirname "$0")" && pwd)
declare -A REF=( [base]=c8d9ab6 [fix1]=06668a5 [fix2]=1e15188 [fix3]=c788228 )
RES=$P/results; mkdir -p "$RES" "$P/bin" "$P/out"
STATUS=$RES/status.md
say() { echo "- $(date '+%a %d %b %H:%M:%S'): $* (load $(cut -d' ' -f1-3 /proc/loadavg))" | tee -a "$STATUS"; }
finish() { local c=$?; say "job ended, exit code $c"; echo "$c" > "$P/DONE"; }
trap finish EXIT
rm -f "$P/DONE"
say "job started on $(hostname)"

# ---- builds (before any timing) -------------------------------------------
if [ ! -d "$REPO/.git" ]; then
  git clone -q --recurse-submodules https://github.com/EvolEcolGroup/gensel.git "$REPO" || exit 1
fi
git -C "$REPO" fetch -q origin || exit 1
build() { # build <ref> <name> [timers]
  local wt=$REPO
  git -C "$wt" checkout -q -f --detach "$1" && (cd "$wt" && git submodule update -q --init) || return 1
  [ "${3:-}" = timers ] && python3 "$JD/add_timers.py" "$wt" "$JD/prof.h" >/dev/null
  cmake -S "$wt" -B "$wt/build" -DCMAKE_BUILD_TYPE=Release -DGENSEL_BUILD_TESTS=OFF >/dev/null &&
    cmake --build "$wt/build" -j8 >/dev/null && cp "$wt/build/gensel" "$P/bin/gensel-$2" || return 1
  git -C "$wt" checkout -q -f . && rm -f "$wt/src/prof.h"
  echo "$2: $(git -C "$wt" rev-parse --short HEAD) $( [ "${3:-}" = timers ] && echo '(timers)')" >> "$RES/builds.txt"
}
: > "$RES/builds.txt"
for n in base fix1 fix2 fix3; do build "${REF[$n]}" "$n" || { say "build of $n failed"; exit 1; }; done
build "${REF[base]}" prof_base timers || { say "build of prof_base failed"; exit 1; }
build "${REF[fix3]}" prof_fix3 timers || { say "build of prof_fix3 failed"; exit 1; }
say "built: $(tr '\n' ';' < "$RES/builds.txt")"
{ echo "host: $(hostname)"; echo "date: $(date -Iseconds)"; lscpu | grep 'Model name'
  echo "kernel: $(uname -r)"; echo "gcc: $(g++ --version | head -1)"
  echo "gensel: $("$P/bin/gensel-base" --version)"; cat "$RES/builds.txt"; } > "$RES/machine_info.txt"

# ---- wait for an idle machine ----------------------------------------------
if [ "${SKIP_IDLE_WAIT:-0}" != 1 ]; then
  ok=0
  while [ $ok -lt 3 ]; do
    l=$(cut -d' ' -f1 /proc/loadavg)
    if awk -v l="$l" -v m="$IDLE_LOAD" 'BEGIN {exit !(l < m)}'; then ok=$((ok + 1)); else ok=0; fi
    [ $ok -lt 3 ] && sleep 60
  done
fi
say "machine idle: timing starts"

# ---- timings ---------------------------------------------------------------
for ds in $DATASETS; do
  vcf=$F/$ds.vcf.gz; map=$F/$ds.gensel.map
  if [ ! -s "$vcf" ] || [ ! -s "$map" ]; then say "skipped $ds: $vcf or $map missing"; continue; fi
  cat "$vcf" "$map" > /dev/null
  say "$ds: 8 threads (cores 0-7)"
  P=$P NAMES="base fix1 fix2 fix3" ROUNDS=$ROUNDS8 NT=8 CPUS=0-7 VCF=$vcf MAP=$map OUT=$P/out/$ds \
    bash "$JD/abbin.sh" > "$RES/ab_${ds}_t8.tsv"
  say "$ds: 1 thread (core 2)"
  P=$P NAMES="base fix3" ROUNDS=$ROUNDS1 NT=1 CPUS=2 VCF=$vcf MAP=$map OUT=$P/out/$ds \
    bash "$JD/abbin.sh" > "$RES/ab_${ds}_t1.tsv"
  say "$ds: phase timers, 8 threads"
  for r in 1 2; do
    for n in prof_base prof_fix3; do
      echo "== $ds $n round $r (load $(cut -d' ' -f1 /proc/loadavg))" >> "$RES/phases_${ds}_t8.txt"
      OMP_NUM_THREADS=8 OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-7 "$P/bin/gensel-$n" ihs \
        --vcf "$vcf" --map "$map" --threads 8 --out "$P/out/$ds.$n" --quiet 2>&1 | grep '^\[prof\]' >> "$RES/phases_${ds}_t8.txt"
      sleep 2
    done
  done
done
for f in "$RES"/ab_*.tsv; do [ -s "$f" ] && { echo "== $(basename "$f")"; Rscript "$JD/summ.R" "$f"; }; done > "$RES/summary.txt" 2>&1
rm -rf "$P/out"
say "timings done"
