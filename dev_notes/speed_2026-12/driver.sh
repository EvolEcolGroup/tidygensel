#!/bin/bash
# Timing and profiling of gensel and tidygensel versions on manica01
# (2026-12-09): where does the time go after gensel PR #3 and tidygensel #12?
# Phases leave markers in $P/done/, so a rerun continues where it stopped.
set -u
P=${P:-$HOME/project_temp/claude/tidygensel/perf1209}
B=${B:-$HOME/project_temp/claude/tidygensel/bench}
F=$B/filtered
OUT=$P/out
mkdir -p "$OUT" "$P/done" "$P/perf" "$P/rtmp"
export TMPDIR=$P/rtmp
STATUS=$P/status.md
TIMES=$P/times.tsv
REPS=${REPS:-3}
[ -s "$TIMES" ] || printf 'phase\tversion\tdataset\tstat\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tload_s\tscan_s\tload1\n' > "$TIMES"

log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
cpus_of() { if [ "$1" -gt 1 ]; then echo "0-$(($1 - 1))"; else echo 2; fi; }
load1() { cut -d' ' -f1 /proc/loadavg; }

gensel_args() { # dataset stat threads outbase
  local ds=$1 st=$2 th=$3 ob=$4
  case $st in
    xpehh | xpnsl)
      echo --vcf "$F/$ds.CEU.vcf.gz" --vcf-ref "$F/$ds.CHB.vcf.gz" ;;
    *) echo --vcf "$F/$ds.vcf.gz" --maf 0.05 ;;
  esac
  case $st in
    nsl) echo --max-extend 100 ;;
    xpnsl) echo --cutoff 0.05 --max-extend 100 ;;
    *) echo --map "$F/$ds.gensel.map" --cutoff 0.05 --max-extend 1000000 ;;
  esac
  echo --gap-scale 20000 --max-gap 200000 --threads "$th" --out "$ob"
}

# run_gensel <phase> <version> <dataset> <stat> <threads> <rep> [perf]
run_gensel() {
  local ph=$1 v=$2 ds=$3 st=$4 th=$5 rep=$6 prof=${7:-}
  local ob=$OUT/gs.$v.$ds.$st.t$th l0
  local -a args
  read -r -d '' -a args < <(gensel_args "$ds" "$st" "$th" "$ob")
  l0=$(load1)
  local -a pre=()
  if [ -n "$prof" ]; then
    pre=(perf record -F 999 -o "$P/perf/$prof.data" --)
  fi
  OMP_NUM_THREADS=$th OMP_PROC_BIND=close OMP_PLACES=cores \
    /usr/bin/time -f '%e %U %S %M' -o "$OUT/time.tmp" \
    taskset -c "$(cpus_of "$th")" "${pre[@]}" "$P/build_$v/gensel" "$st" "${args[@]}" \
    > "$OUT/gs.stdout" 2>&1 || { log "FAILED gensel $v $ds $st t$th"; tail -3 "$OUT/gs.stdout" >> "$STATUS"; return 1; }
  local scan total
  scan=$(awk '/^\[gensel\] chromosome / { v = $NF; s = $(NF - 1); sub(/^\(/, "", s); if (v == "s)") t += s } END { printf "%.3f", t + 0 }' "$OUT/gs.stdout")
  total=$(awk '/^finished: / { v = $(NF - 1); sub(/^\(/, "", v); t = v } END { print t + 0 }' "$ob.$st.log")
  read -r w u s m < "$OUT/time.tmp"
  [ -n "$prof" ] && return 0
  printf '%s\tgensel_%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ph" "$v" "$ds" "$st" "$th" "$rep" \
    "$w" "$u" "$s" "$m" "$(awk -v t="$total" -v s="$scan" 'BEGIN { printf "%.3f", t - s }')" "$scan" "$l0" >> "$TIMES"
}

# run_tg <phase> <lib ref> <dataset> <stat> <threads> <rep> [perf]
run_tg() {
  local ph=$1 v=$2 ds=$3 st=$4 th=$5 rep=$6 prof=${7:-} l0
  l0=$(load1)
  local -a pre=()
  if [ -n "$prof" ]; then
    pre=(perf record -F 999 -o "$P/perf/$prof.data" --)
  fi
  OMP_NUM_THREADS=$th OMP_PROC_BIND=close OMP_PLACES=cores \
    /usr/bin/time -f '%e %U %S %M' -o "$OUT/time.tmp" \
    taskset -c "$(cpus_of "$th")" "${pre[@]}" Rscript "$P/tg_scan.R" "$P/rlib_$v" "$B/gt/$ds.gt" "$st" "$th" \
    "$OUT/tg.$v.$ds.$st.t$th.rds" > "$OUT/tg.stdout" 2>&1 || { log "FAILED tg $v $ds $st t$th"; tail -3 "$OUT/tg.stdout" >> "$STATUS"; return 1; }
  [ -n "$prof" ] && return 0
  local r
  r=$(grep '^RESULT' "$OUT/tg.stdout")
  read -r w u s m < "$OUT/time.tmp"
  printf '%s\ttidygensel_%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$ph" "$v" "$ds" "$st" "$th" "$rep" \
    "$w" "$u" "$s" "$m" "$(echo "$r" | cut -f2)" "$(echo "$r" | cut -f3)" "$l0" >> "$TIMES"
}

# run_build <phase> <dataset> <threads> <rep> [perf]
run_build() {
  local ph=$1 ds=$2 th=$3 rep=$4 prof=${5:-} l0
  l0=$(load1)
  rm -f "$P/rtmp/gtb."*
  local -a pre=()
  if [ -n "$prof" ]; then
    pre=(perf record -F 999 -o "$P/perf/$prof.data" --)
  fi
  OMP_NUM_THREADS=$th OMP_PROC_BIND=close OMP_PLACES=cores \
    /usr/bin/time -f '%e %U %S %M' -o "$OUT/time.tmp" \
    taskset -c "$(cpus_of "$th")" "${pre[@]}" Rscript "$P/tpg_build.R" "$F/$ds.vcf.gz" "$P/rtmp/gtb" "$th" \
    > "$OUT/tpg.stdout" 2>&1 || { log "FAILED build $ds t$th"; tail -3 "$OUT/tpg.stdout" >> "$STATUS"; return 1; }
  rm -f "$P/rtmp/gtb."*
  [ -n "$prof" ] && return 0
  local r
  r=$(grep '^RESULT' "$OUT/tpg.stdout")
  read -r w u s m < "$OUT/time.tmp"
  printf '%s\ttidypopgen\t%s\tgen_tibble\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\t%s\n' "$ph" "$ds" "$th" "$rep" \
    "$w" "$u" "$s" "$m" "$(echo "$r" | cut -f2)" "$l0" >> "$TIMES"
}

phase() { # phase <name> <function>
  if [ -e "$P/done/$1" ]; then return 0; fi
  log "start $1"
  "$2" && touch "$P/done/$1"
  log "end $1"
}

# balanced order of versions: A B C, C B A, A B C ...
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }

p_gensel_chr19() {
  for rep in $(seq 1 "$REPS"); do
    for th in 1 8; do
      for v in $(order "$rep" "gs_old gs_new gs_newcore"); do
        run_gensel gensel_chr19 "$v" chr19 ihs "$th" "$rep"; sleep 5
      done
    done
  done
}
p_gensel_xp() {
  for rep in $(seq 1 "$REPS"); do
    for th in 1 8; do
      for v in $(order "$rep" "gs_old gs_new gs_newcore"); do
        run_gensel gensel_xp "$v" xp_chr1 xpehh "$th" "$rep"; sleep 5
      done
    done
  done
}
p_gensel_500k() {
  for rep in 1 2; do
    for v in $(order "$rep" "gs_new gs_newcore"); do
      run_gensel gensel_500k "$v" scale_500k ihs 8 "$rep"; sleep 5
    done
  done
}
p_build_chr19() {
  for rep in 1 2; do
    for th in 1 8; do
      run_build build_chr19 chr19 "$th" "$rep"; sleep 5
    done
  done
}
p_tg_chr19() {
  for rep in $(seq 1 "$REPS"); do
    for th in 1 8; do
      for v in $(order "$rep" "28a1c79 a510a95"); do
        run_tg tg_chr19 "$v" chr19 ihs "$th" "$rep"; sleep 5
      done
    done
  done
}
p_tg_xp() {
  for rep in $(seq 1 "$REPS"); do
    for th in 1 8; do
      for v in $(order "$rep" "28a1c79 a510a95"); do
        run_tg tg_xp "$v" xp_chr1 xpehh "$th" "$rep"; sleep 5
      done
    done
  done
}
p_perf() {
  run_gensel perf gs_newcore chr19 ihs 1 1 gs_chr19_t1
  run_gensel perf gs_newcore chr19 ihs 8 1 gs_chr19_t8
  run_build perf chr19 1 1 tpg_chr19_t1
  run_build perf chr19 8 1 tpg_chr19_t8
  run_tg perf a510a95 chr19 ihs 1 1 tg_chr19_t1
  run_tg perf a510a95 chr19 ihs 8 1 tg_chr19_t8
  for f in "$P"/perf/*.data; do
    perf report -i "$f" --no-children --sort dso,symbol --percent-limit 0.5 --stdio 2> /dev/null \
      | grep -v '^#' | grep -v '^$' | head -45 > "${f%.data}.txt"
  done
}

{
  echo "# perf1209 on $(hostname), $(date -u)"
  echo "versions: gs_old = gensel 579ccd4 + core 28a1c79; gs_new = gensel e8d9147 + core 28a1c79;"
  echo "gs_newcore = gensel e8d9147 + core a510a95 (#12); tidygensel 28a1c79 (main) and a510a95 (#12)"
} >> "$STATUS"
phase gensel_chr19 p_gensel_chr19
phase gensel_xp p_gensel_xp
phase build_chr19 p_build_chr19
phase tg_chr19 p_tg_chr19
phase tg_xp p_tg_xp
phase gensel_500k p_gensel_500k
phase perf p_perf
log "ALL DONE"
echo DONE > "$P/DONE"
