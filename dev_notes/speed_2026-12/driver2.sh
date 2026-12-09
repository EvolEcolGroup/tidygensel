#!/bin/bash
# gensel main (8b35199) vs perf/reader on manica01, full chromosomes
set -u
P=$HOME/project_temp/claude/tidygensel/perf1209
export P
source <(sed -n '/^B=/,/^# run_tg/p' $P/driver.sh | sed '/^# run_tg/d')
TIMES=$P/times2.tsv
STATUS=$P/status2.md
[ -s "$TIMES" ] || printf 'phase\tversion\tdataset\tstat\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tload_s\tscan_s\tload1\n' > "$TIMES"
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }
log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
V="${VERSIONS:-gs_main gs_reader}"
for rep in 1 2 3; do
  for th in 1 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel chr19 "$v" chr19 ihs "$th" "$rep"; sleep 3; done
  done
  for th in 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel xp "$v" xp_chr1 xpehh "$th" "$rep"; sleep 3; done
  done
done
log "start 500k"
for rep in 1 2; do
  for th in 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel s500k "$v" scale_500k ihs "$th" "$rep"; sleep 3; done
  done
done
for th in 8 16; do run_gensel perf gs_reader chr19 ihs $th 1 gsr_chr19_t$th; done
run_gensel perf gs_reader scale_500k ihs 16 1 gsr_500k_t16
for f in "$P"/perf/gsr_*.data; do
  perf report -i "$f" --no-children --sort dso,symbol --percent-limit 0.5 --stdio 2> /dev/null \
    | grep -v '^#' | grep -v '^$' | head -45 > "${f%.data}.txt"
done
log "ALL DONE"
echo DONE > $P/DONE2
