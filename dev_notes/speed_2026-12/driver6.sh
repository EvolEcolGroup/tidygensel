#!/bin/bash
# manica01: tidypopgen gen_tibble(chr19) dev vs perf/vcf-reader (agent A)
set -u
P=$HOME/project_temp/claude/tidygensel/perf1209
A=$HOME/project_temp/claude/tidygensel/vcfA
F=$HOME/project_temp/claude/tidygensel/bench/filtered
STATUS=$P/status6.md
OUTF=$P/tpg6.txt
log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }
cpus_of() { if [ "$1" -gt 1 ]; then echo "0-$(($1 - 1))"; else echo 2; fi; }
log "start builds"
git -C ~/git/tidypopgen fetch -q origin
rm -rf $A; mkdir -p $A/src_dev $A/src_pr $A/lib_dev $A/lib_pr $A/rtmp
git -C ~/git/tidypopgen archive origin/dev | tar -x -C $A/src_dev
git -C ~/git/tidypopgen archive 27707bed | tar -x -C $A/src_pr
echo "dev = $(git -C ~/git/tidypopgen rev-parse --short origin/dev), pr = 27707bed" >> $STATUS
for v in dev pr; do
  MAKEFLAGS=-j8 TMPDIR=$A/rtmp taskset -c 8-23 R CMD INSTALL --no-test-load --library=$A/lib_$v $A/src_$v > $A/install_$v.log 2>&1 || log "FAILED install $v"
done
log "end builds"
sleep 20
run_tpg() { # version threads rep phased
  local cpus; cpus=$(cpus_of "$2")
  local l0; l0=$(cut -d' ' -f1 /proc/loadavg)
  local r
  r=$(OMP_NUM_THREADS=$2 TMPDIR=$A/rtmp taskset -c "$cpus" Rscript -e "
    suppressMessages(library(tidypopgen, lib.loc = '$A/lib_$1'))
    bk <- tempfile(tmpdir = '$A/rtmp')
    t <- system.time(x <- gen_tibble('$F/chr19.vcf.gz', phased = $4, n_cores = $2, backingfile = bk, quiet = TRUE))
    cat(sprintf('elapsed=%.2f user=%.2f sys=%.2f n=%d', t[['elapsed']], t[['user.self']] + t[['user.child']], t[['sys.self']] + t[['sys.child']], nrow(x)))
    unlink(paste0(bk, c('.bk', '.rds', '.gt')))" 2>&1 | tail -1)
  echo "v=$1 threads=$2 rep=$3 phased=$4 load1=$l0 $r" >> $OUTF
  rm -rf $A/rtmp/*
}
log "start timing"
for th in 1 8 16; do
  for rep in 1 2 3; do
    for v in $(order "$rep" "dev pr"); do run_tpg "$v" "$th" "$rep" TRUE; sleep 3; done
  done
done
for rep in 1 2; do
  for v in $(order "$rep" "dev pr"); do run_tpg "$v" 8 "$rep" FALSE; sleep 3; done
done
log "ALL DONE"
rm -rf $A/rtmp/*
echo DONE > $P/DONE6
