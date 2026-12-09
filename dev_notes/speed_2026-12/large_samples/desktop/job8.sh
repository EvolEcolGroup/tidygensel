#!/bin/bash
cd ~/project_temp/claude/tidygensel/within
O=times_desktop8.txt
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > $O
for rep in 1 2; do for t in 2 4 6 8; do
  r=$(OMP_NUM_THREADS=$t OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-$((t-1)) ./bk_37eed5d s500k.bin s500k.pos ihs $t - | grep -o 'scan=[0-9.]*')
  echo "sim500k $t $r" >> $O; sleep 2
done; done
V=~/project_temp/claude/tidygensel/bench/filtered/chr1.vcf.gz
L=~/project_temp/claude/tidygensel/rlib_retime
mkdir -p gt4
perf record -o gt.data -g -q Rscript -e ".libPaths(c('$L', .libPaths())); suppressMessages(library(tidypopgen)); g <- gen_tibble('$V', parser='cpp', phased=TRUE, backingfile='gt4/chr1', quiet=TRUE)" > perf_gt.log 2>&1
rm -rf gt4
perf report -i gt.data --no-children --sort comm,dso 2>/dev/null | grep -v "^#" | grep -v "^$" | head -25 > perf_gt_dso.txt
perf report -i gt.data --no-children --sort tid,symbol 2>/dev/null | grep -v "^#" | grep -v "^$" | grep -v "^ *[|-]" | grep "%" | head -60 | cut -c1-200 > perf_gt_sym.txt
echo "DONE $(date)" >> $O
