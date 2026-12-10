#!/bin/bash
# job6: where does the independent warm-up stop paying? 200k, 300k, 400k haplotypes, 16 threads (and 8 for w=1 vs 0)
cd ~/project_temp/claude/tidygensel/within
BK=~/project_temp/claude/tidygensel/bench/gt/scale_500k.bk
O=times_desktop6.txt
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > $O
run() { # warm threads cpus n_ind
  r=$( { CORE_MAF=0.05 EHH_WARM=$1 OMP_NUM_THREADS=$2 OMP_PROC_BIND=close OMP_PLACES=cores /usr/bin/time -f "cpu=%U" taskset -c $3 ./bm_warm $BK a500k.pos ihs $2 - $4; } 2>&1 | grep -o 'scan=[0-9.]*\|cpu=.*' | tr '\n' ' ')
  echo "$4 $2 w$1 $r" >> $O; sleep 2
}
for n in 100000 150000 200000; do
  for w in 1 0 0 1 1 0; do run $w 16 0-15 $n; done
  for w in 1 0 0 1 1 0; do run $w 8 0-7 $n; done
done
echo "DONE $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $O
