#!/bin/bash
# job7: is it faster to use fewer threads when the chunks' state no longer fits the cache?
cd ~/project_temp/claude/tidygensel/within
BK=~/project_temp/claude/tidygensel/bench/gt/scale_500k.bk
O=times_desktop7.txt
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > $O
run() { # warm threads cpus n_ind
  r=$( { CORE_MAF=0.05 EHH_WARM=$1 OMP_NUM_THREADS=$2 OMP_PROC_BIND=close OMP_PLACES=cores /usr/bin/time -f "cpu=%U" taskset -c $3 ./bm_warm $BK a500k.pos ihs $2 - $4; } 2>&1 | grep -o 'scan=[0-9.]*\|cpu=.*' | tr '\n' ' ')
  echo "$4 $2 w$1 $r" >> $O; sleep 2
}
for rep in 1 2; do
for t in 2 3 4 5 6 7; do run 1 $t 0-$((t-1)) 250000; done
for t in 4 5 6 7; do run 1 $t 0-$((t-1)) 200000; done
for t in 6 7; do run 1 $t 0-$((t-1)) 150000; done
done
echo "DONE $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $O
