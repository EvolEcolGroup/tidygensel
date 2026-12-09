#!/bin/bash
# job3: 1-thread bisect at 500k haplotypes; 100k haplotypes at 1 and 8 threads
cd ~/project_temp/claude/tidygensel/within
while ! grep -q DONE times_desktop2.txt 2>/dev/null; do sleep 10; done
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > times_desktop3.txt
run() { # stat threads cpus bin n_ind
  r=$(OMP_NUM_THREADS=$2 OMP_PROC_BIND=close OMP_PLACES=cores taskset -c $3 ./bk_$4 s500k.bin s500k.pos $1 $2 - $5 | grep -o 'scan=[0-9.]*' | cut -d= -f2)
  echo "$1 $2 $4 $5 $r" >> times_desktop3.txt; sleep 2
}
for b in 8e10003 c72d3db f2119d8 31cf8b7 8b8a8c5 7568be0 4cecec1 e584e72; do run ihs 1 2 $b 250000; done
for b in e584e72 4cecec1 7568be0 8b8a8c5 31cf8b7 f2119d8 c72d3db 8e10003; do run ihs 1 2 $b 250000; done
M="8e10003 e584e72 37eed5d"; MR="37eed5d e584e72 8e10003"
for n in 50000 10000; do for t in "1 2" "8 0-7"; do for s in ihs nsl; do
  for b in $M; do run $s $t $b $n; done; for b in $MR; do run $s $t $b $n; done; for b in $M; do run $s $t $b $n; done
done; done; done
echo "DONE $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> times_desktop3.txt
