#!/bin/bash
# job1: bisect of the 16-thread slowdown at 500k haplotypes, then 1/8/16 threads for the three versions
cd ~/project_temp/claude/tidygensel/within
bash build.sh src_nt bk_nt
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > times_desktop.txt
run() { # stat threads cpus bin
  r=$(OMP_NUM_THREADS=$2 OMP_PROC_BIND=close OMP_PLACES=cores taskset -c $3 ./bk_$4 s500k.bin s500k.pos $1 $2 out_$1_$4_$2.bin | grep -o 'scan=[0-9.]*' | cut -d= -f2)
  echo "$1 $2 $4 $r" >> times_desktop.txt; sleep 2
}
A="8e10003 c72d3db f2119d8 31cf8b7 8b8a8c5 7568be0 4cecec1 e584e72 37eed5d nt"
R="nt 37eed5d e584e72 4cecec1 7568be0 8b8a8c5 31cf8b7 f2119d8 c72d3db 8e10003"
for b in $A; do run ihs 16 0-15 $b; done
for b in $R; do run ihs 16 0-15 $b; done
for b in $A; do run ihs 16 0-15 $b; done
echo PHASE1 >> times_desktop.txt
M="8e10003 e584e72 37eed5d nt"; MR="nt 37eed5d e584e72 8e10003"
for t in "8 0-7" "1 2"; do
  for b in $M; do run ihs $t $b; done; for b in $MR; do run ihs $t $b; done; for b in $M; do run ihs $t $b; done
done
echo PHASE2 >> times_desktop.txt
for t in "16 0-15" "8 0-7" "1 2"; do
  for b in $M; do run nsl $t $b; done; for b in $MR; do run nsl $t $b; done; for b in $M; do run nsl $t $b; done
done
md5sum out_*.bin > md5.txt
echo "DONE $? $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> times_desktop.txt
