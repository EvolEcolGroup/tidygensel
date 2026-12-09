#!/bin/bash
# job5: the article benchmark's 500k file (53,996 sites, cores = MAF >= 0.05), kernel alone:
# December's pin (A), main before #17 (B), main with #17 (C = warm limit 1), and the same
# with the independent warm-up chunks restricted (E: 0.3) or off (D: 0, serial pre-pass)
cd ~/project_temp/claude/tidygensel/within
while ! grep -q DONE times_gt.txt 2>/dev/null; do sleep 10; done
for r in 8e10003 e584e72 warm; do bash build.sh src_$r bm_$r; done
BK=~/project_temp/claude/tidygensel/bench/gt/scale_500k.bk
cat $BK > /dev/null
O=times_desktop5.txt
echo "# $(hostname) $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" > $O
run() { # label bin warm threads cpus n_ind
  r=$( { CORE_MAF=0.05 EHH_WARM=$3 OMP_NUM_THREADS=$4 OMP_PROC_BIND=close OMP_PLACES=cores /usr/bin/time -f "cpu=%U" taskset -c $5 ./bm_$2 $BK a500k.pos ihs $4 o5_$1_$4_$6.bin $6; } 2>&1 | grep -o 'scan=[0-9.]*\|cpu=.*\|ok=[0-9]*\|cores=[0-9]*' | tr '\n' ' ')
  echo "$6 $4 $1 $r" >> $O; sleep 2
}
cfg() { case $1 in A) echo "8e10003 1";; B) echo "e584e72 1";; C) echo "warm 1";; D) echo "warm 0";; E) echo "warm 0.3";; esac; }
block() { # threads cpus n_ind order...
  t=$1; c=$2; n=$3; shift 3; for k in "$@"; do run $k $(cfg $k) $t $c $n; done; }
for n in 250000 50000; do
  block 16 0-15 $n A B C D E; block 16 0-15 $n E D C B A; block 16 0-15 $n A B C D E
  if [ $n = 250000 ]; then block 16 0-15 $n E D C B A; block 16 0-15 $n A B C D E; fi
  block 8 0-7 $n A B C D E; block 8 0-7 $n E D C B A; block 8 0-7 $n A B C D E
done
block 1 2 250000 A B C
md5sum o5_*.bin > md5_5.txt
echo "DONE $(date) load $(cut -d' ' -f1-3 /proc/loadavg)" >> $O
