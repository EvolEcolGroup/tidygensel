#!/bin/bash
# Confirmation timings on manica01: tidygensel main vs perf/group-results (#21),
# gensel main vs perf/parallel-outputs; chr19 by population, 8 P-cores.
N=$HOME/project_temp/claude/tidygensel/night
B=$HOME/project_temp/claude/tidygensel/bench
mkdir -p $N/rtmp && cd $N || exit 1
export TMPDIR=$N/rtmp
exec > job.log 2>&1
echo "start $(date) load $(uptime)"
set -x
if [ ! -f built.ok ]; then
  git -C $HOME/git/tidygensel fetch -q origin
  for v in main:origin/main new:origin/perf/group-results; do
    n=${v%%:*}; r=${v#*:}
    rm -rf src_$n lib_$n; mkdir -p src_$n lib_$n
    git -C $HOME/git/tidygensel archive $r | tar -x -C src_$n
    git -C $HOME/git/tidygensel rev-parse $r > commit_$n.txt
    MAKEFLAGS=-j8 taskset -c 8-23 R CMD INSTALL --library=$N/lib_$n src_$n > install_$n.log 2>&1 || exit 2
  done
  for v in old:main new:perf/parallel-outputs; do
    n=${v%%:*}; r=${v#*:}
    rm -rf gs_$n gb_$n
    git clone -q --recurse-submodules --branch $r https://github.com/EvolEcolGroup/gensel.git gs_$n || exit 3
    git -C gs_$n rev-parse HEAD > gcommit_$n.txt
    cmake -S gs_$n -B gb_$n -DCMAKE_BUILD_TYPE=Release > cmake_$n.log 2>&1 && taskset -c 8-23 cmake --build gb_$n -j8 >> cmake_$n.log 2>&1 || exit 4
  done
  for e in bk gt rds; do ln -sf $B/gt/chr19.$e chr19.$e; done
  cp $B/results_retime2/workflows/chr19.groups.tsv $B/results_retime2/workflows/chr19.pop.txt .
  touch built.ok
fi
set +x
export R_LIBS=$HOME/project_temp/claude/tidygensel/rlib
echo "timing $(date) load $(uptime)"
run_tg() { # lib stat
  OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-7 Rscript pop.R $N/lib_$1 8 $2 2 2>&1 | grep "^pop" | sed "s/^/tg $1 /"
}
GA="--vcf $B/filtered/chr19.vcf.gz --pops chr19.pop.txt --maf 0.05 --max-extend 1000000 --gap-scale 20000 --max-gap 200000 --trunc-ok --threads 8"
run_gs() { # build stat
  local extra="--map $B/filtered/chr19.gensel.map --cutoff 0.05"
  [ $2 = nsl ] && extra="" && GA2="--vcf $B/filtered/chr19.vcf.gz --pops chr19.pop.txt --maf 0.05 --max-extend 100 --gap-scale 20000 --max-gap 200000 --trunc-ok --threads 8" || GA2="$GA"
  mkdir -p go_$1
  OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-7 /usr/bin/time -f "gs $1 $2 wall %e user %U sys %S maxrss %M" $N/gb_$1/gensel $2 $GA2 $extra --out go_$1/pop 2>&1 | tail -1
}
for stat in ihs nsl; do
  for n in main new new main main new; do run_tg $n $stat; sleep 3; done
  echo "load $(uptime)"
done
for stat in ihs nsl; do
  for n in old new new old old new; do run_gs $n $stat; sleep 2; done
  d=0; for f in go_old/*.$stat.tsv; do cmp -s $f go_new/$(basename $f) || d=$((d+1)); done
  echo "gensel $stat files $(ls go_old/*.$stat.tsv | wc -l) differing $d"
  echo "load $(uptime)"
done
echo "end $(date)"
echo "DONE 0" > DONE
