#!/bin/bash
# manica01: (1) tidygensel perf/scan2 24c3f28 vs #12 a510a95 (whole.R),
# (2) gensel perf/reader 74d83bf (bundled libdeflate) vs 1144adf bundled
set -u
P=$HOME/project_temp/claude/tidygensel/perf1209
export P
source <(sed -n '/^B=/,/^# run_tg/p' $P/driver.sh | sed '/^# run_tg/d')
TIMES=$P/times4.tsv
STATUS=$P/status4.md
TGT=$P/tg4.txt
[ -s "$TIMES" ] || printf 'phase\tversion\tdataset\tstat\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tload_s\tscan_s\tload1\n' > "$TIMES"
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }
log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
log "start builds"
git -C ~/git/tidygensel fetch -q origin
rm -rf $P/src/tg_24c3f28; mkdir -p $P/src/tg_24c3f28
git -C ~/git/tidygensel archive 24c3f28 | tar -x -C $P/src/tg_24c3f28
rm -rf $P/rlib_24c3f28; mkdir -p $P/rlib_24c3f28
taskset -c 8-23 R CMD INSTALL --no-test-load --library=$P/rlib_24c3f28 $P/src/tg_24c3f28 > $P/install_24c3f28.log 2>&1 || log "FAILED install 24c3f28"
git -C ~/git/gensel fetch -q origin
rm -rf $P/src/gs_74d83bf; mkdir -p $P/src/gs_74d83bf
git -C ~/git/gensel archive 74d83bf | tar -x -C $P/src/gs_74d83bf
rm -rf $P/build_gs_par
cmake -S $P/src/gs_74d83bf -B $P/build_gs_par -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -g -DNDEBUG" -DCMAKE_C_FLAGS_RELEASE="-O2 -g -DNDEBUG" \
  -DGENSEL_CORE_DIR=$P/src/tg_05f3c89/src -DGENSEL_LIBDEFLATE_DIR=$P/src/libdeflate-1.27 -DGENSEL_BUILD_TESTS=ON > $P/build_gs_par.log 2>&1 &&
  taskset -c 8-23 cmake --build $P/build_gs_par -j 12 >> $P/build_gs_par.log 2>&1 &&
  taskset -c 8-23 ctest --test-dir $P/build_gs_par >> $P/build_gs_par.log 2>&1 || log "FAILED build gs_par"
grep "BGZF\|tests passed" $P/build_gs_par.log >> $STATUS
log "end builds"
sleep 20
run_whole() { # lib gt scan threads rep
  local cpus; cpus=$(cpus_of "$4")
  echo -n "v=$1 rep=$5 threads=$4 load1=$(load1) " >> $TGT
  TG_LIB=$P/rlib_$1 XP_A=CEU XP_B=CHB OMP_NUM_THREADS=$4 OMP_PROC_BIND=close OMP_PLACES=cores \
    taskset -c "$cpus" Rscript $P/whole.R "$B/gt/$2.gt" "$3" "$4" >> $TGT 2>> $P/whole.err || echo "FAILED" >> $TGT
}
log "start tg"
VT="a510a95 24c3f28"
for rep in 1 2 3; do
  for th in 1 8; do
    for v in $(order "$rep" "$VT"); do run_whole "$v" chr19 ihs "$th" "$rep"; sleep 3; done
    for v in $(order "$rep" "$VT"); do run_whole "$v" xp_chr1 xpehh "$th" "$rep"; sleep 3; done
  done
  for v in $(order "$rep" "$VT"); do run_whole "$v" chr19 nsl 8 "$rep"; sleep 3; done
  for v in $(order "$rep" "$VT"); do run_whole "$v" xp_chr1 xpnsl 8 "$rep"; sleep 3; done
done
log "end tg"
V="gs_bund gs_par"
for rep in 1 2 3; do
  for th in 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel chr19 "$v" chr19 ihs "$th" "$rep"; sleep 3; done
  done
done
for rep in 1 2; do
  for th in 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel s500k "$v" scale_500k ihs "$th" "$rep"; sleep 3; done
  done
done
log "start perf"
# where the 8-thread run is serial (perf 6.8 has no --latency): idle threads
# sleep (passive waits), so a function the main thread runs alone has all its
# samples on the main thread, and a parallel one ~1/8 of them
OMP_WAIT_POLICY=passive OMP_NUM_THREADS=8 OMP_PROC_BIND=close OMP_PLACES=cores taskset -c 0-7 \
  perf record -F 1999 -o $P/perf/gsp_main_t8.data -- $P/build_gs_par/gensel ihs $(gensel_args chr19 ihs 8 $OUT/lat) > /dev/null 2>&1 || log "perf failed"
perf report -i $P/perf/gsp_main_t8.data --no-children -s pid --stdio 2> /dev/null | grep -v '^#' | grep -v '^$' | head -12 > $P/perf/gsp_main_t8.threads.txt
MAIN=$(perf report -i $P/perf/gsp_main_t8.data --no-children -s pid --stdio 2> /dev/null | grep -v '^#' | grep -o '[0-9]*:gensel' | cut -d: -f1 | sort -n | head -1)
perf report -i $P/perf/gsp_main_t8.data --no-children --tid=$MAIN -s dso,symbol --stdio 2> /dev/null | grep -v '^#' | grep -v '^$' | head -40 > $P/perf/gsp_main_t8.main.txt
perf report -i $P/perf/gsp_main_t8.data --no-children -s dso,symbol --stdio 2> /dev/null | grep -v '^#' | grep -v '^$' | head -40 > $P/perf/gsp_main_t8.all.txt
log "ALL DONE"
echo DONE > $P/DONE4
