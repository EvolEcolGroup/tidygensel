#!/bin/bash
# manica01: (1) tidygensel perf/scan2 vs #12 (agent B's whole.R),
# (2) gensel main vs perf/reader 1144adf with system libdeflate 1.23 and
# bundled 1.27, full chromosomes; perf profiles of the bundled build
set -u
P=$HOME/project_temp/claude/tidygensel/perf1209
export P
source <(sed -n '/^B=/,/^# run_tg/p' $P/driver.sh | sed '/^# run_tg/d')
TIMES=$P/times3.tsv
STATUS=$P/status3.md
TGT=$P/tg3.txt
[ -s "$TIMES" ] || printf 'phase\tversion\tdataset\tstat\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tload_s\tscan_s\tload1\n' > "$TIMES"
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }
log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
log "start builds"
# --- builds (E-cores)
git -C ~/git/tidygensel fetch -q origin
rm -rf $P/src/tg_42d641f; mkdir -p $P/src/tg_42d641f
git -C ~/git/tidygensel archive 42d641f | tar -x -C $P/src/tg_42d641f
rm -rf $P/rlib_42d641f; mkdir -p $P/rlib_42d641f
taskset -c 8-23 R CMD INSTALL --no-test-load --library=$P/rlib_42d641f $P/src/tg_42d641f > $P/install_42d641f.log 2>&1 || log "FAILED install 42d641f"
git -C ~/git/gensel fetch -q origin
rm -rf $P/src/gs_1144adf; mkdir -p $P/src/gs_1144adf
git -C ~/git/gensel archive 1144adf | tar -x -C $P/src/gs_1144adf
[ -d $P/src/libdeflate-1.27 ] || git clone -q --depth 1 --branch v1.27 https://github.com/ebiggers/libdeflate $P/src/libdeflate-1.27
gbuild() { # name libdeflate_dir
  rm -rf $P/build_$1
  cmake -S $P/src/gs_1144adf -B $P/build_$1 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -g -DNDEBUG" -DCMAKE_C_FLAGS_RELEASE="-O2 -g -DNDEBUG" \
    -DGENSEL_CORE_DIR=$P/src/tg_05f3c89/src -DGENSEL_LIBDEFLATE_DIR=$2 -DGENSEL_BUILD_TESTS=ON > $P/build_$1.log 2>&1 &&
    taskset -c 8-23 cmake --build $P/build_$1 -j 12 >> $P/build_$1.log 2>&1 &&
    taskset -c 8-23 ctest --test-dir $P/build_$1 >> $P/build_$1.log 2>&1 || log "FAILED build $1"
  grep "BGZF\|tests passed" $P/build_$1.log >> $STATUS
}
gbuild gs_sys $P/src/no_libdeflate_here
gbuild gs_bund $P/src/libdeflate-1.27
log "end builds"
sleep 20
# --- (1) tidygensel: whole.R, chr19 ihs and xp_chr1 xpehh, 1 and 8 threads
run_whole() { # lib gt scan threads rep
  local cpus; cpus=$(cpus_of "$4")
  echo -n "v=$1 rep=$5 threads=$4 load1=$(load1) " >> $TGT
  TG_LIB=$P/rlib_$1 XP_A=CEU XP_B=CHB OMP_NUM_THREADS=$4 OMP_PROC_BIND=close OMP_PLACES=cores \
    taskset -c "$cpus" Rscript $P/whole.R "$B/gt/$2.gt" "$3" "$4" >> $TGT 2>> $P/whole.err || echo "FAILED" >> $TGT
}
log "start tg"
for rep in 1 2 3; do
  for th in 1 8; do
    for v in $(order "$rep" "a510a95 42d641f"); do run_whole "$v" chr19 ihs "$th" "$rep"; sleep 3; done
    for v in $(order "$rep" "a510a95 42d641f"); do run_whole "$v" xp_chr1 xpehh "$th" "$rep"; sleep 3; done
  done
done
log "end tg"
# --- (2) gensel
V="gs_main gs_sys gs_bund"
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
log "start perf"
for th in 1 8 16; do run_gensel perf gs_bund chr19 ihs $th 1 gsb_chr19_t$th; done
run_gensel perf gs_bund scale_500k ihs 16 1 gsb_500k_t16
for f in "$P"/perf/gsb_*.data; do
  perf report -i "$f" --no-children --sort dso,symbol --percent-limit 0.5 --stdio 2> /dev/null \
    | grep -v '^#' | grep -v '^$' | head -45 > "${f%.data}.txt"
done
log "ALL DONE"
echo DONE > $P/DONE3
