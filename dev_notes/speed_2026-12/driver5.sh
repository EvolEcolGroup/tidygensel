#!/bin/bash
# manica01: gensel perf/reader a57b39f (parallel column copies) vs 74d83bf
# (parallel header parsing) vs 1144adf (bundled libdeflate), all bundled 1.27
set -u
P=$HOME/project_temp/claude/tidygensel/perf1209
export P
source <(sed -n '/^B=/,/^# run_tg/p' $P/driver.sh | sed '/^# run_tg/d')
TIMES=$P/times5.tsv
STATUS=$P/status5.md
[ -s "$TIMES" ] || printf 'phase\tversion\tdataset\tstat\tthreads\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\tload_s\tscan_s\tload1\n' > "$TIMES"
order() { if [ $(($1 % 2)) -eq 1 ]; then echo "$2"; else echo "$2" | tr ' ' '\n' | tac | tr '\n' ' '; fi; }
log() { echo "- $(date -u +%H:%M:%S) $* (load $(cut -d' ' -f1-3 /proc/loadavg))" >> "$STATUS"; }
REF=${REF:-a57b39f}
log "start builds $REF"
git -C ~/git/gensel fetch -q origin
rm -rf $P/src/gs_$REF; mkdir -p $P/src/gs_$REF
git -C ~/git/gensel archive $REF | tar -x -C $P/src/gs_$REF
rm -rf $P/build_gs_copy
cmake -S $P/src/gs_$REF -B $P/build_gs_copy -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -g -DNDEBUG" -DCMAKE_C_FLAGS_RELEASE="-O2 -g -DNDEBUG" \
  -DGENSEL_CORE_DIR=$P/src/tg_05f3c89/src -DGENSEL_LIBDEFLATE_DIR=$P/src/libdeflate-1.27 -DGENSEL_BUILD_TESTS=ON > $P/build_gs_copy.log 2>&1 &&
  taskset -c 8-23 cmake --build $P/build_gs_copy -j 12 >> $P/build_gs_copy.log 2>&1 &&
  taskset -c 8-23 ctest --test-dir $P/build_gs_copy >> $P/build_gs_copy.log 2>&1 || log "FAILED build gs_copy"
grep "BGZF\|tests passed" $P/build_gs_copy.log >> $STATUS
log "end builds"
sleep 20
V="gs_bund gs_par gs_copy"
for rep in 1 2 3; do
  for th in 8 16; do
    for v in $(order "$rep" "$V"); do run_gensel chr19 "$v" chr19 ihs "$th" "$rep"; sleep 3; done
    for v in $(order "$rep" "$V"); do run_gensel xp "$v" xp_chr1 xpehh "$th" "$rep"; sleep 3; done
  done
  for v in $(order "$rep" "$V"); do run_gensel xpnsl "$v" xp_chr1 xpnsl 8 "$rep"; sleep 3; done
done
for rep in 1 2; do
  for v in $(order "$rep" "$V"); do run_gensel s500k "$v" scale_500k ihs 8 "$rep"; sleep 3; done
done
log "ALL DONE"
echo DONE > $P/DONE5
