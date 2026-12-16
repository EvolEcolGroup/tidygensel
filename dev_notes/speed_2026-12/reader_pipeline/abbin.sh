#!/bin/bash
# abbin.sh: whole runs of several gensel binaries (bin/gensel-<name>), in a
# balanced order (forward, then reversed), with the read time = wall - scan
# (gensel's own "(x s)" of the chromosome). Env: NAMES, ROUNDS, NT, CPUS,
# VCF, MAP, STAT, OUT (results dir), REF (the name whose outputs the others
# must match)
P=${P:-$HOME/project_temp/claude/gensel}
NAMES=(${NAMES:-base fix1}); ROUNDS=${ROUNDS:-3}; NT=${NT:-4}; CPUS=${CPUS:-0-3}
VCF=${VCF:-$P/data/synth19.vcf.gz}; MAP=${MAP:-$P/data/synth19.map}; STAT=${STAT:-ihs}
OUT=${OUT:-$P/out/ab}; REF=${REF:-${NAMES[0]}}; mkdir -p "$OUT"
echo -e "round\tname\tthreads\twall_s\tscan_s\tread_s\tmaxrss_kb\tidentical\tload1"
for r in $(seq 1 "$ROUNDS"); do
  if [ $((r % 2)) = 0 ]; then order=$(printf "%s\n" "${NAMES[@]}" | tac); else order=$(printf "%s\n" "${NAMES[@]}"); fi
  for n in $order; do
    o=$OUT/$n.t$NT; load=$(cut -d' ' -f1 /proc/loadavg)
    mapargs=(--map "$MAP"); [ "$STAT" = nsl ] && mapargs=()
    s=$( { /usr/bin/time -f "WALL %e %M" env OMP_NUM_THREADS=$NT OMP_PROC_BIND=close OMP_PLACES=cores \
      taskset -c "$CPUS" "$P/bin/gensel-$n" "$STAT" --vcf "$VCF" "${mapargs[@]}" --threads "$NT" --out "$o"; } 2>&1 )
    wall=$(echo "$s" | awk '/^WALL/ {print $2}'); rss=$(echo "$s" | awk '/^WALL/ {print $3}')
    scan=$(echo "$s" | sed -n 's/.*chromosome .*(\([0-9.]*\) s)$/\1/p' | awk '{s += $1} END {print s}')
    read=$(awk -v w="$wall" -v s="$scan" 'BEGIN {printf "%.2f", w - s}')
    id=$(cmp -s "$o.$STAT.tsv" "$OUT/$REF.t$NT.$STAT.tsv" && echo yes || echo NO)
    echo -e "$r\t$n\t$NT\t$wall\t$scan\t$read\t$rss\t$id\t$load"
    sleep 2
  done
done
