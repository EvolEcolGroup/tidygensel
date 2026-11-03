#!/usr/bin/env bash
# Print the benchmark configuration as KEY=VALUE lines, so that the R and
# Python scripts can read config.sh without re-implementing it.
# Usage: bash lib/dump_config.sh
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
. "$BENCH_DIR/config.sh"
for v in BENCH_DIR BENCH_WORK RAW_DIR FILT_DIR SIM_DIR GT_DIR RES_DIR LOG_DIR \
  PROFILE DATASETS SELSCAN SELSCAN_VERSION RUN_SELSCAN2 SELSCAN2 TG_LIB \
  RSCRIPT THREADS REPS STATS PHASINGS P_CUTOFF P_MAF P_MAX_EXTEND \
  P_MAX_EXTEND_NSL P_GAP_SCALE P_MAX_GAP P_TRUNC_OK MAP_MODE GMAP_SOURCE \
  DECOMPRESS_VCF NICE DRY_RUN MEM_INTERVAL IO_THREADS; do
  printf '%s=%s\n' "$v" "${!v-}"
done
