#!/usr/bin/env bash
# Print the benchmark configuration as KEY=VALUE lines, so that the R and
# Python scripts can read config.sh without re-implementing it. PATH is
# included because config.local.sh may add the directory holding bcftools,
# bgzip and tabix, which the R drivers also shell out to (lib/bench.R applies
# it to its own process).
# Usage: bash lib/dump_config.sh
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
. "$BENCH_DIR/config.sh"
for v in BENCH_DIR BENCH_WORK RAW_DIR FILT_DIR SIM_DIR GT_DIR RES_DIR LOG_DIR \
  PROFILE DATASETS TOOLS SELSCAN3 SELSCAN3_VERSION SELSCAN3_URL ACC_THAP SELSCAN21 SELSCAN21_TAG \
  RUN_SELSCAN203 SELSCAN203 HAPBIN_BIN HAPBIN_TAG HAPBIN_FORMAT REHH_LIB \
  REHH_VCF_READER TG_LIB RSCRIPT GENSEL GENSEL_REPO GENSEL_REF GENSEL_SRC \
  GENSEL_CORE_DIR SMALL_DATASETS GRID_selscan21 GRID_selscan3 \
  GRID_tidygensel GRID_gensel GRID_rehh GRID_hapbin THREADS REPS REPS_selscan21 \
  REPS_selscan3 REPS_gensel REPS_rehh REPS_hapbin STATS PHASINGS TIME_LIMIT_S \
  TIME_LIMIT_rehh TIME_LIMIT_hapbin ACC_TRUNC ACC_THREADS \
  P_CUTOFF P_MAF P_MAX_EXTEND P_MAX_EXTEND_NSL P_GAP_SCALE P_MAX_GAP \
  P_TRUNC_OK MAP_MODE GMAP_SOURCE DECOMPRESS_VCF NICE DRY_RUN MEM_INTERVAL \
  IO_THREADS PATH $(compgen -v REPS_T || true); do
  printf '%s=%s\n' "$v" "${!v-}"
done
