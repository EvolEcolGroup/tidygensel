# Configuration for the tidygensel / selscan benchmark.
#
# Every script sources this file. Override any variable in the environment,
# or in a file `config.local.sh` next to this one (which is sourced at the
# end and is not committed).
#
# shellcheck shell=bash

# ---------------------------------------------------------------- directories
# BENCH_DIR is the directory holding this file (paper/benchmark).
BENCH_DIR=${BENCH_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
# Everything the benchmark writes goes under BENCH_WORK, which should be on a
# fast disk with plenty of room (see plan.md for the sizes).
BENCH_WORK=${BENCH_WORK:-$BENCH_DIR/work}
RAW_DIR=${RAW_DIR:-$BENCH_WORK/raw}        # downloads, untouched
FILT_DIR=${FILT_DIR:-$BENCH_WORK/filtered} # filtered VCFs, maps, site counts
SIM_DIR=${SIM_DIR:-$BENCH_WORK/sim}        # msprime output
GT_DIR=${GT_DIR:-$BENCH_WORK/gt}           # gen_tibbles (.gt + .bk backing files)
RES_DIR=${RES_DIR:-$BENCH_WORK/results}    # scan outputs, timings, tables
LOG_DIR=${LOG_DIR:-$BENCH_WORK/logs}

# ------------------------------------------------------------------ profiles
# "ws"   : the subset that fits on a 4 core / 15 GB workstation
# "full" : everything (needs a cluster node, see plan.md)
PROFILE=${PROFILE:-ws}

# Datasets to use; empty means "all datasets of the profile" (datasets.tsv).
DATASETS=${DATASETS:-}

# ------------------------------------------------------------------- software
# selscan v3.0.1 binary (01_download.sh fetches it into $BENCH_WORK/bin).
SELSCAN=${SELSCAN:-$BENCH_WORK/bin/selscan}
SELSCAN_URL=${SELSCAN_URL:-https://github.com/szpiech/selscan/releases/download/v3.0.1/selscan-v3.0.1-linux}
SELSCAN_VERSION=${SELSCAN_VERSION:-3.0.1}
# Optional second reference: selscan v2.0.3 (same rules as tidygensel; 20-50x
# slower, so it is off by default). Set RUN_SELSCAN2=1 to include it.
RUN_SELSCAN2=${RUN_SELSCAN2:-0}
SELSCAN2=${SELSCAN2:-$BENCH_WORK/bin/selscan2}

# R: tidygensel MUST be an installed (-O2) build, never pkgload::load_all().
# TG_LIB is the library it is installed in (empty = the default library).
TG_LIB=${TG_LIB:-}
RSCRIPT=${RSCRIPT:-Rscript}

# ----------------------------------------------------------------- experiment
# Threads to test (selscan --threads / tidygensel n_cores).
THREADS=${THREADS:-"1 4"}
# Repeats per (dataset, statistic, threads); the first is a warm-up and is
# recorded but excluded from the reported minimum/median by 08_tables.R.
REPS=${REPS:-3}
# Statistics; "unphased" versions are a separate axis.
STATS=${STATS:-"ihs nsl ihh12 xpehh xpnsl"}
PHASINGS=${PHASINGS:-"phased unphased"}

# selscan defaults (and the paper's; see plan.md section 5).
P_CUTOFF=${P_CUTOFF:-0.05}
P_MAF=${P_MAF:-0.05}
P_MAX_EXTEND=${P_MAX_EXTEND:-1000000}
P_MAX_EXTEND_NSL=${P_MAX_EXTEND_NSL:-100}
P_GAP_SCALE=${P_GAP_SCALE:-20000}
P_MAX_GAP=${P_MAX_GAP:-200000}
# The paper sets --trunc-ok ("to not discard markers at border").
P_TRUNC_OK=${P_TRUNC_OK:-1}

# Map used for the integration:
#   "genetic"  : interpolated GRCh38 genetic map (selscan --map, tidygensel
#                map = "genetic"). The scientifically sensible choice.
#   "physical" : selscan --pmap, tidygensel map = "physical". Reproduces the
#                paper's command lines exactly. NOTE: with --pmap selscan uses
#                position/1e6 as the genetic position while tidygensel uses the
#                position in bp, so the iHH columns (and iHH12) differ by a
#                factor 1e6; the ratios (iHS, nSL, XP-EHH, XP-nSL) are
#                unaffected. 07_compare_outputs.R rescales for this.
MAP_MODE=${MAP_MODE:-genetic}
# Genetic map source: "beagle" (plink.GRCh38.map.zip) or "shapeit" (b38 gmaps).
GMAP_SOURCE=${GMAP_SOURCE:-beagle}

# Keep a decompressed copy of each filtered VCF for the timed runs? selscan
# reads .gz transparently but pays for inflating it on every run (counted in
# its "Input file loaded in" time). The paper used plain VCFs. This needs a
# lot of disk (see plan.md), so it is off by default.
DECOMPRESS_VCF=${DECOMPRESS_VCF:-0}

# ------------------------------------------------------------------ behaviour
NICE=${NICE:-19}             # the machine may be shared
DRY_RUN=${DRY_RUN:-0}        # 1 = print the commands, run nothing heavy
MEM_INTERVAL=${MEM_INTERVAL:-0.2}  # memory sampling interval, seconds
# bcftools/vcftools threads for the filtering step
IO_THREADS=${IO_THREADS:-2}

# ----------------------------------------------------------------- simulation
# msprime parameters (see plan.md section 3 for the open questions).
SIM_NEUTRAL_SAMPLES=${SIM_NEUTRAL_SAMPLES:-5000}     # individuals
SIM_NEUTRAL_LENGTH=${SIM_NEUTRAL_LENGTH:-1000000000} # 1 Gb
SIM_NEUTRAL_NE=${SIM_NEUTRAL_NE:-10000}
SIM_NEUTRAL_MU=${SIM_NEUTRAL_MU:-1e-8}
SIM_NEUTRAL_R=${SIM_NEUTRAL_R:-1e-8}
SIM_NEUTRAL_CHUNK=${SIM_NEUTRAL_CHUNK:-100000000}    # simulate in 100 Mb pieces

SIM_SWEEP_SAMPLES=${SIM_SWEEP_SAMPLES:-10000}        # individuals
SIM_SWEEP_LENGTH=${SIM_SWEEP_LENGTH:-10000000}       # 10 Mb
SIM_SWEEP_NE=${SIM_SWEEP_NE:-5000}
SIM_SWEEP_MU=${SIM_SWEEP_MU:-1e-7}
SIM_SWEEP_R=${SIM_SWEEP_R:-1e-9}
SIM_SWEEP_S=${SIM_SWEEP_S:-0.25}
SIM_SWEEP_F0=${SIM_SWEEP_F0:-0.1}
SIM_SWEEP_F1=${SIM_SWEEP_F1:-0.9}
SIM_SWEEP_DT=${SIM_SWEEP_DT:-1e-6}

# Sample-size scaling (Table 6 / Figure 3): haplotypes, and the length that
# gives ~11-12K sites with MAF >= 0.05 as in the paper (see plan.md).
SIM_SCALE_HAPS=${SIM_SCALE_HAPS:-"10000 50000 100000 500000"}
SIM_SCALE_LENGTH=${SIM_SCALE_LENGTH:-10000000}
SIM_SEED=${SIM_SEED:-20251103}

# ---------------------------------------------------------------- local override
if [ -f "$BENCH_DIR/config.local.sh" ]; then
  # shellcheck disable=SC1091
  . "$BENCH_DIR/config.local.sh"
fi
