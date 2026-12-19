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
# The tools (ids used in file names and in timings.tsv; plan.md section 4):
#   selscan3    selscan v3.1.0, the latest release (binary), which
#               tidygensel follows (dev_notes/decisions.md section 2) TIMING, ACCURACY
#   selscan32   selscan v3.2.0 (18 December 2026), whose default
#               --algorithm pbwt is tidygensel's (Han and Manica 2026): a
#               separate tool, so that v3.1.0 (classic) and v3.2.0 (PBWT)
#               can be compared; not in the default TOOLS        TIMING
#   selscan21   selscan v2.1, the version of the selscan 2.1 paper, built from
#               the source of the git tag by 01b_build_tools.sh; no longer in
#               the default TOOLS (December 2026: only the latest selscan is
#               run; add it to TOOLS to time it again)               TIMING
#   selscan203  selscan v2.0.3, optional (RUN_SELSCAN203=1)                  ACCURACY
#   tidygensel  the installed package                                TIMING, ACCURACY
#   gensel      the command-line front end of tidygensel (same C++
#               core), built by 01b_build_tools.sh                   TIMING, ACCURACY
#   rehh        the R package rehh (CRAN, 3.x)                       TIMING (small datasets), cross-tool accuracy
#   hapbin      hapbin v1.3.0 (ihsbin, xpehhbin)                     TIMING (small datasets), cross-tool accuracy
# (v3.1.0 is released as a .tar.gz holding the binary, which 01_download.sh
# unpacks; v3.0.1 was a bare binary: SELSCAN3_VERSION=3.0.1
# SELSCAN3_URL=https://github.com/szpiech/selscan/releases/download/v3.0.1/selscan-v3.0.1-linux)
SELSCAN3_VERSION=${SELSCAN3_VERSION:-3.1.0}
SELSCAN3=${SELSCAN3:-$BENCH_WORK/bin/selscan-$SELSCAN3_VERSION}
SELSCAN3_URL=${SELSCAN3_URL:-https://github.com/szpiech/selscan/releases/download/v$SELSCAN3_VERSION/selscan-$SELSCAN3_VERSION-linux-x86_64.tar.gz}
SELSCAN32_VERSION=${SELSCAN32_VERSION:-3.2.0}
SELSCAN32=${SELSCAN32:-$BENCH_WORK/bin/selscan-$SELSCAN32_VERSION}
SELSCAN32_URL=${SELSCAN32_URL:-https://github.com/szpiech/selscan/releases/download/v$SELSCAN32_VERSION/selscan-$SELSCAN32_VERSION-linux-x86_64.tar.gz}
# The selscan 2.1 paper's Data Availability statement says v2.1.1 was used;
# the user asked for the tag v2.1. v2.1.1 fixes MAF edge cases, low minor
# allele counts, and XP-EHH ignoring the genetic map (plan.md, open question).
SELSCAN21_TAG=${SELSCAN21_TAG:-v2.1.1}  # the version named in the Data Availability statement of Rahman et al. (2025)
SELSCAN21=${SELSCAN21:-$BENCH_WORK/bin/selscan-${SELSCAN21_TAG#v}}
RUN_SELSCAN203=${RUN_SELSCAN203:-0}
SELSCAN203=${SELSCAN203:-$BENCH_WORK/bin/selscan-2.0.3}
HAPBIN_TAG=${HAPBIN_TAG:-v1.3.0}
HAPBIN_BIN=${HAPBIN_BIN:-$BENCH_WORK/bin}   # ihsbin, xpehhbin, hapbinconv
# hapbin input: "hap" (IMPUTE text, as in the paper) or "hapbin" (its binary
# format, written once by hapbinconv; much smaller and faster to load)
HAPBIN_FORMAT=${HAPBIN_FORMAT:-hap}
# rehh: the library it is installed in (empty = default), and the VCF reader
# of data2haplohh(): "data.table" (rehh's default) or "vcfR" (the paper's)
REHH_LIB=${REHH_LIB:-}
REHH_VCF_READER=${REHH_VCF_READER:-data.table}
# gensel: built from a clone of GENSEL_REPO at GENSEL_REF (with its tidygensel
# submodule), or from an existing checkout GENSEL_SRC, with CMake (Release,
# -O2, as tidygensel's installed build). GENSEL_CORE_DIR, if set, compiles
# the shared C++ code of another directory instead of the submodule (e.g. the
# src/ of the tidygensel commit under test, so that both front ends run the
# same kernel; 07_compare_outputs.R checks that their outputs are identical).
GENSEL_REPO=${GENSEL_REPO:-https://github.com/EvolEcolGroup/gensel.git}
GENSEL_REF=${GENSEL_REF:-main}
GENSEL_SRC=${GENSEL_SRC:-}
GENSEL_CORE_DIR=${GENSEL_CORE_DIR:-}
GENSEL=${GENSEL:-$BENCH_WORK/bin/gensel}

# R: tidygensel MUST be an installed (-O2) build, never pkgload::load_all().
# TG_LIB is the library it is installed in (empty = the default library).
TG_LIB=${TG_LIB:-}
RSCRIPT=${RSCRIPT:-Rscript}

# ----------------------------------------------------------------- experiment
# Two tiers (plan.md section 7.3):
#   * all tools, on SMALL_DATASETS (a 5 Mb window of chr19 with every
#     individual, and of chr1 for CEU against CHB): rehh and hapbin are one
#     to several orders of magnitude slower than selscan, tidygensel and
#     gensel, and running them on whole chromosomes would cost days of node
#     time to show what a small dataset shows in an hour;
#   * the fast tools (selscan v3.1.0, tidygensel, gensel) on the datasets
#     of the selscan 2.1 paper.
TOOLS=${TOOLS:-"selscan3 tidygensel gensel rehh hapbin"}
SMALL_DATASETS=${SMALL_DATASETS:-"chr19_small xp_chr1_small"}
# Which cells each tool runs (lib/common.sh grid_cells): a "+"-separated
# union of
#   full   every statistic of datasets.tsv x PHASINGS x THREADS, on every
#          dataset of the profile (including the small ones)
#   paper  the cells the selscan 2.1 paper reports (paper_grid.tsv: Tables
#          2, 4, 5, 6 and S1), at 1 thread and at the largest of THREADS
#   max    every statistic x PHASINGS at the largest thread count only
#   small  every statistic x PHASINGS x THREADS on SMALL_DATASETS only
# (The old mode "paper+max" is this union of paper and max.) tidygensel and
# gensel run everything; selscan v3.0.1 sits next to v2.1 in every cell of
# the paper and next to tidygensel and gensel at full thread count
# everywhere; rehh and hapbin run the small datasets only (GRID_rehh=paper
# and GRID_hapbin=paper restore the paper's cells on whole chromosomes).
GRID_selscan21=${GRID_selscan21:-paper+small}
GRID_selscan3=${GRID_selscan3:-paper+max+small}
GRID_selscan32=${GRID_selscan32:-paper+max+small} # the cells of selscan3
GRID_tidygensel=${GRID_tidygensel:-full}
GRID_gensel=${GRID_gensel:-full}
GRID_rehh=${GRID_rehh:-small}
GRID_hapbin=${GRID_hapbin:-small}
# Threads to test (selscan --threads, tidygensel n_cores, rehh threads,
# hapbin OMP_NUM_THREADS). The paper reports 1 and 16.
THREADS=${THREADS:-"1 4"}
# Repeats per cell; the first is a warm-up and is recorded but excluded from
# the reported minimum/median by 08_tables.R when there are at least three.
REPS=${REPS:-3}
# fewer repeats for the tools whose runs are long (selscan and gensel parse
# the VCF on every run; rehh and hapbin are slow even on the small datasets)
REPS_selscan21=${REPS_selscan21:-2}
REPS_selscan3=${REPS_selscan3:-2}
REPS_selscan32=${REPS_selscan32:-2}
REPS_gensel=${REPS_gensel:-2}    # it parses the VCF on every run, as selscan
REPS_rehh=${REPS_rehh:-1}
REPS_hapbin=${REPS_hapbin:-1}
# REPS_T<threads> (unset by default), e.g. REPS_T16=5: the repeats of every
# tool at that thread count, in place of REPS and REPS_<tool>. Runs on cores
# 0-15 of manica01 (P- and E-cores) vary more than runs on one core.
# Statistics; "unphased" versions are a separate axis.
STATS=${STATS:-"ihs nsl ihh12 xpehh xpnsl"}
PHASINGS=${PHASINGS:-"phased unphased"}
# Wall clock cap per run, as in the paper ("runs that did not finish within
# 48 hours"): the run is stopped and recorded with status "timeout".
TIME_LIMIT_S=${TIME_LIMIT_S:-172800}
# rehh and hapbin only run the small datasets, where they should finish in
# well under an hour: a run that has not finished after 4 hours is stopped
# (and shown as "*", "> 4 h") rather than left running for days.
TIME_LIMIT_rehh=${TIME_LIMIT_rehh:-14400}
TIME_LIMIT_hapbin=${TIME_LIMIT_hapbin:-14400}

# Accuracy: selscan v3.1.0 (and v2.0.3) against tidygensel, with and without
# --trunc-ok (1 and 0). The runs with --trunc-ok come from the timing runs
# when they exist; the others are made by `05_run_selscan.sh --accuracy` and
# `06_run_tidygensel.R accuracy`, once, at ACC_THREADS threads.
ACC_TRUNC=${ACC_TRUNC:-"1 0"}
ACC_THREADS=${ACC_THREADS:-$(echo "$THREADS" | tr ' ' '\n' | sort -n | tail -1)}
# 1 = also run selscan on IMPUTE (--thap) input in the accuracy runs
# (selscan3_thap). Needed for v3.0.1, whose VCF reader changed the phased XP
# results; v3.1.0 gives the same results from VCF and --thap input.
ACC_THAP=${ACC_THAP:-0}

# selscan defaults (and the paper's; see plan.md section 5).
P_CUTOFF=${P_CUTOFF:-0.05}
P_MAF=${P_MAF:-0.05}
P_MAX_EXTEND=${P_MAX_EXTEND:-1000000}
P_MAX_EXTEND_NSL=${P_MAX_EXTEND_NSL:-100}
P_GAP_SCALE=${P_GAP_SCALE:-20000}
P_MAX_GAP=${P_MAX_GAP:-200000}
# The paper sets --trunc-ok ("to not discard markers at border"): every TIMING
# run uses it (rehh: discard_integration_at_border = FALSE; hapbin has no
# equivalent and always drops such cores). Accuracy uses both, see ACC_TRUNC.
P_TRUNC_OK=${P_TRUNC_OK:-1}

# Map used for the integration:
#   "genetic"  : interpolated GRCh38 genetic map (selscan --map, tidygensel
#                map = "genetic", hapbin --map). The scientifically sensible
#                choice. rehh has a single position column and always
#                integrates over physical distance (a documented mismatch).
#   "physical" : selscan --pmap, tidygensel map = "physical" (both use the
#                position in Mb), hapbin with a map whose genetic column is the
#                position in Mb. Reproduces the paper's command lines exactly.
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

# ----------------------------------------------------------- small datasets
# The regions of the small datasets of the all-tools comparison are in
# datasets.tsv (kind "region": a window of the filtered VCF of a parent
# dataset, cut by 02_filter.sh). 5 Mb of chr19 with all 3,202 individuals
# holds about 130,000 sites (about 17,000 with MAF >= 0.05); calibrate it
# with a pilot run of rehh before the real runs (plan.md section 2.5).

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
