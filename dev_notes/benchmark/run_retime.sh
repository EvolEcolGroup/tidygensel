#!/bin/bash
# Re-time gensel and tidygensel on manica01 after their faster kernel
# (tidygensel #12) and gensel's parallel VCF reader, and time the workflows
# of paper/benchmark/10_workflows.sh.
#
# Threads (Andrea, 2026-12-09): 1 thread on P-core 2 and 8 threads on the
# P-cores 0-7, for every program; no E-cores (16 threads on cores 0-15 mixed
# P- and E-cores, varied from run to run and, from 200,000 haplotypes up,
# ran slower than 8). selscan is re-timed at 8 threads (the same cells as
# its December 16-thread runs, GRID_selscan3=max); its 1-thread runs, and
# those of rehh and hapbin, are re-timed by retime3 (RUN_ONE_THREAD=1, below),
# so that every timing comes from one series. scale_500k is also timed at 4
# threads (cores 0-3) for gensel and tidygensel: past ~300,000 haplotypes
# the kernel is fastest there.
#
# Based on run_desktop.sh (the December run):
# - waits until manica01 is idle (5-min load < IDLE_LOAD, 3 checks 5 min
#   apart) unless SKIP_IDLE_WAIT=1;
# - pins 1-thread runs to P-core 2 and 8-thread runs to cores 0-7, with
#   OMP_PROC_BIND=close OMP_PLACES=cores;
# - runs phases with checkpoints in $DONE so that a rerun resumes;
# - writes everything apart from the December results: RES_DIR, LOG_DIR and
#   GT_DIR are new directories under $WORK, the gensel binary is
#   bin/gensel-<ref>, tidypopgen and tidygensel are installed into their own
#   library (TG_LIB, first on .libPaths(), so that gen_tibble() is the
#   tidypopgen at TP_REF, with its faster VCF reader);
# - checks that the new outputs are identical to the December ones (after
#   the map rerun) with compare_retime.R;
# - copies the results into dev_notes/benchmark/desktop_2026-12_retime/ of
#   $REPO (a checkout of the branch to push to), commits and pushes them, and
#   posts its status on dramanica/claude_jobs#6.
#
# Launch on manica01 (inside tmux, or via systemd-run --user), from a
# checkout of the branch that holds this script and 10_workflows.sh:
#   TG_REF=<tidygensel commit> GENSEL_REF=<gensel commit> \
#     TP_REF=<tidypopgen commit> \
#     bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh
# SETUP_ONLY=1 installs the packages, builds gensel, records the versions and
# stops (nothing timed, nothing pushed): to smoke-test the scripts with the
# builds of the run before it starts. A later run without it skips the set-up.
# TP_REF is fetched in TP_REPO (a checkout of tidypopgen on manica01) and
# GENSEL_REF in the gensel clone of 01b_build_tools.sh, which also fetches
# gensel's submodules (tidygensel core, libdeflate).
set -uo pipefail
# ---- CONFIG ------------------------------------------------------------------
JOB=${JOB:-tidygensel_retime}
REPO=${REPO:-$HOME/git/tidygensel_retime}
WORK=${WORK:-$HOME/project_temp/claude/tidygensel/bench}
CONDA_BIN=${CONDA_BIN:-$HOME/project_temp/claude/tidygensel/conda_env/bin}
TG_REF=${TG_REF:?set TG_REF to the tidygensel commit to time}
GENSEL_REF=${GENSEL_REF:?set GENSEL_REF to the gensel commit to time}
TP_REF=${TP_REF:?set TP_REF to the tidypopgen commit to time}
TP_REPO=${TP_REPO:-$HOME/git/tidypopgen}
RLIB=${RLIB:-$HOME/project_temp/claude/tidygensel/rlib_retime}
TAG=${TAG:-retime}
# a later re-timing: set TAG (e.g. retime2) for a fresh run beside this one
RESULTS_IN_REPO=${RESULTS_IN_REPO:-dev_notes/benchmark/desktop_2026-12_$TAG}
ISSUE=${ISSUE:-dramanica/claude_jobs/issues/6}
IDLE_LOAD=${IDLE_LOAD:-1.0}
NO_START_AFTER=${NO_START_AFTER:-2099-01-01 00:00}
SKIP_IDLE_WAIT=${SKIP_IDLE_WAIT:-0}
SETUP_ONLY=${SETUP_ONLY:-0}
# the datasets of the speed summaries: whole chromosomes and samples of at
# least 100,000 haplotypes, small to large
# (set but empty: no headline datasets, e.g. for retime3)
HEADLINE=${HEADLINE-"chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral"}
RUN_WORKFLOWS=${RUN_WORKFLOWS:-1}
THREADS=${THREADS:-"1 8"}
# more repeats of gensel and tidygensel at 8 threads, whose times vary more
# than those on one core (the first re-time had 3 and 2); selscan keeps
# REPS_selscan3 (2)
REPS_T8=${REPS_T8:-5}
# the datasets also timed at 4 threads (gensel and tidygensel)
EXTRA_T4=${EXTRA_T4-scale_500k}
RUN_SELSCAN=${RUN_SELSCAN:-1}
# rehh and hapbin at 8 threads on the windows of the all-tools comparison
# (SMALL_DATASETS of config.sh); their December 1-thread runs stand
RUN_OTHERS=${RUN_OTHERS:-0}
REHH_LIB=${REHH_LIB:-$HOME/project_temp/claude/tidygensel/rlib}
# the cost-against-extension experiment (09_extension.sh) for gensel and
# tidygensel, at 1 thread; selscan's December runs stand
RUN_EXTENSION=${RUN_EXTENSION:-0}
# retime3 (Andrea, 2026-12-09: every time pinned and from one session):
# RUN_IMPORT=1 times tidygensel's import of each of IMPORT_DATASETS pinned at
# each of THREADS (06_run_tidygensel.R with BUILD_THREADS; the earlier
# imports were not pinned); RUN_WF_TIDYGENSEL=1 reruns tidygensel's part of
# the workflows (its import now pinned) and merges it with the selscan and
# gensel steps of WF_BASE; RUN_ONE_THREAD=1 times selscan (its
# single-threaded cells: chr19, xp_chr1 and the windows), rehh and hapbin
# with one thread; RUN_EXT_SELSCAN=1 runs selscan in the extension
# experiment on chr19_small (its runs of 8 December failed).
#   TAG=retime3 HEADLINE= RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_IMPORT=1 \
#     RUN_WF_TIDYGENSEL=1 RUN_ONE_THREAD=1 RUN_EXT_SELSCAN=1 ...
RUN_IMPORT=${RUN_IMPORT:-0}
IMPORT_DATASETS=${IMPORT_DATASETS:-"chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k"}
RUN_WF_TIDYGENSEL=${RUN_WF_TIDYGENSEL:-0}
WF_BASE=${WF_BASE:-$WORK/results_retime2/workflows/timings.tsv}
# retime5 (Andrea, 2026-12-19): WF_TOOLS are the tools whose workflow steps
# RUN_WF_TIDYGENSEL=1 reruns (default tidygensel only, as in retime3 and
# retime4); the merge keeps the steps of the other tools from WF_BASE. The
# rerun writes into its own WF_DIR (workflows_<TAG>), so that the outputs of
# gensel's workflows in $WORK/workflows/out (retime2's) stay, and
# compare_retime.R checks the new ones against them.
WF_TOOLS=${WF_TOOLS:-tidygensel}
WF_DIR_TAG="$WORK/workflows_$TAG"
RUN_ONE_THREAD=${RUN_ONE_THREAD:-0}
ONE_THREAD_DATASETS=${ONE_THREAD_DATASETS:-"chr19 xp_chr1 chr19_small xp_chr1_small"}
RUN_EXT_SELSCAN=${RUN_EXT_SELSCAN:-0}
# retime4 (Andrea, 2026-12-10: tidygensel 0.1.1 with integer locus names,
# read with names_as_int = TRUE, NAMES_AS_INT below): tidygensel only.
# RUN_GENSEL=0 skips gensel's phases of the headline loop; TG_BUILD_PINNED=1
# times the import of each headline dataset pinned at each of THREADS
# inside its tidygensel phase (BUILD_THREADS of 06_run_tidygensel.R), as
# retime3's RUN_IMPORT did; EXT_TOOLS are the tools of the extension
# experiment.
#   TAG=retime4 HEADLINE="<all 13 datasets>" RUN_GENSEL=0 TG_BUILD_PINNED=1 \
#     RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 RUN_EXTENSION=1 \
#     EXT_TOOLS=tidygensel ...
# retime5 (tidygensel and gensel 0.1.3) adds gensel to retime4's command:
#   TAG=retime5 HEADLINE="<all 13 datasets>" RUN_GENSEL=1 TG_BUILD_PINNED=1 \
#     RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 \
#     WF_TOOLS="tidygensel gensel" RUN_EXTENSION=1 \
#     EXT_TOOLS="gensel tidygensel" ...
# selscan v3.2.0 (Andrea, 2026-12-19): selscan's PBWT algorithm, timed as a
# separate tool (selscan32) beside selscan v3.1.0 (selscan3), on the cells of
# selscan3: 8 threads on every HEADLINE dataset, 1 thread on chr19, xp_chr1
# and the windows (GRID_selscan32=paper+max+small); RUN_SELSCAN32=1. Its
# outputs are compared with those of selscan v3.1.0 (compare_selscan.R).
# With WF_TOOLS=selscan32 and WF_BASE the merged workflows of retime5, the
# workflow tables hold all four tools. PUSH=0 commits the results to the
# local branch of REPO only (no push, no comment on the issue).
#   TAG=selscan32 HEADLINE="<all 13 datasets>" RUN_GENSEL=0 RUN_TIDYGENSEL=0 \
#     RUN_SELSCAN=0 RUN_SELSCAN32=1 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 \
#     WF_TOOLS=selscan32 WF_BASE=$WORK/results_retime5/workflows/timings_merged.tsv \
#     RUN_EXTENSION=1 EXT_TOOLS=selscan32 PUSH=0 ...
RUN_SELSCAN32=${RUN_SELSCAN32:-0}
RUN_TIDYGENSEL=${RUN_TIDYGENSEL:-1}
PUSH=${PUSH:-1}
RUN_GENSEL=${RUN_GENSEL:-1}
TG_BUILD_PINNED=${TG_BUILD_PINNED:-0}
EXT_TOOLS=${EXT_TOOLS:-"gensel tidygensel"}
# the names of the loci in tidygensel's imports: integers (1) or the IDs of
# the VCF (0, as in every run before retime4); read by lib/phased_vcf.R
export NAMES_AS_INT=${NAMES_AS_INT:-1}
# The small datasets (Andrea, 2026-12-09) were re-timed in a second run
# beside retime2, with the same commits:
#   TAG=retime2s HEADLINE="chr19_small xp_chr1_small scale_10k scale_50k" \
#     EXTRA_T4= RUN_WORKFLOWS=0 RUN_OTHERS=1 RUN_EXTENSION=1 TG_REF=... \
#     GENSEL_REF=... TP_REF=... bash run_retime.sh
unset OMP_NUM_THREADS OMP_THREAD_LIMIT
# ------------------------------------------------------------------------------
export PATH="$CONDA_BIN:$PATH"
export TMPDIR="$HOME/project_temp/claude/tidygensel/rtmp"
export BENCH_WORK="$WORK"
export RES_DIR="$WORK/results_$TAG"
export LOG_DIR="$WORK/logs_$TAG"
export GT_DIR="$WORK/gt_$TAG"
export TG_LIB="$RLIB"
export REHH_LIB
export GENSEL="$WORK/bin/gensel-$GENSEL_REF"
export GENSEL_REF
export SELSCAN32="$WORK/bin/selscan-3.2.0"
export GENSEL_CORE_DIR="" # the tidygensel submodule pinned by gensel
export PYTHON="$CONDA_BIN/python"
export THREADS PROFILE=full REPS_T8
export IO_THREADS=4
export PIN_CPUS_1="2"
export PIN_CPUS_8="0-7"
export PIN_CPUS_4="0-3"
export PIN_OMP_BIND="close"
BENCH="$REPO/paper/benchmark"
STATUS="$WORK/status_$TAG.md"
DONE="$WORK/done_$TAG"
LOGS="$LOG_DIR/desktop"
mkdir -p "$DONE" "$LOGS" "$TMPDIR" "$RES_DIR" "$GT_DIR"

say() { echo "- $(date '+%a %d %b %H:%M'): $*" | tee -a "$STATUS"; }
load() { cut -d' ' -f1-3 /proc/loadavg; }
free_gb() { df -BG --output=avail "$HOME" | tail -1 | tr -dc '0-9'; }
lt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a < b) }'; }
too_late() { [ "$(date +%s)" -ge "$(date -d "$NO_START_AFTER" +%s)" ]; }
wait_idle() {
  local ok=0
  while [ $ok -lt 3 ]; do
    too_late && return 1
    if lt "$(cut -d' ' -f2 /proc/loadavg)" "$IDLE_LOAD"; then ok=$((ok + 1)); else ok=0; fi
    [ $ok -lt 3 ] && sleep 300
  done
  return 0
}
settle() {
  local n=0
  while ! lt "$(cut -d' ' -f1 /proc/loadavg)" 1.0; do
    sleep 60
    n=$((n + 1))
    if [ $n -ge 30 ]; then
      say "load still $(load) after 30 min: waiting for idle"
      wait_idle || return 1
      n=0
    fi
  done
}
phase() {
  local name=$1
  shift
  [ -e "$DONE/$name" ] && return 0
  if too_late; then say "not started: $name (after $NO_START_AFTER)"; return 1; fi
  settle || { say "not started: $name (machine busy)"; return 1; }
  say "start $name (load $(load), free $(free_gb)G)"
  local t0=$SECONDS
  if (cd "$BENCH" && "$@") >> "$LOGS/phase_$name.log" 2>&1; then
    touch "$DONE/$name"
    say "done $name ($(((SECONDS - t0) / 60)) min, free $(free_gb)G)"
  else
    say "FAILED $name ($(((SECONDS - t0) / 60)) min), see $LOGS/phase_$name.log"
    return 1
  fi
}

# one package at a commit of its repository, installed (-O2) into RLIB
# install_ref <repository> <commit> <name>
install_ref() {
  local repo=$1 ref=$2 name=$3 src="$WORK/src/$3-$2"
  git -C "$repo" fetch -q origin || return 1
  rm -rf "$src"
  mkdir -p "$src"
  git -C "$repo" archive "$ref" | tar -x -C "$src" || return 1
  MAKEFLAGS=-j8 R CMD INSTALL --library="$RLIB" "$src" || return 1
  # the shared object must be optimised (never -O0)
  readelf --debug-dump=info "$src/src/"*.o 2> /dev/null | grep -m1 DW_AT_producer || true
}

# tidypopgen at TP_REF, then tidygensel at TG_REF, into a fresh library
install_packages() {
  rm -rf "$RLIB"
  mkdir -p "$RLIB"
  install_ref "$TP_REPO" "$TP_REF" tidypopgen || return 1
  install_ref "$REPO" "$TG_REF" tidygensel
}

versions() {
  {
    echo "date: $(date -Is)"
    echo "host: $(hostname)"
    echo "benchmark scripts: $(git -C "$REPO" rev-parse HEAD)"
    echo "tidygensel: $TG_REF ($(Rscript -e "cat(as.character(packageVersion('tidygensel', lib.loc = '$RLIB')))" 2>/dev/null))"
    echo "tidypopgen: $TP_REF ($(Rscript -e "cat(as.character(packageVersion('tidypopgen', lib.loc = '$RLIB')))" 2>/dev/null))"
    if [ "$RUN_GENSEL" = 1 ] || { [ "$RUN_EXTENSION" = 1 ] && [[ " $EXT_TOOLS " == *" gensel "* ]]; } ||
      { [ "$RUN_WF_TIDYGENSEL" = 1 ] && [[ " $WF_TOOLS " == *" gensel "* ]]; }; then
      echo "gensel: $GENSEL_REF ($("$GENSEL" --version 2>/dev/null))"
    else
      echo "gensel: not run"
    fi
    echo "tidygensel locus names: $([ "$NAMES_AS_INT" = 0 ] && echo "character (VCF IDs)" || echo "integer (names_as_int = TRUE)")"
    # the single-threaded runs of selscan, rehh and hapbin come from the
    # December run unless this one makes them (RUN_ONE_THREAD)
    local one_note=" (1 thread: December 2026 runs, results/timings.tsv)"
    [ "$RUN_ONE_THREAD" = 1 ] && one_note=""
    [ "$RUN_SELSCAN" = 1 ] && echo "selscan: $("$WORK/bin/selscan-3.1.0" --help 2>&1 | grep -m1 -i 'selscan v' || echo 3.1.0) at 8 threads$one_note"
    echo "cpu: $(lscpu | grep 'Model name' | head -1)"
    echo "gcc: $(g++ --version | head -1)"
    echo "R: $(Rscript --version 2>&1 | head -1)"
    echo "threads: $THREADS (1: core $PIN_CPUS_1; 8: cores $PIN_CPUS_8${EXTRA_T4:+; 4, for $EXTRA_T4: cores $PIN_CPUS_4})"
    echo "datasets: $HEADLINE"
    if [ "$RUN_OTHERS" = 1 ]; then
      echo "rehh: $(Rscript -e "cat(as.character(packageVersion('rehh', lib.loc = '$REHH_LIB')))" 2>/dev/null) at 8 threads$one_note"
      echo "hapbin: $(. "$BENCH/config.sh" && echo "$HAPBIN_TAG") at 8 threads$one_note"
    fi
    [ "$RUN_EXTENSION" = 1 ] && echo "extension experiment: $EXT_TOOLS at 1 thread$([ "$RUN_EXT_SELSCAN" = 1 ] || echo " (selscan: a separate run with RUN_EXT_SELSCAN=1)")"
    [ "$TG_BUILD_PINNED" = 1 ] && echo "import (tidygensel build): pinned at each of $THREADS threads, n_cores as many, inside each headline phase"
    [ "$RUN_IMPORT" = 1 ] && echo "import (tidygensel build): pinned at each of $THREADS threads, n_cores as many, on $IMPORT_DATASETS"
    [ "$RUN_WF_TIDYGENSEL" = 1 ] && echo "workflows: $WF_TOOLS rerun (tidygensel's import pinned), the other steps from $WF_BASE"
    if [ "$RUN_ONE_THREAD" = 1 ]; then
      echo "one thread: selscan $("$WORK/bin/selscan-3.1.0" --help 2>&1 | grep -m1 -i 'selscan v' || echo 3.1.0) on $ONE_THREAD_DATASETS; rehh $(Rscript -e "cat(as.character(packageVersion('rehh', lib.loc = '$REHH_LIB')))" 2>/dev/null) and hapbin on the windows"
    fi
    [ "$RUN_EXT_SELSCAN" = 1 ] && echo "extension experiment: selscan v3.1.0 on chr19_small (nSL) at 1 thread"
    if [ "$RUN_SELSCAN32" = 1 ]; then
      echo "selscan32: $("$SELSCAN32" --help 2>&1 | grep -m1 -i 'selscan v' || echo 3.2.0) (--algorithm pbwt, its default), the cells of selscan v3.1.0 (GRID_selscan32=paper+max+small, threads $THREADS)"
    fi
  } > "$RES_DIR/machine_info.txt"
}

sync_results() {
  local label=$1 dest="$REPO/$RESULTS_IN_REPO" pushed=""
  mkdir -p "$dest/workflows"
  cp -f "$RES_DIR/timings.tsv" "$RES_DIR/machine_info.txt" \
    "$RES_DIR/identical.tsv" "$dest/" 2> /dev/null || true
  cp -f "$RES_DIR/extension_timings.tsv" "$RES_DIR/extension_tbar.tsv" \
    "$dest/" 2> /dev/null || true
  cp -f "$RES_DIR/workflows/timings.tsv" "$RES_DIR/workflows/"*.groups.tsv \
    "$dest/workflows/" 2> /dev/null || true
  cp -rf "$RES_DIR/workflows/tables" "$dest/workflows/" 2> /dev/null || true
  cp -f "$RES_DIR/workflows/timings_merged.tsv" "$RES_DIR/workflows/identical.tsv" \
    "$dest/workflows/" 2> /dev/null || true
  cp -f "$RES_DIR/identical_selscan.tsv" "$dest/" 2> /dev/null || true
  cp -f "$RES_DIR/workflows/identical_selscan.tsv" "$dest/workflows/" \
    2> /dev/null || true
  cp -f "$STATUS" "$dest/status.md" 2> /dev/null || true
  if (cd "$REPO" && { [ "$PUSH" != 1 ] || git pull --ff-only -q 2> /dev/null || true; }
    git add "$RESULTS_IN_REPO" &&
      { git diff --cached --quiet || {
        git commit -qm "benchmark: manica01 re-timing ($TAG, $label, $(date +%F))" &&
          { [ "$PUSH" != 1 ] || git push -q; }
      }; }) >> "$LOGS/report.log" 2>&1; then
    pushed="$(git -C "$REPO" rev-parse --abbrev-ref HEAD)@$(git -C "$REPO" rev-parse --short HEAD)"
  fi
  printf '%s' "$pushed"
}

report() {
  trap - EXIT
  say "reporting (free $(free_gb)G)"
  local pushed
  pushed=$(sync_results final)
  {
    echo "## $(date +%F): desktop re-timing ($JOB)"
    echo
    echo "Pushed: ${pushed:-nothing (see $LOGS/report.log on manica01)}; results in \`$RESULTS_IN_REPO\`."
    echo
    cat "$STATUS"
  } > "$WORK/comment_$TAG.md"
  if [ "$PUSH" = 1 ]; then
    gh api "repos/$ISSUE/comments" -F body=@"$WORK/comment_$TAG.md" >> "$LOGS/report.log" 2>&1 ||
      say "could not post the comment; it is in $WORK/comment_$TAG.md"
  else
    say "PUSH=0: results committed to the local branch of $REPO only; the report is in $WORK/comment_$TAG.md"
  fi
}

trap report EXIT
say "run started on $(hostname): scripts $(git -C "$REPO" rev-parse --short HEAD), tidygensel $TG_REF, tidypopgen $TP_REF, gensel $GENSEL_REF (threads: $THREADS, free $(free_gb)G)"

# ---- set-up (not timed; before waiting for the machine to be idle) ----------
phase install_packages install_packages
if [ "$RUN_GENSEL" = 1 ] || [ "$RUN_TIDYGENSEL" = 1 ] || [ "$RUN_WF_TIDYGENSEL" = 1 ] || [ "$RUN_EXTENSION" = 1 ]; then
  phase build_gensel bash "$BENCH/01b_build_tools.sh" gensel
fi
[ "$RUN_SELSCAN32" = 1 ] && phase get_selscan32 bash "$BENCH/01_download.sh" selscan32
versions
if [ "$SETUP_ONLY" = 1 ]; then
  trap - EXIT
  say "set-up only: packages in $RLIB, gensel at $GENSEL; nothing timed"
  exit 0
fi

if [ "$SKIP_IDLE_WAIT" != 1 ]; then
  say "waiting for machine idle (5-min load < $IDLE_LOAD)"
  if ! wait_idle; then say "never idle before $NO_START_AFTER: nothing timed"; exit 0; fi
  say "machine idle (load $(load))"
fi

# ---- 1. the headline datasets: tidygensel (import, then scans), then gensel --
for ds in $HEADLINE; do
  th=$THREADS
  case " $EXTRA_T4 " in *" $ds "*) th="1 4 8" ;; esac
  bt=""
  [ "$TG_BUILD_PINNED" = 1 ] && bt="$THREADS"
  [ "$RUN_TIDYGENSEL" = 1 ] &&
    phase "tg_$ds" env DATASETS="$ds" THREADS="$th" BUILD_THREADS="$bt" \
      Rscript "$BENCH/06_run_tidygensel.R" all "$ds"
  # selscan v3.2.0 on the cells of selscan v3.1.0, at 1 and 8 threads
  [ "$RUN_SELSCAN32" = 1 ] &&
    phase "ss32_$ds" env DATASETS="$ds" TOOLS=selscan32 REPS_T8= \
      bash "$BENCH/05_run_selscan.sh" "$ds"
  [ "$RUN_GENSEL" = 1 ] &&
    phase "gs_$ds" env DATASETS="$ds" THREADS="$th" bash "$BENCH/05d_run_gensel.sh" "$ds"
  # the gen_tibbles of the re-timing are only needed for the scans above
  [ -e "$DONE/tg_$ds" ] && rm -f "$GT_DIR/$ds".bk "$GT_DIR/$ds".rds "$GT_DIR/$ds".gt
done
if [ -n "$HEADLINE" ] && [ "$RUN_SELSCAN32" = 1 ]; then
  # selscan v3.2.0 against v3.1.0: the outputs of retime2 and retime2s (8
  # threads), retime3 (1 thread) and December (16 threads)
  phase identical_selscan Rscript "$REPO/dev_notes/benchmark/compare_selscan.R" \
    "$RES_DIR/out/selscan32" "$RES_DIR/identical_selscan.tsv" \
    "$WORK/results_retime2/out/selscan3" "$WORK/results_retime2s/out/selscan3" \
    "$WORK/results_retime3/out/selscan3" "$WORK/results/out/selscan3"
fi
if [ -n "$HEADLINE" ] && { [ "$RUN_TIDYGENSEL" = 1 ] || [ "$RUN_GENSEL" = 1 ]; }; then
  phase identical Rscript "$REPO/dev_notes/benchmark/compare_retime.R" \
    "$WORK/results/out" "$RES_DIR/out" "$RES_DIR/identical.tsv"
fi
if [ -n "$HEADLINE" ]; then
  pushed=$(sync_results headline)
  say "pushed the headline re-timing: ${pushed:-none}"
fi

# ---- 1b. tidygensel's import, pinned at each thread count -----------------
if [ "$RUN_IMPORT" = 1 ]; then
  for ds in $IMPORT_DATASETS; do
    phase "import_$ds" env DATASETS="$ds" BUILD_THREADS="$THREADS" \
      Rscript "$BENCH/06_run_tidygensel.R" build "$ds"
    [ -e "$DONE/import_$ds" ] && rm -f "$GT_DIR/$ds".bk "$GT_DIR/$ds".rds "$GT_DIR/$ds".gt
  done
  pushed=$(sync_results import)
  say "pushed the import re-timing: ${pushed:-none}"
fi

# ---- 2. selscan at 8 threads, the cells of its December 16-thread runs ------
if [ "$RUN_SELSCAN" = 1 ]; then
  for ds in $HEADLINE; do
    phase "ss_$ds" env DATASETS="$ds" GRID_selscan3=max REPS_T8= \
      bash "$BENCH/05_run_selscan.sh" "$ds"
  done
  pushed=$(sync_results selscan)
  say "pushed the selscan re-timing: ${pushed:-none}"
fi

# ---- 2b. rehh and hapbin at 8 threads, on the windows -----------------------
if [ "$RUN_OTHERS" = 1 ]; then
  phase hapbin env THREADS=8 bash "$BENCH/05b_run_hapbin.sh"
  phase rehh env THREADS=8 Rscript "$BENCH/05c_run_rehh.R"
  # hapbin's IMPUTE files, rebuilt from the filtered VCFs when needed
  [ -e "$DONE/hapbin" ] && rm -rf "$WORK/hapbin_input/"*
  pushed=$(sync_results others)
  say "pushed the rehh and hapbin re-timing: ${pushed:-none}"
fi

# ---- 2c. cost against extension: gensel and tidygensel at 1 thread ---------
if [ "$RUN_EXTENSION" = 1 ]; then
  # the gen_tibbles it scans, built outside the timed results
  phase ext_build env RES_DIR="$RES_DIR/ext_build" DATASETS="sim_sweep chr19_small" \
    Rscript "$BENCH/06_run_tidygensel.R" build sim_sweep chr19_small
  phase extension env TOOLS="$EXT_TOOLS" bash "$BENCH/09_extension.sh"
  [ -e "$DONE/extension" ] && rm -f "$GT_DIR/sim_sweep".{bk,rds,gt} "$GT_DIR/chr19_small".{bk,rds,gt}
  pushed=$(sync_results extension)
  say "pushed the extension re-timing: ${pushed:-none}"
fi

# ---- 2d. selscan, rehh and hapbin with one thread ---------------------------
if [ "$RUN_ONE_THREAD" = 1 ]; then
  for ds in $ONE_THREAD_DATASETS; do
    # selscan's single-threaded cells: those of the selscan 2.1 paper on
    # these datasets, and every cell of the windows
    phase "ss1_$ds" env DATASETS="$ds" GRID_selscan3=paper+small \
      GRID_THREADS=1 REPS_T8= bash "$BENCH/05_run_selscan.sh" "$ds"
  done
  phase hapbin1 env THREADS=1 bash "$BENCH/05b_run_hapbin.sh"
  phase rehh1 env THREADS=1 Rscript "$BENCH/05c_run_rehh.R"
  [ -e "$DONE/hapbin1" ] && rm -rf "$WORK/hapbin_input/"*
  pushed=$(sync_results one_thread)
  say "pushed the single-threaded re-timing: ${pushed:-none}"
fi

# ---- 2e. selscan in the extension experiment (chr19_small, nSL) ------------
if [ "$RUN_EXT_SELSCAN" = 1 ]; then
  # 09b's mean extensions read the gen_tibble (built outside the timings)
  phase ext_build_ss env RES_DIR="$RES_DIR/ext_build" DATASETS=chr19_small \
    Rscript "$BENCH/06_run_tidygensel.R" build chr19_small
  phase ext_selscan env TOOLS=selscan3 bash "$BENCH/09_extension.sh" chr19_small_nsl
  [ -e "$DONE/ext_selscan" ] && rm -f "$GT_DIR/chr19_small".{bk,rds,gt}
  pushed=$(sync_results ext_selscan)
  say "pushed selscan's extension runs: ${pushed:-none}"
fi

# ---- 2f. the workflows of WF_TOOLS, tidygensel's import pinned --------------
wf_merge() {
  local m="$RES_DIR/workflows/timings_merged.tsv"
  # the steps of the other tools from WF_BASE, then the new ones of WF_TOOLS
  awk -F'\t' -v tools=" $WF_TOOLS " 'NR == 1 || index(tools, " " $2 " ") == 0' "$WF_BASE" > "$m" &&
    awk -F'\t' -v tools=" $WF_TOOLS " 'NR > 1 && index(tools, " " $2 " ") > 0' "$RES_DIR/workflows/timings.tsv" >> "$m" &&
    cp -f "$(dirname "$WF_BASE")"/*.groups.tsv "$RES_DIR/workflows/" &&
    Rscript "$BENCH/10c_workflow_tables.R" "$m" "$RES_DIR/workflows/tables"
}
if [ "$RUN_WF_TIDYGENSEL" = 1 ]; then
  # (the phase keeps the name of retime3 and retime4 for tidygensel alone)
  wf_phase=wf_tidygensel
  [ "$WF_TOOLS" = tidygensel ] || wf_phase="wf_$(echo $WF_TOOLS | tr ' ' '_')"
  # shellcheck disable=SC2086
  phase "$wf_phase" env WF_DIR="$WF_DIR_TAG" bash "$BENCH/10_workflows.sh" all $WF_TOOLS
  phase wf_merge wf_merge
  if [[ " $WF_TOOLS " == *" gensel "* ]]; then
    phase wf_identical Rscript "$REPO/dev_notes/benchmark/compare_retime.R" \
      "$WORK/workflows/out" "$WF_DIR_TAG/out" "$RES_DIR/workflows/identical.tsv"
  fi
  if [[ " $WF_TOOLS " == *" selscan32 "* ]]; then
    phase wf_identical_selscan Rscript "$REPO/dev_notes/benchmark/compare_selscan.R" \
      "$WF_DIR_TAG/out/selscan32" "$RES_DIR/workflows/identical_selscan.tsv" \
      "$WORK/workflows/out/selscan3"
  fi
  [ -e "$DONE/$wf_phase" ] && rm -rf "$WF_DIR_TAG/gt"
  # selscan's VCFs per group (the outputs in $WF_DIR_TAG/out stay)
  [ -e "$DONE/$wf_phase" ] && [ -e "$DONE/wf_merge" ] && rm -rf "$WF_DIR_TAG/split"
  pushed=$(sync_results workflows)
  say "pushed the workflows of $WF_TOOLS: ${pushed:-none}"
fi

# ---- 3. the workflows -------------------------------------------------------
if [ "$RUN_WORKFLOWS" = 1 ]; then
  phase workflows bash "$BENCH/10_workflows.sh" all
  phase workflow_tables Rscript "$BENCH/10c_workflow_tables.R"
  # the per-group VCFs and the gen_tibble of the workflows
  [ -e "$DONE/workflows" ] && rm -rf "$WORK/workflows/split" "$WORK/workflows/gt"
fi
say "all phases finished"
