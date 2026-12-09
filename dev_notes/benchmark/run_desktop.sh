#!/bin/bash
# Unattended timed benchmark runner on manica01 for tidygensel & gensel.
#
# Based on benchmarking/scripts/desktop_job.sh:
# - waits until manica01 is idle (5-min load < IDLE_LOAD for 3 checks, 5 min apart)
#   unless SKIP_IDLE_WAIT=1 (e.g. if you checked manually);
# - pins 1-thread runs to P-core 2, 8-thread runs to P-cores 0-7, 16-thread
#   runs to cores 0-15, with OMP_PROC_BIND=close OMP_PLACES=cores;
# - runs prioritised phases with checkpoints in $WORK/done/ so reruns resume;
# - handles disk space (manica01 has ~54 GB free) by running PROFILE=ws first,
#   then scaling (100k, 500k), then the large full-profile chromosomes
#   (chr10, chr6, chr1, sim_neutral) one at a time, cleaning each large
#   gen_tibble backing file + raw VCF after its scans and accuracy checks finish;
# - copies compact summaries (timings.tsv, extension_timings.tsv,
#   mean_extension.tsv, extension_tbar.tsv, tables/*, status.md) into
#   dev_notes/benchmark/desktop_2026-12/, commits and pushes, and posts a log
#   comment on dramanica/claude_jobs#6.
#
# Launch on manica01 (inside tmux, or via systemd-run --user):
#   bash ~/git/tidygensel/dev_notes/benchmark/run_desktop.sh
set -uo pipefail

# ---- CONFIG ------------------------------------------------------------------
JOB=${JOB:-tidygensel_bench}
REPO=${REPO:-$HOME/git/tidygensel}
WORK=${WORK:-$HOME/project_temp/claude/tidygensel/bench}
CONDA_BIN=${CONDA_BIN:-$HOME/project_temp/claude/tidygensel/conda_env/bin}
RLIB=${RLIB:-$HOME/project_temp/claude/tidygensel/rlib}
RESULTS_IN_REPO=${RESULTS_IN_REPO:-dev_notes/benchmark/desktop_2026-12}
ISSUE=${ISSUE:-dramanica/claude_jobs/issues/6}
IDLE_LOAD=${IDLE_LOAD:-1.0}
NO_START_AFTER=${NO_START_AFTER:-2099-01-01 00:00}  # override to stop before work hours
SKIP_IDLE_WAIT=${SKIP_IDLE_WAIT:-0}
RUN_FULL_BIG=${RUN_FULL_BIG:-1}  # 1 = also run scale_100k/500k + chr10/chr6/chr1/sim_neutral one by one
THREADS=${THREADS:-"1 16"}
unset OMP_NUM_THREADS OMP_THREAD_LIMIT
# ------------------------------------------------------------------------------

export PATH="$CONDA_BIN:$PATH"
export TMPDIR="$HOME/project_temp/claude/tidygensel/rtmp"
export BENCH_WORK="$WORK"
export TG_LIB="$RLIB"
export REHH_LIB="$RLIB"
export GENSEL_CORE_DIR="$REPO/src"
export PYTHON="$CONDA_BIN/python"
export THREADS
export IO_THREADS=4
export PIN_CPUS_1="2"
export PIN_CPUS_4="0-3"
export PIN_CPUS_8="0-7"
export PIN_CPUS_16="0-15"
export PIN_OMP_BIND="close"
# 1 repeat for 1-thread selscan runs on full-size datasets (chr19 repeats
# agreed to 0.03%, while sim_sweep takes ~5.5 h per repeat at 1 thread)
export REPS_1T_LARGE=${REPS_1T_LARGE:-1}

BENCH="$REPO/paper/benchmark"
STATUS="$WORK/status.md"
DONE="$WORK/done"
LOGS="$WORK/logs/desktop"
mkdir -p "$DONE" "$LOGS" "$TMPDIR"

say() { echo "- $(date '+%a %d %b %H:%M'): $*" | tee -a "$STATUS"; }
load() { cut -d' ' -f1-3 /proc/loadavg; }
free_gb() { df -BG --output=avail "$HOME" | tail -1 | tr -dc '0-9'; }
lt() { awk -v a="$1" -v b="$2" 'BEGIN { exit !(a < b) }'; }
too_late() { [ "$(date +%s)" -ge "$(date -d "$NO_START_AFTER" +%s)" ]; }

wait_idle() {
  local ok=0
  while [ $ok -lt 3 ]; do
    too_late && return 1
    if pgrep -f "[o]vernight_dec6|[b]ench_driver\.sh" > /dev/null 2>&1; then
      ok=0
    elif lt "$(cut -d' ' -f2 /proc/loadavg)" "$IDLE_LOAD"; then
      ok=$((ok + 1))
    else
      ok=0
    fi
    [ $ok -lt 3 ] && sleep 300
  done
  return 0
}
settle() {
  local n=0
  while pgrep -f "[o]vernight_dec6|[b]ench_driver\.sh" > /dev/null 2>&1 || \
        ! lt "$(cut -d' ' -f1 /proc/loadavg)" 1.0; do
    sleep 60; n=$((n + 1))
    if [ $n -ge 30 ]; then
      say "load still $(load) after 30 min: waiting for idle"
      wait_idle || return 1; n=0
    fi
  done
}
phase() {
  local name=$1; shift
  [ -e "$DONE/$name" ] && return 0
  if too_late; then say "not started: $name (after $NO_START_AFTER)"; return 1; fi
  settle || { say "not started: $name (machine busy)"; return 1; }
  say "start $name (load $(load), free ${free_gb_val:-$(free_gb)}G)"
  local t0=$SECONDS
  if (cd "$BENCH" && "$@") >> "$LOGS/phase_$name.log" 2>&1; then
    touch "$DONE/$name"
    say "done $name ($(( (SECONDS - t0) / 60 )) min, free $(free_gb)G)"
  else
    say "FAILED $name ($(( (SECONDS - t0) / 60 )) min, free $(free_gb)G), see logs/desktop/phase_$name.log"
    return 1
  fi
}

# Build, time, measure T_bar, check accuracy, and clean heavy files for one
# full-profile dataset (so disk usage stays within manica01's free space).
run_one_full_dataset() {
  local ds=$1 kind=$2
  export PROFILE=full DATASETS="$ds"
  if [ "$kind" = real ]; then
    # stop the phase if the input is not there (the steps below would fail
    # one by one, and the clean-up at the end would delete the VCFs)
    bash "$BENCH/01_download.sh" vcf || return 1
    bash "$BENCH/02_filter.sh" "$ds" || return 1
    FILT_DIR="$WORK/filtered" RAW_DIR="$WORK/raw" GMAP_SOURCE=beagle \
      BENCH_DATASETS="$ds" Rscript "$BENCH/03_genetic_map.R" --all || return 1
    [ -s "$WORK/filtered/$ds.map" ] || { echo "no map for $ds"; return 1; }
  else
    local args=""
    case "$ds" in
      sim_neutral) args="neutral --name sim_neutral" ;;
      scale_*) n=${ds#scale_}; n=${n%k}; args="scale --haplotypes $((n * 1000)) --name $ds" ;;
      *) echo "unknown sim dataset $ds"; return 1 ;;
    esac
    if [ ! -s "$WORK/filtered/$ds.vcf.gz" ]; then
      "$PYTHON" -I "$BENCH/04_simulate.py" $args \
        --out-dir "$WORK/filtered" --raw-dir "$WORK/sim" --maf 0.05 \
        --io-threads 4 --seed 20251103
    fi
  fi
  Rscript "$BENCH/06_run_tidygensel.R" all "$ds"
  Rscript "$BENCH/09b_mean_extension.R" datasets "$ds"
  bash "$BENCH/05d_run_gensel.sh" "$ds"
  bash "$BENCH/05_run_selscan.sh" "$ds"
  bash "$BENCH/05_run_selscan.sh" --accuracy "$ds"
  Rscript "$BENCH/06_run_tidygensel.R" accuracy "$ds"
  Rscript "$BENCH/07_compare_outputs.R"
  Rscript "$BENCH/08_tables.R"
  # Free large backing files & raw/filtered VCFs for huge datasets while
  # keeping results/out/ (small, needed by 07_compare_outputs.R), timings.tsv,
  # and tables!
  rm -rf "$WORK/gt/$ds.gt" "$WORK/gt/$ds.bk" "$WORK/gt/$ds.rds" \
         "$WORK/hapbin_input/$ds."*
  if [ "$kind" = real ]; then
    rm -f "$WORK/raw/"*".$ds.vcf.gz" "$WORK/raw/"*".$ds.vcf.gz.tbi"
  fi
  rm -f "$WORK/filtered/$ds.vcf.gz" "$WORK/filtered/$ds.vcf.gz.tbi"
}

sync_results() {
  local label=$1
  local dest="$REPO/$RESULTS_IN_REPO" pushed=""
  mkdir -p "$dest/tables" "$dest/figures"
  cp -f "$WORK/results/timings.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/accuracy.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/accuracy_gensel.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/accuracy_crosstool.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/extension_timings.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/extension_tbar.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/mean_extension.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/filtered/sites.tsv" "$dest/" 2>/dev/null || true
  cp -f "$WORK/results/tables/"* "$dest/tables/" 2>/dev/null || true
  cp -f "$WORK/results/figures/"* "$dest/figures/" 2>/dev/null || true
  cp -f "$STATUS" "$dest/" 2>/dev/null || true
  {
    echo "date: $(date -Is)"
    echo "host: $(hostname)"
    echo "commit: $(git -C "$REPO" rev-parse HEAD)"
    echo "cpu: $(lscpu | grep 'Model name' | head -1)"
    echo "gcc: $(g++ --version | head -1)"
    echo "R: $(Rscript --version 2>&1 | head -1)"
    echo "threads: $THREADS"
  } > "$dest/machine_info.txt"
  if (cd "$REPO" && git pull --ff-only -q origin HEAD 2>/dev/null || true;
      git add "$RESULTS_IN_REPO" &&
      git diff --cached --quiet || (
        git commit -qm "benchmark: manica01 results ($label, $(date +%F))" &&
        git push -q origin HEAD
      )) >> "$LOGS/report.log" 2>&1; then
    pushed="$(cd "$REPO" && git rev-parse --abbrev-ref HEAD)@$(cd "$REPO" && git rev-parse --short HEAD)"
  fi
  printf '%s' "$pushed"
}

report() {
  trap - EXIT
  say "reporting (free $(free_gb)G)"
  local pushed
  pushed=$(sync_results "final")
  {
    echo "## $(date +%F): desktop benchmark run ($JOB)"
    echo
    echo "Pushed: ${pushed:-nothing (see $LOGS/report.log on manica01)}; results in \`$RESULTS_IN_REPO\`."
    echo
    cat "$STATUS"
  } > "$WORK/comment.md"
  gh api "repos/$ISSUE/comments" -F body=@"$WORK/comment.md" >> "$LOGS/report.log" 2>&1 ||
    say "could not post the comment; it is in $WORK/comment.md"
}

trap report EXIT
say "run started on $(hostname) at commit $(git -C "$REPO" rev-parse --short HEAD) (threads: $THREADS, free $(free_gb)G)"
if [ "$SKIP_IDLE_WAIT" != 1 ]; then
  say "waiting for machine idle (5-min load < $IDLE_LOAD)"
  if ! wait_idle; then say "never idle before $NO_START_AFTER: nothing run"; exit 0; fi
  say "machine idle (load $(load))"
fi

# ---- PRIORITY 1: PROFILE=ws (all 6 tools on small windows + fast tools on ws) ----
phase ws_filter_map   env PROFILE=ws bash -c "bash '$BENCH/02_filter.sh' && export FILT_DIR='$WORK/filtered' RAW_DIR='$WORK/raw' GMAP_SOURCE=beagle BENCH_DATASETS='chr19 xp_chr1 chr19_small xp_chr1_small' && Rscript '$BENCH/03_genetic_map.R' --all"
phase ws_tidygensel   env PROFILE=ws Rscript "$BENCH/06_run_tidygensel.R" all
phase ws_mean_ext     env PROFILE=ws Rscript "$BENCH/09b_mean_extension.R" datasets
phase ws_gensel       env PROFILE=ws bash "$BENCH/05d_run_gensel.sh"
phase ws_hapbin       env PROFILE=ws bash "$BENCH/05b_run_hapbin.sh"
phase ws_rehh         env PROFILE=ws Rscript "$BENCH/05c_run_rehh.R"
phase ws_selscan_fast env PROFILE=ws bash "$BENCH/05_run_selscan.sh" chr19_small xp_chr1_small scale_10k scale_50k xp_chr1
phase ws_selscan_c19  env PROFILE=ws bash "$BENCH/05_run_selscan.sh" chr19
# 09_extension.sh skips tidygensel without the gen_tibble, which the clean-up
# before the full datasets deletes: rebuild it if this phase runs again
phase ws_extension    env PROFILE=ws bash -c "{ [ -f '$WORK/gt/chr19_small.gt' ] || Rscript '$BENCH/06_run_tidygensel.R' build chr19_small; } && bash '$BENCH/09_extension.sh' chr19_small_nsl"
phase ws_selscan_swp  env PROFILE=ws bash "$BENCH/05_run_selscan.sh" sim_sweep
phase ws_ext_sweep    env PROFILE=ws EXT_REPS_SELSCAN=1 bash "$BENCH/09_extension.sh" sim_sweep_ihs
phase ws_accuracy_ss  env PROFILE=ws bash "$BENCH/05_run_selscan.sh" --accuracy
phase ws_accuracy_tg  env PROFILE=ws Rscript "$BENCH/06_run_tidygensel.R" accuracy
phase ws_tables       env PROFILE=ws bash -c "Rscript '$BENCH/07_compare_outputs.R' && Rscript '$BENCH/08_tables.R'"
if [ ! -e "$DONE/ws_push" ]; then
  pushed_ws=$(sync_results "ws+extension")
  touch "$DONE/ws_push"
  say "pushed ws+extension snapshot: ${pushed_ws:-none}"
fi

# ---- PRIORITY 2: remaining PROFILE=full datasets (one at a time to stay < 30 GB) ----
if [ "$RUN_FULL_BIG" = 1 ]; then
  # Free ws backing files (keep chr1 raw VCF for full chr1 and results/out for
  # 07_compare_outputs.R!) before big datasets
  if [ ! -e "$DONE/ws_cleanup_for_full" ]; then
    rm -rf "$WORK/gt/"*.bk "$WORK/gt/"*.gt "$WORK/gt/"*.rds \
           "$WORK/hapbin_input/"* \
           "$WORK/raw/nygc3202.chr19.vcf.gz"*
    touch "$DONE/ws_cleanup_for_full"
    say "cleaned ws intermediates before full-profile datasets (free $(free_gb)G)"
  fi
  phase full_scale_100k run_one_full_dataset scale_100k sim
  phase full_scale_500k run_one_full_dataset scale_500k sim
  phase full_chr10      run_one_full_dataset chr10 real
  phase full_chr6       run_one_full_dataset chr6 real
  phase full_chr1       run_one_full_dataset chr1 real
  phase full_neutral    run_one_full_dataset sim_neutral sim
fi

say "all phases finished"
