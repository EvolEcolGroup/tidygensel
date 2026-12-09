#!/usr/bin/env bash
# Regenerate the map-dependent tidygensel outputs (iHS, iHH12, XP-EHH) of the
# December 2026 benchmark with tidygensel 0.0.0.9002, whose
# read_genetic_map() reads the genetic positions of the map files as gensel
# and selscan do (strtod()); the December run read them with
# data.table::fread(), which misread about 0.03% of them by one unit in the
# last place (dev_notes/memcheck_2026-12.md).
#
# Run on manica01 on 9 December 2026 at commit 9db3271, with
# read_genetic_map() exported; it was then made internal, and the
# benchmark adds the maps with gt_add_genetic_dist() (same reader), so the
# check below calls tidygensel:::read_genetic_map().
#
# Untimed: the timings of the December run stand, since reading the map does
# not change the speed of the scans. nSL and XP-nSL do not use the map, and
# the outputs of gensel and selscan are kept as they are.
#
# Every input is kept for future runs: the downloaded and filtered VCFs, the
# simulations and the gen_tibbles of all 13 datasets. The outputs it replaces
# are copied to results/out/tidygensel_0.0.0.9001/, and the library's
# tidygensel 0.0.0.9001 to rlib_tidygensel_0.0.0.9001/.
#
# Run on manica01, in tmux, from a checkout of this branch:
#   tmux new -d -s tgrerun "bash ~/git/tidygensel_maprerun/dev_notes/benchmark/rerun_map.sh"
# Each step leaves a flag in $WORK/rerun_map/done: a rerun skips what is done.
set -uo pipefail

# ---- CONFIG (as run_desktop.sh) ----------------------------------------------
REPO=${REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}
WORK=${WORK:-$HOME/project_temp/claude/tidygensel/bench}
CONDA_BIN=${CONDA_BIN:-$HOME/project_temp/claude/tidygensel/conda_env/bin}
RLIB=${RLIB:-$HOME/project_temp/claude/tidygensel/rlib}
RESULTS_IN_REPO=${RESULTS_IN_REPO:-dev_notes/benchmark/desktop_2026-12}
CPUS=${CPUS:-8-23}  # untimed runs: the E-cores, leaving the P-cores free
THREADS="1 16"
unset OMP_NUM_THREADS OMP_THREAD_LIMIT

export PATH="$CONDA_BIN:$PATH"
export TMPDIR="$HOME/project_temp/claude/tidygensel/rtmp"
export BENCH_WORK="$WORK"
export TG_LIB="$RLIB"
export REHH_LIB="$RLIB"
export GENSEL_CORE_DIR="$REPO/src"
export PYTHON="$CONDA_BIN/python"
export THREADS
export IO_THREADS=4

BENCH="$REPO/paper/benchmark"
R_DIR="$WORK/rerun_map"
STATUS="$R_DIR/status.md"
DONE="$R_DIR/done"
LOGS="$R_DIR/logs"
OUT="$WORK/results/out/tidygensel"
OLD_OUT="$WORK/results/out/tidygensel_0.0.0.9001"
mkdir -p "$DONE" "$LOGS" "$TMPDIR"

# the datasets, with the profile and the kind of input they were run with
WS_DATASETS="chr19_small xp_chr1_small scale_10k scale_50k xp_chr1 chr19 sim_sweep"
REAL_DATASETS="chr10 chr6 chr1"
SIM_DATASETS="scale_100k scale_500k sim_neutral"
# ------------------------------------------------------------------------------

say() { echo "- $(date '+%a %d %b %H:%M'): $*" | tee -a "$STATUS"; }

# run a step once, logging its output; a failed step stops the run
step() {
  local name=$1
  shift
  [ -e "$DONE/$name" ] && return 0
  say "start $name"
  local t0=$SECONDS
  if "$@" >> "$LOGS/$name.log" 2>&1; then
    touch "$DONE/$name"
    say "done $name ($(( (SECONDS - t0) / 60 )) min)"
  else
    say "FAILED $name, see rerun_map/logs/$name.log"
    exit 1
  fi
}

# tidygensel 0.0.0.9002 in the benchmark's library, keeping 0.0.0.9001
install_tidygensel() {
  if [ ! -d "$RLIB/../rlib_tidygensel_0.0.0.9001/tidygensel" ]; then
    mkdir -p "$RLIB/../rlib_tidygensel_0.0.0.9001"
    cp -a "$RLIB/tidygensel" "$RLIB/../rlib_tidygensel_0.0.0.9001/"
  fi
  R_LIBS="$RLIB" taskset -c "$CPUS" R CMD INSTALL --preclean \
    --library="$RLIB" "$REPO" || return 1
  Rscript -e ".libPaths(c('$RLIB', .libPaths()));
    v <- packageVersion('tidygensel'); print(v);
    stopifnot(v >= '0.0.0.9002')"
}

# copy the outputs that this run replaces, and sites.tsv, which 02_filter.sh
# and 04_simulate.py append to
backup_outputs() {
  mkdir -p "$OLD_OUT"
  for f in "$OUT"/*.ihs.*.rds "$OUT"/*.ihh12.*.rds "$OUT"/*.xpehh.*.rds; do
    case $(basename "$f") in scratch.*) continue ;; esac
    cp --update=none "$f" "$OLD_OUT/" || return 1
  done
  cp --update=none "$WORK/filtered/sites.tsv" "$R_DIR/sites.tsv.before"
  ls "$OLD_OUT" | wc -l
}

# checksums of the files of a dataset that the gensel and selscan outputs
# depend on: rebuilding its input must give the same sites and map
checksums() {
  local ds=$1
  (cd "$WORK/filtered" && md5sum "$ds.map" "$ds.sites.tsv" 2>/dev/null)
}

# a real dataset: download, filter and map it again, keeping the files
prepare_real() {
  local ds=$1
  checksums "$ds" > "$R_DIR/$ds.md5.before"
  export PROFILE=full DATASETS="$ds"
  bash "$BENCH/01_download.sh" vcf || return 1
  bash "$BENCH/02_filter.sh" "$ds" || return 1
  FILT_DIR="$WORK/filtered" RAW_DIR="$WORK/raw" GMAP_SOURCE=beagle \
    BENCH_DATASETS="$ds" Rscript "$BENCH/03_genetic_map.R" --all || return 1
  checksums "$ds" > "$R_DIR/$ds.md5.after"
  diff "$R_DIR/$ds.md5.before" "$R_DIR/$ds.md5.after"
}

# a simulated dataset: simulate it again with the same seed (as
# run_desktop.sh), keeping the files
prepare_sim() {
  local ds=$1 args
  checksums "$ds" > "$R_DIR/$ds.md5.before"
  case "$ds" in
    sim_neutral) args="neutral --name sim_neutral" ;;
    scale_*) n=${ds#scale_}; n=${n%k}; args="scale --haplotypes $((n * 1000)) --name $ds" ;;
    *) echo "unknown sim dataset $ds"; return 1 ;;
  esac
  export PROFILE=full DATASETS="$ds"
  # shellcheck disable=SC2086
  "$PYTHON" -I "$BENCH/04_simulate.py" $args \
    --out-dir "$WORK/filtered" --raw-dir "$WORK/sim" --maf 0.05 \
    --io-threads 4 --seed 20251103 || return 1
  checksums "$ds" > "$R_DIR/$ds.md5.after"
  diff "$R_DIR/$ds.md5.before" "$R_DIR/$ds.md5.after"
}

# the gen_tibble of a dataset (untimed), and a check that its genetic
# positions are those of read_genetic_map()
build_gt() {
  local ds=$1 profile=$2
  # gt_save() does not overwrite: it would write <ds>_v2.* beside an
  # existing gen_tibble, and the scans load <ds>.gt
  rm -f "$WORK/gt/$ds".gt "$WORK/gt/$ds".bk "$WORK/gt/$ds".rds \
    "$WORK/gt/${ds}"_v[0-9]*.gt "$WORK/gt/${ds}"_v[0-9]*.bk \
    "$WORK/gt/${ds}"_v[0-9]*.rds
  PROFILE=$profile DATASETS="$ds" taskset -c "$CPUS" \
    Rscript "$BENCH/06_run_tidygensel.R" --worker build "$ds" || return 1
  Rscript -e "
    .libPaths(c('$RLIB', .libPaths()))
    x <- tidypopgen::gt_load('$WORK/gt/$ds.gt')
    m <- tidygensel:::read_genetic_map('$WORK/filtered/$ds.map')
    loci <- tidypopgen::show_loci(x)
    stopifnot(nrow(m) == nrow(loci), identical(m\$genetic_dist, loci\$genetic_dist))
    cat('$ds: genetic positions identical to read_genetic_map() at',
      nrow(loci), 'loci\n')"
}

# the map-dependent outputs of a dataset, each with the threads and the
# truncation setting of the run that wrote it
rerun_outputs() {
  local ds=$1 profile=$2 f base stat phasing tr th n=0
  for f in "$OLD_OUT/$ds".ihs.*.rds "$OLD_OUT/$ds".ihh12.*.rds \
           "$OLD_OUT/$ds".xpehh.*.rds; do
    [ -e "$f" ] || continue
    base=$(basename "$f" .rds)
    # <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>
    IFS=. read -r _ stat phasing tr th <<< "$base"
    PROFILE=$profile DATASETS="$ds" OMP_PROC_BIND=close OMP_PLACES=cores \
      taskset -c "$CPUS" Rscript "$BENCH/06_run_tidygensel.R" --worker scan \
      "$ds" "$stat" "$phasing" "${th#t}" "${tr#tr}" "$OUT/$base.rds" ||
      return 1
    echo "$base"
    n=$((n + 1))
  done
  [ "$n" -gt 0 ] || { echo "no outputs to rerun for $ds"; return 1; }
}

# comparisons and tables, as at the end of run_desktop.sh's last phase
tables() {
  # the rebuilt inputs appended their rows to sites.tsv again: put back the
  # December file before the tables read it (the new rows are kept beside
  # it, for the record)
  [ -e "$R_DIR/sites.tsv.after" ] ||
    cp "$WORK/filtered/sites.tsv" "$R_DIR/sites.tsv.after"
  cp "$R_DIR/sites.tsv.before" "$WORK/filtered/sites.tsv"
  export PROFILE=full DATASETS=sim_neutral
  taskset -c "$CPUS" Rscript "$BENCH/07_compare_outputs.R" || return 1
  taskset -c "$CPUS" Rscript "$BENCH/08_tables.R" || return 1
}

# copy the summaries into the repository (as run_desktop.sh's sync_results,
# but leaving machine_info.txt, which describes the timed run), commit and
# push them to this branch
sync_results() {
  local dest="$REPO/$RESULTS_IN_REPO"
  mkdir -p "$dest/tables" "$dest/figures"
  cp -f "$WORK/results/accuracy.tsv" "$WORK/results/accuracy_gensel.tsv" \
    "$WORK/results/accuracy_crosstool.tsv" "$dest/"
  cp -f "$WORK/results/tables/"* "$dest/tables/"
  cp -f "$WORK/results/figures/"* "$dest/figures/"
  cp -f "$STATUS" "$dest/rerun_map_status.md"
  {
    echo "date: $(date -Is)"
    echo "host: $(hostname)"
    echo "commit: $(git -C "$REPO" rev-parse HEAD)"
    echo "tidygensel: $(Rscript -e ".libPaths(c('$RLIB', .libPaths())); cat(as.character(packageVersion('tidygensel')))")"
    echo "what: map-dependent tidygensel outputs (iHS, iHH12, XP-EHH) regenerated, untimed"
  } > "$dest/rerun_map_info.txt"
  cd "$REPO" && git add "$RESULTS_IN_REPO" &&
    { git diff --cached --quiet ||
      git commit -qm "benchmark: tidygensel outputs with the genetic positions read by read_genetic_map() ($(date +%F))"; } &&
    git push -q origin HEAD
}

say "rerun started on $(hostname) at commit $(git -C "$REPO" rev-parse --short HEAD)"
step install install_tidygensel
step backup backup_outputs
for ds in $WS_DATASETS; do
  step "build_$ds" build_gt "$ds" ws
  step "rerun_$ds" rerun_outputs "$ds" ws
done
for ds in $REAL_DATASETS; do
  step "prepare_$ds" prepare_real "$ds"
  step "build_$ds" build_gt "$ds" full
  step "rerun_$ds" rerun_outputs "$ds" full
done
for ds in $SIM_DATASETS; do
  step "prepare_$ds" prepare_sim "$ds"
  step "build_$ds" build_gt "$ds" full
  step "rerun_$ds" rerun_outputs "$ds" full
done
step tables tables
step sync sync_results
say "all steps finished (free $(df -BG --output=avail "$WORK" | tail -1 | tr -d ' G')G)"
