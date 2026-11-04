#!/usr/bin/env bash
# 05b - Run hapbin v1.3.0 (ihsbin for iHS, xpehhbin for XP-EHH), timing every
# run and recording its peak memory, as in the selscan 2.1 paper.
#
# Usage: bash 05b_run_hapbin.sh [dataset ...]
#
# hapbin implements phased iHS and XP-EHH only (no nSL, iHH12 or unphased
# statistics). It runs the cells of GRID_hapbin (default "small": the small
# datasets of the all-tools comparison; "paper": Tables 2, 5 and 6 of the
# paper), REPS_hapbin times, with OMP_NUM_THREADS threads, each run capped at
# TIME_LIMIT_hapbin (4 hours by default; plan.md section 7.3).
#
# Inputs (lib/impute.sh; prepared once per dataset, timed and recorded as
# statistic "prepare", like tidygensel's gen_tibble build):
#   * hap files in IMPUTE layout written by `bcftools convert
#     --haplegendsample` as in the paper (section S5), uncompressed (hapbin
#     does not read gzip); HAPBIN_FORMAT=hapbin adds a binary copy (hapbinconv)
#     which hapbin then reads instead.
#   * for iHS, the sites with MAF >= P_MAF only. hapbin has no equivalent of
#     selscan's --skip-low-freq (the default since selscan 2.0): it builds
#     haplotypes from every site of the file and applies --minmaf to the cores
#     only. Pre-filtering gives hapbin exactly the haplotypes selscan and
#     tidygensel use. (The paper pre-filtered only its 1 Gb neutral simulation,
#     and gave hapbin the full data otherwise; HAPBIN_PREFILTER=0 does that.)
#   * for XP-EHH, every site of the two population files (no MAF filter, as
#     for selscan and tidygensel), with --minmaf 0.
#   * the map: the same selscan map file restricted to the sites of the hap
#     file; with MAP_MODE=physical its genetic column is the position in Mb,
#     which is what selscan's --pmap does.
#
# Parameters: --cutoff P_CUTOFF, --minmaf P_MAF, --scale P_GAP_SCALE,
# --max-extend P_MAX_EXTEND, --binom (selscan's homozygosity estimator, as in
# the paper). Mismatches with selscan (plan.md section 4.5): no --max-gap
# (gaps are scaled, never cause a core to be skipped), no --trunc-ok (cores
# whose extension reaches the end of the chromosome are always dropped, so
# the outputs are tagged tr0), and the two loci at each end are never cores.
#
# hapbin v1.3.0's outputs: ihsbin "Location iHH_0 iHH_1 iHS 'Std iHS'" with
# iHS = ln(iHH_0/iHH_1); xpehhbin "Location iHH_A1 iHH_B1 iHH_P1 XPEHH" with
# XPEHH = ln(iHH_A1/iHH_B1). It prints "Calculations took <ms>ms" (the scan
# without reading the input), recorded as inner_s.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
. "$BENCH_DIR/lib/impute.sh"
mkdirs
# every run of this script is capped at hapbin's own limit
TIME_LIMIT_S=${TIME_LIMIT_hapbin:-$TIME_LIMIT_S}

wanted=("$@")
if [ ${#wanted[@]} -gt 0 ]; then DATASETS="${wanted[*]}"; fi
IHSBIN=$HAPBIN_BIN/ihsbin
XPEHHBIN=$HAPBIN_BIN/xpehhbin

if [ "${DRY_RUN:-0}" != 1 ]; then
  [ -x "$IHSBIN" ] && [ -x "$XPEHHBIN" ] || die "hapbin not found in $HAPBIN_BIN (run 01b_build_tools.sh hapbin)"
fi

run_one() { # run_one <dataset> <stat> <threads> <rep>
  local name=$1 stat=$2 th=$3 rep=$4
  local tag out_dir out timefile
  tag=$(run_tag "$name" "$stat" phased 0 "$th")
  out_dir=$(out_dir_of hapbin)
  mkdir -p "$out_dir"
  out="$out_dir/$tag.out"
  [ "$rep" = 1 ] || out="$out_dir/scratch.$tag.out"
  timefile="$LOG_DIR/hapbin.$tag.r$rep.time"
  local -a cmd
  local common=(--cutoff "$P_CUTOFF" --scale "$P_GAP_SCALE"
    --max-extend "$P_MAX_EXTEND" --binom)
  case $stat in
    ihs)
      cmd=("$IHSBIN" --hap "$(hap_file "$HB_DIR/$name.ihs")"
        --map "$HB_DIR/$name.ihs.map" --minmaf "$P_MAF" "${common[@]}" --out "$out")
      ;;
    xpehh)
      local pops
      pops=$(dataset_field "$name" 5)
      cmd=("$XPEHHBIN" --hapA "$(hap_file "$HB_DIR/$name.${pops%%,*}")"
        --hapB "$(hap_file "$HB_DIR/$name.${pops##*,}")"
        --map "$HB_DIR/$name.xpehh.map" --minmaf 0 "${common[@]}" --out "$out")
      ;;
    *) die "hapbin does not implement $stat" ;;
  esac
  msg "hapbin $tag rep $rep"
  local code=0
  # hapbin's threads are OpenMP threads (the paper: export OMP_NUM_THREADS=16)
  export OMP_NUM_THREADS=$th
  run_timed "$tag" "$timefile" -- "${cmd[@]}" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local inner=NA n=NA
  if [ "$code" = 0 ]; then
    inner=$(awk '/Calculations took/ { v = $3; sub(/ms$/, "", v); printf "%.3f", v / 1000 }' "$timefile.out")
    n=$(($(wc -l < "$out") - 1))
  fi
  record_run timing hapbin "$name" "$stat" phased "$th" "$rep" 0 "$code" \
    "$timefile" NA "${inner:-NA}" "$n" "$out"
}

while IFS=$'\t' read -r name stat phasing th; do
  prepare_impute "$name" "$stat"
  for rep in $(seq 1 "$(reps_of hapbin)"); do
    run_one "$name" "$stat" "$th" "$rep"
  done
done < <(grid_cells hapbin)
msg "05b_run_hapbin: done; timings in $RES_DIR/timings.tsv"
