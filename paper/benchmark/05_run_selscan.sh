#!/usr/bin/env bash
# 05 - Run selscan on the filtered datasets, timing every run and recording
# its peak memory.
#
# Usage: bash 05_run_selscan.sh [--accuracy] [dataset ...]
#
# Timing (default): every selscan of TOOLS (selscan3 = v3.1.0, the latest
#   release, the only one in the default TOOLS; selscan32 = v3.2.0, whose
#   default algorithm is tidygensel's PBWT, if added to TOOLS; selscan21 = v2.1, the paper's
#   version, built by 01b_build_tools.sh, if added to TOOLS), over the cells of its grid (lib/common.sh grid_cells), with
#   REPS_<tool> repeats, VCF input (as in the paper), --trunc-ok (P_TRUNC_OK=1,
#   as the paper's command lines), each run capped at TIME_LIMIT_S.
# --accuracy: the extra, untimed runs of the accuracy comparison, once per
#   (dataset, statistic, phasing) and per --trunc-ok setting of ACC_TRUNC, at
#   ACC_THREADS threads, skipping those already done:
#     selscan3       v3.1.0, VCF input (as the timing runs)
#     selscan3_thap  IMPUTE input (--thap, the files of lib/impute.sh),
#                    phased statistics, only if ACC_THAP=1: selscan v3.0.1
#                    gave different XP results from VCF than from .hap/--thap
#                    input on the same data (plan.md section 6); v3.1.0 fixed
#                    its VCF reader
#     selscan203     v2.0.3, if RUN_SELSCAN203=1 (IMPUTE input for phased
#                    statistics, VCF for unphased)
#
# One row per run is appended to $RES_DIR/timings.tsv (lib/common.sh,
# TIMINGS_HEADER). `load_s` is selscan's own "Input file loaded in" (parsing
# the input) and `inner_s` its "Program took", both from its .log: the tables
# report the total and the scan alone (inner_s - load_s), since parsing the
# input is not something tidygensel does on every run (plan.md section 1).
#
# Outputs: $RES_DIR/out/<tool>/<tag>.<stat>.out (and .log), with
# tag = <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>; the first repeat of a
# cell is kept, later repeats overwrite scratch.<tag>. selscan v2.x writes its
# iHS and nSL outputs without a header and without the chr column.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
. "$BENCH_DIR/lib/impute.sh"
mkdirs

mode=timing
if [ "${1:-}" = "--accuracy" ]; then
  mode=accuracy
  shift
fi
wanted=("$@")
if [ ${#wanted[@]} -gt 0 ]; then DATASETS="${wanted[*]}"; fi

binary_of() {
  case $1 in
    selscan21) printf '%s' "$SELSCAN21" ;;
    selscan3 | selscan3_thap) printf '%s' "$SELSCAN3" ;;
    selscan32) printf '%s' "$SELSCAN32" ;;
    selscan203) printf '%s' "$SELSCAN203" ;;
    *) die "not a selscan: $1" ;;
  esac
}

# The selscan arguments common to every run; $1 = 1 for --trunc-ok.
common_args() {
  local args=(--cutoff "$P_CUTOFF" --maf "$P_MAF" --max-extend "$P_MAX_EXTEND"
    --max-extend-nsl "$P_MAX_EXTEND_NSL" --gap-scale "$P_GAP_SCALE"
    --max-gap "$P_MAX_GAP")
  if [ "$1" = 1 ]; then args+=(--trunc-ok); fi
  printf '%s\n' "${args[@]}"
}

# The input arguments of one dataset and statistic.
input_args() { # input_args <dataset> <stat> <vcf|thap>
  local name=$1 stat=$2 input=$3 args=() pops pop_a pop_b
  pops=$(dataset_field "$name" 5)
  pop_a=${pops%%,*}
  pop_b=${pops##*,}
  if [ "$input" = thap ]; then
    # IMPUTE files: one row per site; selscan then needs --map for every
    # statistic (with --pmap it uses the map's physical column)
    case $stat in
      xpehh | xpnsl)
        args=(--thap "$HB_DIR/$name.$pop_a.hap" --thap-ref "$HB_DIR/$name.$pop_b.hap"
          --map "$HB_DIR/$name.xpehh.map")
        ;;
      *) args=(--thap "$HB_DIR/$name.ihs.hap" --map "$HB_DIR/$name.ihs.map") ;;
    esac
    if [ "$MAP_MODE" = physical ]; then args+=(--pmap); fi
    printf '%s\n' "${args[@]}"
    return
  fi
  case $stat in
    xpehh | xpnsl)
      args=(--vcf "$(vcf_input "$name" "$pop_a")" --vcf-ref "$(vcf_input "$name" "$pop_b")")
      ;;
    *) args=(--vcf "$(vcf_input "$name")") ;;
  esac
  # nSL and XP-nSL never read a genetic map (selscan takes the positions from
  # the VCF); the others need one unless we are in physical ("--pmap") mode.
  case $stat in
    nsl | xpnsl) ;;
    *)
      if [ "$MAP_MODE" = physical ]; then
        args+=(--pmap)
      else
        args+=(--map "$(map_of "$name")")
      fi
      ;;
  esac
  printf '%s\n' "${args[@]}"
}

# Number of loci in a selscan output (v3 writes a header, v2.x iHS/nSL not).
count_scored() {
  awk 'NR == 1 && ($1 == "id" || $1 == "chr") { next } NF { n++ } END { print n + 0 }' "$1"
}

# run_one <role> <tool> <dataset> <stat> <phasing> <threads> <rep> <trunc> <vcf|thap>
run_one() {
  local role=$1 tool=$2 name=$3 stat=$4 phasing=$5 th=$6 rep=$7 trunc=$8 input=$9
  local bin tag out_dir out_base timefile
  bin=$(binary_of "$tool")
  [ -x "$bin" ] || [ "${DRY_RUN:-0}" = 1 ] || die "$tool not found at $bin (run 01_download.sh selscan / 01b_build_tools.sh)"
  tag=$(run_tag "$name" "$stat" "$phasing" "$trunc" "$th")
  out_dir=$(out_dir_of "$tool")
  mkdir -p "$out_dir"
  out_base="$out_dir/$tag"
  [ "$rep" = 1 ] || out_base="$out_dir/scratch.$tag"
  timefile="$LOG_DIR/$tool.$tag.r$rep.time"
  local -a args cargs
  mapfile -t args < <(input_args "$name" "$stat" "$input")
  mapfile -t cargs < <(common_args "$trunc")
  if [ "$phasing" = unphased ]; then cargs+=(--unphased); fi

  msg "$tool $tag rep $rep ($role, $input input)"
  local code=0
  # selscan's progress bar and messages go to $timefile.out (see run_timed)
  run_timed "$tag" "$timefile" -- \
    "$bin" "--$stat" "${args[@]}" "${cargs[@]}" \
    --threads "$th" --out "$out_base" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local load=NA total=NA n=NA
  if [ "$code" = 0 ]; then
    read -r load total < <(parse_selscan_log "${out_base}.${stat}.log")
    n=$(count_scored "${out_base}.${stat}.out")
    msg "  $(parse_time "$timefile" | cut -d' ' -f1) s, $n loci scored (load ${load} s)"
  else
    msg "  $(run_status "$code"); see $timefile.out and ${out_base}.${stat}.log"
  fi
  record_run "$role" "$tool" "$name" "$stat" "$phasing" "$th" "$rep" "$trunc" \
    "$code" "$timefile" "$load" "$total" "$n" "${out_base}.${stat}.out"
}

# Is there already an output of this (tool, dataset, stat, phasing, trunc),
# at any thread count?
have_output() { # have_output <tool> <dataset> <stat> <phasing> <trunc>
  local f
  for f in "$(out_dir_of "$1")/$2.$3.$4.tr$5".t*".$3.out"; do
    [ -s "$f" ] && return 0
  done
  return 1
}

if [ "$mode" = timing ]; then
  for tool in $TOOLS; do
    case $tool in selscan21 | selscan3 | selscan32) ;; *) continue ;; esac
    reps=$(reps_of "$tool")
    while IFS=$'\t' read -r name stat phasing th; do
      cell_reps=$reps
      if [ "${REPS_1T_LARGE:-0}" -gt 0 ] 2> /dev/null && [ "$th" = 1 ]; then
        case " $SMALL_DATASETS " in
          *" $name "*) ;;
          *) cell_reps=$REPS_1T_LARGE ;;
        esac
      fi
      for rep in $(seq 1 "$cell_reps"); do
        if [ "${DRY_RUN:-0}" != 1 ] && already_timed timing "$tool" "$name" "$stat" "$phasing" "$th" "$rep" "$P_TRUNC_OK"; then
          msg "have timing $tool $name.$stat.$phasing.tr$P_TRUNC_OK.t$th rep $rep (skipping)"
          continue
        fi
        run_one timing "$tool" "$name" "$stat" "$phasing" "$th" "$rep" "$P_TRUNC_OK" vcf
      done
    done < <(grid_cells "$tool")
  done
else
  acc_tools="selscan3"
  if [ "${ACC_THAP:-0}" = 1 ]; then acc_tools="$acc_tools selscan3_thap"; fi
  if [ "$RUN_SELSCAN203" = 1 ]; then acc_tools="$acc_tools selscan203"; fi
  for tool in $acc_tools; do
    # every cell of the full grid, once, at ACC_THREADS threads
    while IFS=$'\t' read -r name stat phasing; do
      input=vcf
      case $tool in
        selscan3_thap)
          [ "$phasing" = phased ] || continue # --thap is phased data
          input=thap
          ;;
        selscan203) [ "$phasing" = phased ] && input=thap ;;
      esac
      if [ "$input" = thap ]; then
        case $stat in xpehh | xpnsl) prepare_impute "$name" xpehh ;; *) prepare_impute "$name" ihs ;; esac
      fi
      for trunc in $ACC_TRUNC; do
        if have_output "$tool" "$name" "$stat" "$phasing" "$trunc"; then
          msg "have $tool $name.$stat.$phasing.tr$trunc"
          continue
        fi
        run_one accuracy "$tool" "$name" "$stat" "$phasing" "$ACC_THREADS" 1 "$trunc" "$input"
      done
    done < <(GRID_selscan3=full grid_cells selscan3 | cut -f1-3 | awk '!seen[$0]++')
  done
fi
msg "05_run_selscan ($mode): done; timings in $RES_DIR/timings.tsv"
