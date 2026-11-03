#!/usr/bin/env bash
# 05 - Run selscan v3.0.1 on the filtered datasets, timing every run and
# recording its peak memory.
#
# Usage: bash 05_run_selscan.sh [dataset ...]      (default: the whole profile)
#   STATS, PHASINGS, THREADS, REPS, MAP_MODE come from config.sh.
#
# One row per run is appended to $RES_DIR/timings.tsv:
# tool version dataset stat phasing threads rep map wall_s maxrss_kb
#   anon_kb file_kb cpu_pct load_s inner_s n_scored out
# `load_s` is selscan's own "Input file loaded in" (parsing the VCF) and
# `inner_s` its "Program took", both from its .log. Parsing the VCF is not
# part of what tidygensel does: tidygensel reads an existing gen_tibble, built
# once by 06_run_tidygensel.R and timed separately (where `load_s` is the time
# to open the gen_tibble and `inner_s` the scan itself). Reporting both the
# total and the total minus the load keeps the comparison honest in both
# directions (plan.md section 6).
#
# The output of the *first* repeat is kept for 07_compare_outputs.R; later
# repeats overwrite a scratch file.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs

TIMINGS=$RES_DIR/timings.tsv
HEADER=$'tool\tversion\tdataset\tstat\tphasing\tthreads\trep\tmap\twall_s\tmaxrss_kb\tanon_kb\tfile_kb\tcpu_pct\tload_s\tinner_s\tn_scored\tout'

[ -x "$SELSCAN" ] || [ "${DRY_RUN:-0}" = 1 ] || die "selscan not found at $SELSCAN (run 01_download.sh selscan)"

# The selscan arguments common to every run.
common_args() {
  local args=(--cutoff "$P_CUTOFF" --maf "$P_MAF" --max-extend "$P_MAX_EXTEND"
    --max-extend-nsl "$P_MAX_EXTEND_NSL" --gap-scale "$P_GAP_SCALE"
    --max-gap "$P_MAX_GAP")
  [ "$P_TRUNC_OK" = 1 ] && args+=(--trunc-ok)
  printf '%s\n' "${args[@]}"
}

# The input arguments of one dataset and statistic.
input_args() { # input_args <dataset> <stat>
  local name=$1 stat=$2 args=() pops pop_a pop_b
  pops=$(dataset_field "$name" 5)
  case $stat in
    xpehh | xpnsl)
      pop_a=${pops%%,*}
      pop_b=${pops##*,}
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

run_one() { # run_one <dataset> <stat> <phasing> <threads> <rep>
  local name=$1 stat=$2 phasing=$3 th=$4 rep=$5
  local tag="$name.$stat.$phasing.t$th"
  local out_base="$RES_DIR/selscan/$tag"
  [ "$rep" = 1 ] || out_base="$RES_DIR/selscan/scratch.$tag"
  mkdir -p "$RES_DIR/selscan"
  local timefile="$LOG_DIR/selscan.$tag.r$rep.time"
  local -a args
  mapfile -t args < <(input_args "$name" "$stat")
  local -a cargs
  mapfile -t cargs < <(common_args)
  [ "$phasing" = unphased ] && cargs+=(--unphased)

  msg "selscan $tag rep $rep"
  local status=0
  # selscan's progress bar and messages go to $timefile.out (see run_timed)
  run_timed "$tag" "$timefile" -- \
    "$SELSCAN" "--$stat" "${args[@]}" "${cargs[@]}" \
    --threads "$th" --out "$out_base" || status=$?
  if [ "${DRY_RUN:-0}" = 1 ]; then return 0; fi
  if [ "$status" != 0 ]; then
    msg "FAILED (status $status); see $timefile.out and ${out_base}.${stat}.log"
    record "$TIMINGS" "$HEADER" selscan "$SELSCAN_VERSION" "$name" "$stat" \
      "$phasing" "$th" "$rep" "$MAP_MODE" NA NA NA NA NA NA NA FAILED
    return 0
  fi
  local wall rss cpu rss_s anon file nsamp load total n
  read -r wall rss cpu < <(parse_time "$timefile")
  read -r rss_s anon file nsamp < <(cat "$timefile.mem" 2> /dev/null || echo "0 0 0 0")
  read -r load total < <(parse_selscan_log "${out_base}.${stat}.log")
  n=$(( $(wc -l < "${out_base}.${stat}.out") - 1 ))
  record "$TIMINGS" "$HEADER" selscan "$SELSCAN_VERSION" "$name" "$stat" \
    "$phasing" "$th" "$rep" "$MAP_MODE" "$wall" "$rss" "$anon" "$file" "$cpu" \
    "$load" "$total" "$n" "${out_base}.${stat}.out"
  msg "  ${wall}s, $((rss / 1024)) MB, $n loci scored (load ${load}s)"
}

wanted=("$@")
while IFS=$'\t' read -r name kind release chrom samples stats profile rest; do
  if [ ${#wanted[@]} -gt 0 ]; then
    case " ${wanted[*]} " in *" $name "*) ;; *) continue ;; esac
  fi
  for stat in $STATS; do
    dataset_has_stat "$name" "$stat" || continue
    for phasing in $PHASINGS; do
      # iHH12 is defined for phased data only
      if [ "$stat" = ihh12 ] && [ "$phasing" = unphased ]; then continue; fi
      for th in $THREADS; do
        for rep in $(seq 1 "$REPS"); do
          run_one "$name" "$stat" "$phasing" "$th" "$rep"
        done
      done
    done
  done
done < <(dataset_rows)
msg "05_run_selscan: done; timings in $TIMINGS"
