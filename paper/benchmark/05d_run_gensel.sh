#!/usr/bin/env bash
# 05d - Run gensel, the command-line front end of tidygensel, on the filtered
# datasets, timing every run and recording its peak memory.
#
# Usage: bash 05d_run_gensel.sh [dataset ...]
#
# gensel compiles the same C++ code as tidygensel (the kernel and the results
# layer), but reads VCF files, like selscan: it is timed on exactly the input
# selscan reads (the same VCF, or the same two VCFs for the cross-population
# statistics, `--vcf` and `--vcf-ref`), so its total time compares directly
# with selscan's, and it needs no one-off preparation (no gen_tibble).
#
# It runs the cells of GRID_gensel (default "full": every cell, like
# tidygensel), REPS_gensel times (default 2: like selscan, every run parses
# the VCF), with --trunc-ok (P_TRUNC_OK=1), each run capped at TIME_LIMIT_S.
#
# Parameters, the same as selscan's and tidygensel's (config.sh): --maf
# (single-population statistics only), --cutoff (all but nSL), --max-extend
# (P_MAX_EXTEND bp, or P_MAX_EXTEND_NSL loci for nSL and XP-nSL),
# --gap-scale, --max-gap, --trunc-ok, --unphased for the unphased cells (the
# VCFs are phased), --threads. The map: `--map` with MAP_MODE=genetic (iHS,
# iHH12, XP-EHH), `--pmap` with MAP_MODE=physical. gensel matches the map to
# the VCF by chromosome name and position, whereas 03_genetic_map.R writes the
# bare chromosome name (selscan reads the map row by row), so a copy with the
# VCF's chromosome names, <dataset>.gensel.map, is written once per dataset
# (the same genetic positions; a change of format, not timed).
#
# Times: `/usr/bin/time -v` measures the whole process. gensel prints the time
# of the scan of each chromosome ("[gensel] chromosome ...: ... (<s> s)", after
# the chromosome has been read), recorded as `inner_s` (the scan alone, which
# 08_tables.R reports as "scan"); its log's total minus the scan (parsing the
# VCF, standardising and writing the output) is recorded as `load_s`.
#
# Outputs: $RES_DIR/out/gensel/<tag>.<stat>.tsv (only the scored loci, its
# default) and .log, with tag = <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>;
# the first repeat of a cell is kept, later repeats overwrite scratch.<tag>.
# 07_compare_outputs.R checks that they are identical to tidygensel's.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs

wanted=("$@")
if [ ${#wanted[@]} -gt 0 ]; then DATASETS="${wanted[*]}"; fi

if [ "${DRY_RUN:-0}" != 1 ]; then
  [ -x "$GENSEL" ] || die "gensel not found at $GENSEL (run 01b_build_tools.sh gensel)"
fi

# The map of a dataset with the chromosome names of its VCF (sites.tsv and
# the selscan map have one row per site, in the same order).
gensel_map() { # gensel_map <dataset>
  local name=$1 out="$FILT_DIR/$1.gensel.map"
  if [ ! -s "$out" ] && [ "${DRY_RUN:-0}" != 1 ]; then
    local sites=$FILT_DIR/$name.sites.tsv map
    map=$(map_of "$name")
    [ "$(wc -l < "$sites")" = "$(wc -l < "$map")" ] ||
      die "$sites and $map have different numbers of sites"
    awk 'NR == FNR { c[FNR] = $1; next } { $1 = c[FNR]; print }' \
      "$sites" "$map" > "$out.part"
    mv "$out.part" "$out"
  fi
  printf '%s' "$out"
}

# run_one <dataset> <stat> <phasing> <threads> <rep> <trunc>
run_one() {
  local name=$1 stat=$2 phasing=$3 th=$4 rep=$5 trunc=$6
  local tag out_dir out_base timefile pops
  tag=$(run_tag "$name" "$stat" "$phasing" "$trunc" "$th")
  out_dir=$(out_dir_of gensel)
  mkdir -p "$out_dir"
  out_base="$out_dir/$tag"
  [ "$rep" = 1 ] || out_base="$out_dir/scratch.$tag"
  timefile="$LOG_DIR/gensel.$tag.r$rep.time"
  local -a args
  case $stat in
    xpehh | xpnsl)
      pops=$(dataset_field "$name" 5)
      args=(--vcf "$(vcf_input "$name" "${pops%%,*}")"
        --vcf-ref "$(vcf_input "$name" "${pops##*,}")")
      ;;
    *) args=(--vcf "$(vcf_input "$name")" --maf "$P_MAF") ;;
  esac
  case $stat in
    nsl | xpnsl) ;;
    *)
      if [ "$MAP_MODE" = physical ]; then
        args+=(--pmap)
      else
        args+=(--map "$(gensel_map "$name")")
      fi
      ;;
  esac
  case $stat in
    nsl) args+=(--max-extend "$P_MAX_EXTEND_NSL") ;;
    xpnsl) args+=(--cutoff "$P_CUTOFF" --max-extend "$P_MAX_EXTEND_NSL") ;;
    *) args+=(--cutoff "$P_CUTOFF" --max-extend "$P_MAX_EXTEND") ;;
  esac
  args+=(--gap-scale "$P_GAP_SCALE" --max-gap "$P_MAX_GAP")
  if [ "$trunc" = 1 ]; then args+=(--trunc-ok); fi
  if [ "$phasing" = unphased ]; then args+=(--unphased); fi

  msg "gensel $tag rep $rep"
  local code=0
  # gensel's progress lines (with the scan time of each chromosome) go to
  # its standard error, which run_timed collects into $timefile.out
  run_timed "$tag" "$timefile" -- \
    "$GENSEL" "$stat" "${args[@]}" --threads "$th" --out "$out_base" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local load=NA scan=NA n=NA out="${out_base}.${stat}.tsv"
  if [ "$code" = 0 ]; then
    read -r load scan < <(parse_gensel "$timefile.out" "${out_base}.${stat}.log")
    n=$(($(wc -l < "$out") - 1))
    msg "  $(parse_time "$timefile" | cut -d' ' -f1) s, $n loci scored (scan ${scan} s)"
  else
    msg "  $(run_status "$code"); see $timefile.out and ${out_base}.${stat}.log"
  fi
  record_run timing gensel "$name" "$stat" "$phasing" "$th" "$rep" "$trunc" \
    "$code" "$timefile" "$load" "$scan" "$n" "$out"
}

reps=$(reps_of gensel)
while IFS=$'\t' read -r name stat phasing th; do
  for rep in $(seq 1 "$reps"); do
    run_one "$name" "$stat" "$phasing" "$th" "$rep" "$P_TRUNC_OK"
  done
done < <(grid_cells gensel)
msg "05d_run_gensel: done; timings in $RES_DIR/timings.tsv"
