#!/usr/bin/env bash
# 09 - Cost per core vs mean extension (T_bar) experiment (Figure: cost vs
# extent of EHH, @fig-extension in paper/tidygensel_mbe.qmd).
#
# Varies max_extend on one dataset with 1 thread (pinned when PIN_CPUS_1 is
# set) for selscan v2.1.1, selscan v3.0.1, gensel, and tidygensel:
#   1. phased iHS on sim_sweep (default cutoff 0.05): max_extend in bp
#      (50 kb .. 5 Mb), where haplotypes around the sweep extend far;
#   2. phased nSL on chr19_small (cutoff 0 for all tools, including --cutoff 0
#      for selscan v3.0.1 so its nSL cutoff bug does not fire): max_extend in
#      loci (10 .. 1000), varying T_bar directly over two orders of magnitude
#      on real 1000 Genomes LD.
#
# Usage: bash 09_extension.sh [sim_sweep_ihs] [chr19_small_nsl]
#   (default: both)
#
# Writes $RES_DIR/extension_timings.tsv and $RES_DIR/extension_tbar.tsv.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs

EXT_REPS=${EXT_REPS:-3}
EXT_REPS_SELSCAN=${EXT_REPS_SELSCAN:-2}
EXT_TIMINGS="$RES_DIR/extension_timings.tsv"
if [ ! -s "$EXT_TIMINGS" ]; then
  printf 'experiment\ttool\tversion\tdataset\tstat\tphasing\tmax_extend\tthreads\trep\tstatus\twall_s\tanon_kb\tmaxrss_kb\tload_s\tinner_s\tn_scored\n' \
    > "$EXT_TIMINGS"
fi

record_ext() {
  local exp=$1 tool=$2 ver=$3 ds=$4 stat=$5 ph=$6 me=$7 th=$8 rep=$9 code=${10} tf=${11} load=${12} inner=${13} n=${14}
  local status wall maxrss cpu anon file
  status=$(run_status "$code")
  read -r wall maxrss cpu < <(parse_time "$tf")
  local _rss_s _nsamp
  read -r _rss_s anon file _nsamp < <(cat "$tf.mem" 2> /dev/null || echo "0 0 0 0")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
    "$exp" "$tool" "$ver" "$ds" "$stat" "$ph" "$me" "$th" "$rep" "$status" \
    "$wall" "$anon" "$maxrss" "$load" "$inner" "$n" >> "$EXT_TIMINGS"
}

gensel_map_for() {
  local name=$1 out="$FILT_DIR/$1.gensel.map"
  if [ ! -s "$out" ]; then
    awk 'NR == FNR { c[FNR] = $1; next } { $1 = c[FNR]; print }' \
      "$FILT_DIR/$name.sites.tsv" "$(map_of "$name")" > "$out.part"
    mv "$out.part" "$out"
  fi
  printf '%s' "$out"
}

# Run one (experiment, dataset, stat, max_extend) across selscan21, selscan3,
# gensel, tidygensel at 1 thread.
run_point() {
  local exp=$1 ds=$2 stat=$3 me=$4
  local th=1
  local tmp_out="$RES_DIR/out/extension"
  mkdir -p "$tmp_out"
  local vcf map gmap
  vcf=$(vcf_input "$ds")
  map=$(map_of "$ds")
  gmap=$(gensel_map_for "$ds")

  # --- the selscans of TOOLS (selscan3; selscan32 and selscan21 if added) ---
  for tool in selscan21 selscan3 selscan32; do
    case " $TOOLS " in *" $tool "*) ;; *) continue ;; esac
    local bin ver
    case $tool in
      selscan21) bin=$SELSCAN21 ;;
      selscan32) bin=$SELSCAN32 ;;
      *) bin=$SELSCAN3 ;;
    esac
    [ -x "$bin" ] || continue
    ver=$(tool_version "$tool")
    local -a args=(--vcf "$vcf" --maf "$P_MAF" --gap-scale "$P_GAP_SCALE"
      --max-gap "$P_MAX_GAP" --trunc-ok --threads "$th")
    if [ "$stat" = ihs ]; then
      args+=(--ihs --cutoff "$P_CUTOFF" --max-extend "$me")
      if [ "$MAP_MODE" = physical ]; then args+=(--pmap); else args+=(--map "$map"); fi
    else
      # Pass --cutoff 0 explicitly so that selscan v3.0.1, if run, does not
      # apply its 0.05 cutoff bug to phased nSL. v3.1.0 has no nSL cutoff and
      # refuses --cutoff 0 ("EHH cut off must be > 0 and < 1"): every one of
      # its runs failed on 8 December 2026, so it gets no --cutoff (nor
      # does v3.2.0).
      args+=(--nsl --max-extend-nsl "$me")
      case $tool in selscan3 | selscan32) ;; *) args+=(--cutoff 0) ;; esac
    fi
    for rep in $(seq 1 "$EXT_REPS_SELSCAN"); do
      local tag="ext.${exp}.${tool}.me${me}.t${th}"
      local tf="$LOG_DIR/${tag}.r${rep}.time"
      local ob="$tmp_out/${tag}"
      msg "$exp $tool max_extend=$me rep=$rep"
      local code=0
      run_timed "$tag" "$tf" -- "$bin" "${args[@]}" --out "$ob" || code=$?
      local load=NA inner=NA n=NA outf="${ob}.${stat}.out"
      if [ "$code" = 0 ] && [ -s "$outf" ]; then
        read -r load inner < <(parse_selscan_log "$ob.$stat.log")
        n=$(awk 'NR == 1 && ($1 == "id" || $1 == "chr") { next } NF { c++ } END { print c + 0 }' "$outf")
        rm -f "$outf" "$ob.$stat.log"
      fi
      record_ext "$exp" "$tool" "$ver" "$ds" "$stat" phased "$me" "$th" "$rep" \
        "$code" "$tf" "$load" "$inner" "$n"
    done
  done

  # --- gensel ---
  if [ -x "$GENSEL" ] && [[ " $TOOLS " == *" gensel "* ]]; then
    local ver
    ver=$(tool_version gensel)
    local -a gargs=(--vcf "$vcf" --maf "$P_MAF" --gap-scale "$P_GAP_SCALE"
      --max-gap "$P_MAX_GAP" --trunc-ok --threads "$th")
    if [ "$stat" = ihs ]; then
      gargs+=(--cutoff "$P_CUTOFF" --max-extend "$me")
      if [ "$MAP_MODE" = physical ]; then gargs+=(--pmap); else gargs+=(--map "$gmap"); fi
    else
      gargs+=(--max-extend "$me")
    fi
    for rep in $(seq 1 "$EXT_REPS"); do
      local tag="ext.${exp}.gensel.me${me}.t${th}"
      local tf="$LOG_DIR/${tag}.r${rep}.time"
      local ob="$tmp_out/${tag}"
      msg "$exp gensel max_extend=$me rep=$rep"
      local code=0
      run_timed "$tag" "$tf" -- "$GENSEL" "$stat" "${gargs[@]}" --out "$ob" || code=$?
      local load=NA inner=NA n=NA outf="${ob}.${stat}.tsv"
      if [ "$code" = 0 ] && [ -s "$outf" ]; then
        read -r load inner < <(parse_gensel "$tf.out" "${ob}.${stat}.log")
        n=$(($(wc -l < "$outf") - 1))
        rm -f "$outf" "${ob}.${stat}.log"
      fi
      record_ext "$exp" gensel "$ver" "$ds" "$stat" phased "$me" "$th" "$rep" \
        "$code" "$tf" "$load" "$inner" "$n"
    done
  fi

  # --- tidygensel ---
  local gt_file="$GT_DIR/${ds}.gt"
  if [ -f "$gt_file" ] && [[ " $TOOLS " == *" tidygensel "* ]]; then
    local tg_ver
    tg_ver=$("$RSCRIPT" -e "if (nzchar('$TG_LIB')) .libPaths(c('$TG_LIB', .libPaths())); cat(as.character(packageVersion('tidygensel')))")
    for rep in $(seq 1 "$EXT_REPS"); do
      local tag="ext.${exp}.tidygensel.me${me}.t${th}"
      local tf="$LOG_DIR/${tag}.r${rep}.time"
      msg "$exp tidygensel max_extend=$me rep=$rep"
      local code=0
      run_timed "$tag" "$tf" -- "$RSCRIPT" -e "
        if (nzchar('$TG_LIB')) .libPaths(c('$TG_LIB', .libPaths()))
        suppressMessages(library(tidygensel))
        t0 <- proc.time()[['elapsed']]
        x <- tidypopgen::gt_load('$gt_file')
        t1 <- proc.time()[['elapsed']]
        res <- if ('$stat' == 'ihs') {
          loci_ihs(x, maf = $P_MAF, cutoff = $P_CUTOFF, max_extend = $me,
            gap_scale = $P_GAP_SCALE, max_gap = $P_MAX_GAP,
            trunc_ok = TRUE, map = '$MAP_MODE', phased = TRUE, n_cores = 1L)
        } else {
          loci_nsl(x, maf = $P_MAF, max_extend = $me,
            gap_scale = $P_GAP_SCALE, max_gap = $P_MAX_GAP,
            trunc_ok = TRUE, phased = TRUE, n_cores = 1L)
        }
        t2 <- proc.time()[['elapsed']]
        cat(sprintf('EXT_RESULT\t%.6f\t%.6f\t%d\n', t1 - t0, t2 - t1, sum(res\$status == 'ok')))
      " || code=$?
      local load=NA inner=NA n=NA
      if [ "$code" = 0 ]; then
        read -r _ load inner n < <(grep '^EXT_RESULT' "$tf.out" | tail -1)
      fi
      record_ext "$exp" tidygensel "$tg_ver" "$ds" "$stat" phased "$me" "$th" "$rep" \
        "$code" "$tf" "$load" "$inner" "$n"
    done
  fi
}

which_exp=("$@")
[ ${#which_exp[@]} -gt 0 ] || which_exp=(sim_sweep_ihs chr19_small_nsl)

for exp in "${which_exp[@]}"; do
  case "$exp" in
    sim_sweep_ihs)
      grid="50000,100000,250000,500000,1000000,2000000,5000000"
      "$RSCRIPT" "$BENCH_DIR/09b_mean_extension.R" grid sim_sweep ihs phased "$grid" "$P_CUTOFF"
      IFS=',' read -ra vals <<< "$grid"
      for me in "${vals[@]}"; do
        run_point sim_sweep_ihs sim_sweep ihs "$me"
      done
      ;;
    chr19_small_nsl)
      grid="10,25,50,100,250,500,1000"
      "$RSCRIPT" "$BENCH_DIR/09b_mean_extension.R" grid chr19_small nsl phased "$grid" 0
      IFS=',' read -ra vals <<< "$grid"
      for me in "${vals[@]}"; do
        run_point chr19_small_nsl chr19_small nsl "$me"
      done
      ;;
    *) die "unknown experiment: $exp" ;;
  esac
done

msg "09_extension: done; wrote $EXT_TIMINGS"
