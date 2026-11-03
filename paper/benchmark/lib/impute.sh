# IMPUTE hap files (one row per site, one column per haplotype, 0/1
# separated by single spaces), written once per dataset with
# `bcftools convert --haplegendsample` (as the selscan 2.1 paper did for
# hapbin). Used by hapbin (05b_run_hapbin.sh) and by selscan's --thap input in
# the accuracy runs (05_run_selscan.sh --accuracy): selscan v3.0.1 gives
# different XP results from VCF input than from .hap/--thap input on the same
# data (plan.md section 6), so its accuracy is measured on both.
#
# For dataset <name>, in $HB_DIR ($BENCH_WORK/hapbin_input):
#   <name>.ihs.hap, .ihs.ids, .ihs.map      single population, MAF >= P_MAF
#                                           only (unless HAPBIN_PREFILTER=0)
#   <name>.<pop>.hap, .<pop>.ids            cross population, every site
#   <name>.xpehh.map
#   <name>.<stat>.done                      (stat = ihs | xpehh)
# With HAPBIN_FORMAT=hapbin, a binary .hapbin copy of each .hap is added.
#
# shellcheck shell=bash

HB_DIR=${HB_DIR:-$BENCH_WORK/hapbin_input}
HAPBIN_PREFILTER=${HAPBIN_PREFILTER:-1}

# The map of the sites listed in <ids file>, from the dataset's selscan map.
# With MAP_MODE=physical the genetic column becomes the position in Mb.
subset_map() { # subset_map <dataset> <ids file> <out.map>
  awk -v mode="$MAP_MODE" '
    NR == FNR { keep[$1] = 1; next }
    ($2 in keep) {
      g = (mode == "physical") ? sprintf("%.6f", $4 / 1e6) : $3
      print $1, $2, g, $4
    }' "$2" "$(map_of "$1")" > "$3"
}

# One VCF -> one hap file (and the IDs of its sites).
vcf_to_hap() { # vcf_to_hap <in.vcf.gz> <out prefix> [bcftools view filter...]
  local vcf=$1 prefix=$2
  shift 2
  if [ $# -gt 0 ]; then
    bcftools view --threads "$IO_THREADS" "$@" -Ou "$vcf" |
      bcftools convert --haplegendsample "$prefix" -
  else
    bcftools convert --haplegendsample "$prefix" "$vcf"
  fi
  bgzip -d -f "$prefix.hap.gz"
  bcftools view --threads "$IO_THREADS" "$@" -Ou "$vcf" |
    bcftools query -f '%ID\n' > "$prefix.ids"
  [ "$(wc -l < "$prefix.ids")" = "$(wc -l < "$prefix.hap")" ] ||
    die "hap file and site list of $prefix differ in length"
  if [ "$HAPBIN_FORMAT" = hapbin ]; then
    "$HAPBIN_BIN/hapbinconv" --hap "$prefix.hap" --out "$prefix.hapbin" > /dev/null
  fi
}

# The file hapbin reads for a prefix.
hap_file() {
  if [ "$HAPBIN_FORMAT" = hapbin ]; then printf '%s.hapbin' "$1"; else printf '%s.hap' "$1"; fi
}

# Prepare the IMPUTE inputs of one dataset (once), timed as statistic
# "prepare" of the tool hapbin (the one tool that needs them for timing).
prepare_impute() { # prepare_impute <dataset> <ihs|xpehh>
  local name=$1 stat=$2 prefix
  mkdir -p "$HB_DIR"
  local done_flag="$HB_DIR/$name.$stat.done"
  [ -f "$done_flag" ] && return 0
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: prepare the IMPUTE hap files of %s (%s)\n' "$name" "$stat" >&2
    return 0
  fi
  need bcftools
  msg "preparing the IMPUTE hap files of $name ($stat)"
  local timefile="$LOG_DIR/hapbin.prepare.$name.$stat.time" code=0
  local script="$HB_DIR/$name.$stat.prepare.sh"
  # the preparation runs as one command under run_timed
  {
    printf 'set -euo pipefail\n'
    declare -f die msg vcf_to_hap subset_map map_of
    printf 'IO_THREADS=%q; HAPBIN_FORMAT=%q; HAPBIN_BIN=%q; MAP_MODE=%q; FILT_DIR=%q\n' \
      "$IO_THREADS" "$HAPBIN_FORMAT" "$HAPBIN_BIN" "$MAP_MODE" "$FILT_DIR"
    case $stat in
      ihs)
        prefix="$HB_DIR/$name.ihs"
        if [ "$HAPBIN_PREFILTER" = 1 ]; then
          printf 'vcf_to_hap %q %q -q %q\n' "$(vcf_of "$name")" "$prefix" "$P_MAF:minor"
        else
          printf 'vcf_to_hap %q %q\n' "$(vcf_of "$name")" "$prefix"
        fi
        printf 'subset_map %q %q %q\n' "$name" "$prefix.ids" "$prefix.map"
        ;;
      xpehh)
        local pops pop
        pops=$(dataset_field "$name" 5)
        for pop in ${pops//,/ }; do
          printf 'vcf_to_hap %q %q\n' "$(vcf_of "$name" "$pop")" "$HB_DIR/$name.$pop"
        done
        pop=${pops%%,*}
        printf 'subset_map %q %q %q\n' "$name" "$HB_DIR/$name.$pop.ids" "$HB_DIR/$name.xpehh.map"
        ;;
    esac
  } > "$script"
  run_timed "prepare.$name" "$timefile" -- bash "$script" || code=$?
  record_run timing hapbin "$name" prepare NA 1 1 NA "$code" "$timefile" NA NA NA "$HB_DIR"
  [ "$code" = 0 ] || die "preparing the IMPUTE files of $name failed; see $timefile.out"
  touch "$done_flag"
}
