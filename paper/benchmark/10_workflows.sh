#!/usr/bin/env bash
# 10 - Time two analyses as users run them, on one whole chromosome, where
# the scans rather than the reading of the input are the work:
#
#   pop  iHS and nSL in each population: the 26 populations of the 1000
#        Genomes samples, 74 to 179 individuals each in the NYGC set of
#        3,202 (as in the selection browsers built on these data)
#   xp   XP-EHH between every pair of continental groups: AFR, AMR, EAS,
#        EUR and SAS, 490 to 893 individuals each in the NYGC set (10 pairs)
#
# Each tool runs the whole workflow from the filtered VCF of WF_DATASET
# (default chr19, every individual), phased, at WF_THREADS threads (default
# the largest of THREADS), as a user would:
#
#   selscan3    `bcftools +split` writes one VCF per group in one pass over
#               the dataset's VCF (step "split", one thread): selscan reads
#               one population per file. These VCFs keep every site, so the
#               dataset's map serves every group. Then, for each group (pop)
#               or pair (xp) and statistic, one selscan run (step <stat>) and
#               `selscan norm` on its output (step norm_<stat>): the scores
#               standardised in frequency bins (iHS, nSL) or genome-wide
#               (XP-EHH), as the other two tools return them.
#   gensel      the dataset's VCF with a sample file (--pops): one run per
#               statistic for all the populations (pop), one run per pair
#               (--pop-a, --pop-b; xp). It standardises the scores itself.
#   tidygensel  a gen_tibble imported once from the VCF (step "build", with
#               the population and the continental group of each
#               individual), then one R process per statistic, grouped by
#               population (pop), or one R process for all the pairs (xp,
#               one loci_xpehh() call per pair). It standardises the scores
#               itself, and the results stay in R (no file is written).
#
# The parameters are those of the other runs (config.sh: --maf, applied
# within each population, --cutoff, --max-extend, --gap-scale, --max-gap,
# --trunc-ok when P_TRUNC_OK=1, the genetic map unless MAP_MODE=physical).
#
# Usage: bash 10_workflows.sh [pop|xp|all] [tool ...]
#   tools: selscan3 selscan32 gensel tidygensel (default: selscan3, gensel
#   and tidygensel; selscan32, selscan v3.2.0 with its default PBWT
#   algorithm, runs the workflow of selscan3 with its own binary)
#
# Every step runs under run_timed (lib/common.sh: wall clock, peak memory,
# thread pinning from PIN_CPUS_<threads>). The whole workflow, preparation
# included, is repeated WF_REPS times (default 2), the tools in the order
# given in the odd repeats and in the reverse order in the even ones. One row
# per step is appended to $WF_RES/timings.tsv (the columns of timings.tsv,
# role "workflow"); its dataset column is <workflow>_<dataset>[.<group>]:
# pop_chr19.YRI for a selscan run on one population, pop_chr19 for a run on
# all of them, xp_chr19.AFR-EUR for a pair. 10c_workflow_tables.R adds up
# the steps of each workflow and repeat. Outputs of the first repeat are kept
# in $WF_DIR/out/<tool>/ (gensel and selscan; tidygensel's are not written),
# the later ones overwrite scratch.<tag>.
#
# The group of each individual comes from WF_POP_FILE, the 1000 Genomes
# sample table (columns FamilyID, SampleID, FatherID, MotherID, Sex,
# Population, Superpopulation; downloaded by 01_download.sh), written for the
# individuals of the dataset to $WF_RES/<dataset>.groups.tsv (id, population,
# continental group).
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs

WF_DATASET=${WF_DATASET:-chr19}
WF_THREADS=${WF_THREADS:-$(max_threads)}
WF_REPS=${WF_REPS:-2}
WF_POP_STATS=${WF_POP_STATS:-"ihs nsl"}
WF_XP_GROUPS=${WF_XP_GROUPS:-"AFR AMR EAS EUR SAS"}
WF_POP_FILE=${WF_POP_FILE:-$RAW_DIR/20130606_g1k_3202_samples_ped_population.txt}
WF_DIR=${WF_DIR:-$BENCH_WORK/workflows} # group VCFs, gen_tibble, outputs
WF_RES=${WF_RES:-$RES_DIR/workflows}    # timings.tsv, tables, group tables
# record_run() writes to $RES_DIR/timings.tsv: keep these runs apart
RES_DIR=$WF_RES
mkdir -p "$WF_DIR" "$WF_RES"

workflows=all
case ${1:-} in pop | xp | all) workflows=$1; shift ;; esac
[ "$workflows" = all ] && workflows="pop xp"
tools=("$@")
[ ${#tools[@]} -gt 0 ] || tools=(selscan3 gensel tidygensel)
for tool in "${tools[@]}"; do
  case $tool in selscan3 | selscan32 | gensel | tidygensel) ;; *) die "unknown tool $tool" ;; esac
done

vcf=$(vcf_input "$WF_DATASET")
th=$WF_THREADS
phasing=phased
groups_file=$WF_RES/$WF_DATASET.groups.tsv
rscript=${RSCRIPT:-Rscript}

if [ "${DRY_RUN:-0}" != 1 ]; then
  [ -s "$vcf" ] || die "no VCF for $WF_DATASET at $vcf (run 02_filter.sh)"
  [ -s "$WF_POP_FILE" ] || die "no sample table at $WF_POP_FILE (run 01_download.sh)"
  case " ${tools[*]} " in *" selscan3 "*)
    [ -x "$SELSCAN3" ] || die "selscan not found at $SELSCAN3"
    need bcftools
    ;;
  esac
  case " ${tools[*]} " in *" selscan32 "*)
    [ -x "$SELSCAN32" ] || die "selscan v3.2.0 not found at $SELSCAN32 (run 01_download.sh selscan32)"
    need bcftools
    ;;
  esac
  case " ${tools[*]} " in *" gensel "*)
    [ -x "$GENSEL" ] || die "gensel not found at $GENSEL (run 01b_build_tools.sh gensel)"
    ;;
  esac
fi

# ------------------------------------------------------------------ groups
# id, population and continental group of each individual of the dataset
# (the order of the dataset's sample list, which is that of its VCF)
write_groups() {
  awk -F'[ \t]+' 'NR == FNR { tab[$2] = $6 "\t" $7; next }
    { if (!($1 in tab)) { print "no population for " $1 > "/dev/stderr"; exit 1 }
      print $1 "\t" tab[$1] }' \
    "$WF_POP_FILE" "$FILT_DIR/$WF_DATASET.samples" > "$groups_file.part"
  mv "$groups_file.part" "$groups_file"
  # gensel's sample files (sample, population) and bcftools' groups files
  # (sample, "-" to keep its name, output file)
  cut -f1,2 "$groups_file" > "$WF_RES/$WF_DATASET.pop.txt"
  cut -f1,3 "$groups_file" > "$WF_RES/$WF_DATASET.xp.txt"
  awk '{ print $1 "\t-\t" $2 }' "$WF_RES/$WF_DATASET.pop.txt" > "$WF_RES/$WF_DATASET.pop.split"
  awk '{ print $1 "\t-\t" $2 }' "$WF_RES/$WF_DATASET.xp.txt" > "$WF_RES/$WF_DATASET.xp.split"
}
[ "${DRY_RUN:-0}" = 1 ] || write_groups

# the groups of a workflow: the populations (pop), or WF_XP_GROUPS (xp)
groups_of() {
  if [ "$1" = pop ]; then cut -f2 "$groups_file" | sort -u; else printf '%s\n' $WF_XP_GROUPS; fi
}
# every pair of continental groups, "A B" per line, in the order of WF_XP_GROUPS
pairs_of() {
  local -a g=($WF_XP_GROUPS)
  local i j
  for ((i = 0; i < ${#g[@]}; i++)); do
    for ((j = i + 1; j < ${#g[@]}; j++)); do printf '%s %s\n' "${g[i]}" "${g[j]}"; done
  done
}

# The map of the dataset with the chromosome names of its VCF, for gensel
# (05d_run_gensel.sh writes it).
gensel_map_of() {
  local f="$FILT_DIR/$WF_DATASET.gensel.map"
  [ -s "$f" ] || [ "${DRY_RUN:-0}" = 1 ] || die "no $f: run 05d_run_gensel.sh $WF_DATASET first"
  printf '%s' "$f"
}

# where the first repeat's outputs go, and the scratch name of the others
out_base_of() { # out_base_of <tool> <tag> <rep>
  local d="$WF_DIR/out/$1"
  mkdir -p "$d"
  if [ "$3" = 1 ]; then printf '%s/%s' "$d" "$2"; else printf '%s/scratch.%s' "$d" "$2"; fi
}

# ------------------------------------------------------------------ selscan
# the selscan of the current workflow: SS_TOOL (selscan3 or selscan32) and
# its binary SS_BIN, set by selscan_workflow()
SS_TOOL=selscan3
SS_BIN=$SELSCAN3
# the selscan arguments of a statistic (as common_args() and input_args() of
# 05_run_selscan.sh)
selscan_args() { # selscan_args <stat>
  local -a a=(--cutoff "$P_CUTOFF" --maf "$P_MAF" --max-extend "$P_MAX_EXTEND"
    --max-extend-nsl "$P_MAX_EXTEND_NSL" --gap-scale "$P_GAP_SCALE"
    --max-gap "$P_MAX_GAP")
  if [ "$P_TRUNC_OK" = 1 ]; then a+=(--trunc-ok); fi
  case $1 in
    nsl | xpnsl) ;;
    *) if [ "$MAP_MODE" = physical ]; then a+=(--pmap); else a+=(--map "$(map_of "$WF_DATASET")"); fi ;;
  esac
  printf '%s\n' "${a[@]}"
}

# one selscan run and its norm, recorded: selscan_one <wf> <rep> <label> <stat> <input args...>
selscan_one() {
  local wf=$1 rep=$2 label=$3 stat=$4
  shift 4
  local tag out_base timefile code=0 load=NA total=NA n=NA
  local -a sargs
  mapfile -t sargs < <(selscan_args "$stat")
  tag=$(run_tag "$label" "$stat" "$phasing" "$P_TRUNC_OK" "$th")
  out_base=$(out_base_of "$SS_TOOL" "$tag" "$rep")
  timefile="$LOG_DIR/workflow.$SS_TOOL.$tag.r$rep.time"
  msg "$SS_TOOL $tag rep $rep"
  run_timed "$tag" "$timefile" -- "$SS_BIN" "--$stat" "$@" "${sargs[@]}" \
    --threads "$th" --out "$out_base" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  if [ "$code" = 0 ]; then
    read -r load total < <(parse_selscan_log "$out_base.$stat.log")
    n=$(awk 'NR == 1 && ($1 == "id" || $1 == "chr") { next } NF { n++ } END { print n + 0 }' "$out_base.$stat.out")
  fi
  record_run workflow "$SS_TOOL" "$label" "$stat" "$phasing" "$th" "$rep" \
    "$P_TRUNC_OK" "$code" "$timefile" "$load" "$total" "$n" "$out_base.$stat.out"
  [ "$code" = 0 ] || { msg "  $(run_status "$code"); see $timefile.out"; return 0; }
  # the standardised scores (selscan norm runs on one thread)
  local ntag nfile ncode=0
  ntag=$(run_tag "$label" "norm_$stat" "$phasing" "$P_TRUNC_OK" 1)
  nfile="$LOG_DIR/workflow.$SS_TOOL.$ntag.r$rep.time"
  run_timed "$ntag" "$nfile" -- "$SS_BIN" norm "--$stat" \
    --files "$out_base.$stat.out" --log "$out_base.$stat.norm.log" || ncode=$?
  record_run workflow "$SS_TOOL" "$label" "norm_$stat" "$phasing" 1 "$rep" \
    "$P_TRUNC_OK" "$ncode" "$nfile" NA NA NA "$out_base.$stat.out"
  msg "  $(parse_time "$timefile" | cut -d' ' -f1) s + norm $(parse_time "$nfile" | cut -d' ' -f1) s, $n loci scored"
}

# one VCF per group, in one pass over the dataset's VCF
selscan_split() { # selscan_split <wf> <rep>
  local wf=$1 rep=$2 label="${1}_$WF_DATASET" dir tag timefile code=0
  dir="$WF_DIR/split/$label"
  rm -rf "$dir"
  mkdir -p "$dir"
  tag="$label.split.t1"
  timefile="$LOG_DIR/workflow.$SS_TOOL.$tag.r$rep.time"
  msg "bcftools +split $label rep $rep"
  run_timed "$tag" "$timefile" -- bcftools +split -G "$WF_RES/$WF_DATASET.$wf.split" \
    -O z -o "$dir" "$vcf" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  record_run workflow "$SS_TOOL" "$label" split "$phasing" 1 "$rep" "$P_TRUNC_OK" \
    "$code" "$timefile" NA NA "$(find "$dir" -name '*.vcf.gz' | wc -l)" "$dir"
  [ "$code" = 0 ] || die "bcftools +split failed; see $timefile.out"
  msg "  $(parse_time "$timefile" | cut -d' ' -f1) s"
}

selscan_workflow() { # selscan_workflow <wf> <rep> [tool]
  local wf=$1 rep=$2 dir="$WF_DIR/split/${1}_$WF_DATASET" group stat a b
  SS_TOOL=${3:-selscan3}
  if [ "$SS_TOOL" = selscan32 ]; then SS_BIN=$SELSCAN32; else SS_BIN=$SELSCAN3; fi
  selscan_split "$wf" "$rep"
  if [ "$wf" = pop ]; then
    for group in $(groups_of pop); do
      for stat in $WF_POP_STATS; do
        selscan_one pop "$rep" "pop_$WF_DATASET.$group" "$stat" --vcf "$dir/$group.vcf.gz"
      done
    done
  else
    while read -r a b; do
      selscan_one xp "$rep" "xp_$WF_DATASET.$a-$b" xpehh \
        --vcf "$dir/$a.vcf.gz" --vcf-ref "$dir/$b.vcf.gz"
    done < <(pairs_of)
  fi
}

# ------------------------------------------------------------------- gensel
# the gensel arguments of a statistic (as 05d_run_gensel.sh)
gensel_args() { # gensel_args <stat>
  local -a a=()
  case $1 in
    nsl | xpnsl) ;;
    *) if [ "$MAP_MODE" = physical ]; then a+=(--pmap); else a+=(--map "$(gensel_map_of)"); fi ;;
  esac
  case $1 in
    ihs | ihh12) a+=(--maf "$P_MAF" --cutoff "$P_CUTOFF" --max-extend "$P_MAX_EXTEND") ;;
    nsl) a+=(--maf "$P_MAF" --max-extend "$P_MAX_EXTEND_NSL") ;;
    xpnsl) a+=(--cutoff "$P_CUTOFF" --max-extend "$P_MAX_EXTEND_NSL") ;;
    xpehh) a+=(--cutoff "$P_CUTOFF" --max-extend "$P_MAX_EXTEND") ;;
  esac
  a+=(--gap-scale "$P_GAP_SCALE" --max-gap "$P_MAX_GAP")
  if [ "$P_TRUNC_OK" = 1 ]; then a+=(--trunc-ok); fi
  printf '%s\n' "${a[@]}"
}

gensel_one() { # gensel_one <rep> <label> <stat> <args...>
  local rep=$1 label=$2 stat=$3
  shift 3
  local tag out_base timefile code=0 load=NA scan=NA n=NA
  local -a gargs
  mapfile -t gargs < <(gensel_args "$stat")
  tag=$(run_tag "$label" "$stat" "$phasing" "$P_TRUNC_OK" "$th")
  out_base=$(out_base_of gensel "$tag" "$rep")
  timefile="$LOG_DIR/workflow.gensel.$tag.r$rep.time"
  msg "gensel $tag rep $rep"
  run_timed "$tag" "$timefile" -- "$GENSEL" "$stat" --vcf "$vcf" "$@" "${gargs[@]}" \
    --threads "$th" --out "$out_base" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  if [ "$code" = 0 ]; then
    read -r load scan < <(parse_gensel "$timefile.out" "$out_base.$stat.log")
    # one output per population (<prefix>.<population>.<stat>.tsv), or one
    # for a pair; each has a header
    n=$(for f in "$out_base".*"$stat.tsv"; do tail -n +2 "$f"; done | wc -l)
  fi
  record_run workflow gensel "$label" "$stat" "$phasing" "$th" "$rep" \
    "$P_TRUNC_OK" "$code" "$timefile" "$load" "$scan" "$n" "$out_base"
  if [ "$code" = 0 ]; then
    msg "  $(parse_time "$timefile" | cut -d' ' -f1) s, $n loci scored (scan $scan s)"
  else
    msg "  $(run_status "$code"); see $timefile.out"
  fi
}

gensel_workflow() { # gensel_workflow <wf> <rep>
  local wf=$1 rep=$2 stat a b
  if [ "$wf" = pop ]; then
    for stat in $WF_POP_STATS; do
      gensel_one "$rep" "pop_$WF_DATASET" "$stat" --pops "$WF_RES/$WF_DATASET.pop.txt"
    done
  else
    while read -r a b; do
      gensel_one "$rep" "xp_$WF_DATASET.$a-$b" xpehh --pops "$WF_RES/$WF_DATASET.xp.txt" \
        --pop-a "$a" --pop-b "$b"
    done < <(pairs_of)
  fi
}

# --------------------------------------------------------------- tidygensel
# One worker of 10b_workflow_tidygensel.R, recorded from its RESULT line.
tidygensel_one() { # tidygensel_one <rep> <label> <stat> <tag> <worker args...>
  local rep=$1 label=$2 stat=$3 tag=$4
  shift 4
  local timefile code=0 res load=NA inner=NA n=NA wth=$th
  timefile="$LOG_DIR/workflow.tidygensel.$tag.r$rep.time"
  msg "tidygensel $tag rep $rep"
  run_timed "$tag" "$timefile" -- "$rscript" "$BENCH_DIR/10b_workflow_tidygensel.R" "$@" || code=$?
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  res=$(grep -m1 $'^RESULT\t' "$timefile.out" || true)
  if [ -n "$res" ]; then IFS=$'\t' read -r _ load inner n <<< "$res"; fi
  record_run workflow tidygensel "$label" "$stat" "$phasing" "$wth" "$rep" \
    "$P_TRUNC_OK" "$code" "$timefile" "$load" "$inner" "$n" "$WF_DIR/gt/$WF_DATASET"
  if [ "$code" = 0 ] && [ "$stat" = build ]; then
    msg "  $(parse_time "$timefile" | cut -d' ' -f1) s, $n loci imported"
  elif [ "$code" = 0 ]; then
    msg "  $(parse_time "$timefile" | cut -d' ' -f1) s, $n loci scored (scan $inner s)"
  else
    msg "  $(run_status "$code"); see $timefile.out"
  fi
}

tidygensel_workflow() { # tidygensel_workflow <wf> <rep>
  local wf=$1 rep=$2 stat gt="$WF_DIR/gt/$WF_DATASET"
  mkdir -p "$WF_DIR/gt"
  rm -f "$gt.bk" "$gt.rds" "$gt.gt"
  # the import, as 06_run_tidygensel.R build: pinned at the workflow's
  # threads (tag .t<threads>), with as many cores for tidypopgen's reader
  tidygensel_one "$rep" "${wf}_$WF_DATASET" build "${wf}_$WF_DATASET.build.t$th" \
    build "$vcf" "$(map_of "$WF_DATASET")" "$groups_file" "$gt" "$th"
  if [ "$wf" = pop ]; then
    for stat in $WF_POP_STATS; do
      tidygensel_one "$rep" "pop_$WF_DATASET" "$stat" \
        "$(run_tag "pop_$WF_DATASET" "$stat" "$phasing" "$P_TRUNC_OK" "$th")" \
        pop "$gt.gt" "$stat" "$th"
    done
  else
    tidygensel_one "$rep" "xp_$WF_DATASET" xpehh \
      "$(run_tag "xp_$WF_DATASET" xpehh "$phasing" "$P_TRUNC_OK" "$th")" \
      xp "$gt.gt" xpehh "$th" "$WF_XP_GROUPS"
  fi
}

# --------------------------------------------------------------------- main
msg "10_workflows: $workflows on $WF_DATASET, $th threads, $WF_REPS repeats, tools ${tools[*]}"
for wf in $workflows; do
  for rep in $(seq 1 "$WF_REPS"); do
    order=("${tools[@]}")
    if [ $((rep % 2)) = 0 ]; then
      order=()
      for ((i = ${#tools[@]} - 1; i >= 0; i--)); do order+=("${tools[i]}"); done
    fi
    for tool in "${order[@]}"; do
      case $tool in
        selscan3 | selscan32) selscan_workflow "$wf" "$rep" "$tool" ;;
        *) "${tool}_workflow" "$wf" "$rep" ;;
      esac
    done
  done
done
msg "10_workflows: done; timings in $WF_RES/timings.tsv"
