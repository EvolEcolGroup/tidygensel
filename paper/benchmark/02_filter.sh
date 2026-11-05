#!/usr/bin/env bash
# 02 - Filter the downloaded VCFs as in the paper: phased, biallelic SNPs,
# no missing genotypes; subset the individuals; give every site a unique ID.
#
# Usage: bash 02_filter.sh [dataset ...]        (default: the whole profile)
#
# For each dataset <name> this writes
#   $FILT_DIR/<name>.vcf.gz (+ .csi)   the filtered VCF selscan reads
#   $FILT_DIR/<name>.sites.tsv         chrom, pos, id of every site, in order
#   $FILT_DIR/<name>.samples           the individuals kept
# and appends a row to $FILT_DIR/sites.tsv (the numbers of Table 1).
# Cross population datasets get one VCF per population, with the same sites.
# Datasets of kind "region" (the small datasets of the all-tools comparison)
# are windows of the filtered VCF of their parent dataset.
#
# Filters (paper section 2.5: "filtered using vcftools and bcftools to retain
# phased, biallelic SNPs without any missing values"):
#   -m2 -M2 -v snps   biallelic SNPs only
#   -g ^miss          drop a site if any genotype is missing
#   -p                drop a site unless every genotype is phased
#   norm --rm-dup     drop duplicated positions (selscan v3 drops them, and
#                     tidygensel refuses them: they must go before either runs)
#   +fill-tags        recompute AC/AN/AF after subsetting the samples
# MAF >= 0.05 is NOT applied here: both tools apply it internally (--maf /
# `maf`), as in the paper. The number of sites that pass it is recorded.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs
need bcftools

PANEL=$RAW_DIR/integrated_call_samples_v3.20130502.ALL.panel
SUMMARY=$FILT_DIR/sites.tsv

raw_of() { printf '%s/%s.%s.vcf.gz' "$RAW_DIR" "$1" "$2"; }

# The individuals of a dataset -> a file with one sample ID per line.
# "all" means every sample of the source, except for phase3_2504, where it
# means the 2,504 unrelated phase 3 samples (the paper's count).
samples_file() {
  local name=$1 release=$2 samples=$3 src=$4 out=$FILT_DIR/$1.samples
  local pop=${5:-}
  if [ -n "$pop" ]; then out=$FILT_DIR/$name.$pop.samples; fi
  local present=$FILT_DIR/.$name.present
  bcftools query -l "$src" > "$present"
  if [ -n "$pop" ]; then
    [ -s "$PANEL" ] || die "missing $PANEL (run 01_download.sh panel)"
    awk -v p="$pop" '$2 == p { print $1 }' "$PANEL" | grep -Fx -f "$present" > "$out" || true
  elif [ "$samples" = all ] && [ "$release" = phase3_2504 ]; then
    awk 'NR > 1 { print $1 }' "$PANEL" | grep -Fx -f "$present" > "$out"
  else
    cp "$present" "$out"
  fi
  rm -f "$present"
  [ -s "$out" ] || die "no samples selected for $name${pop:+ ($pop)}"
  printf '%s' "$out"
}

# Filter one source VCF into one output VCF.
# filter_vcf <in.vcf.gz> <samples file> <out.vcf.gz> [extra bcftools view args]
#
# Every filter is in its own `bcftools view`, after the one that subsets the
# samples, because `bcftools view` applies the filters *before* it subsets
# ("filtering comes (usually) first", `bcftools view --help`): with `-S` and a
# filter in the same command, the filter sees the samples that are about to be
# dropped. `-g ^miss` is the one that bites. On a partial subset it rejects
# every site, whatever the data -- the 99 CEU individuals of chr1, and equally
# the first 99 individuals of chr19, come out as an empty VCF -- while the
# whole-file "subset" of chr19 passes, so the mistake is invisible on the
# single-population datasets and silently empties every XP one. The extra
# arguments are applied *after* `+fill-tags` as well, because a filter on
# allele counts (`-c 1:minor`) reads INFO/AC, which is stale until the tags
# have been recomputed for the individuals kept.
filter_vcf() {
  local src=$1 samples=$2 out=$3
  shift 3
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: filter %s -> %s (%s samples)\n' "$src" "$out" "$(wc -l < "$samples")" >&2
    return 0
  fi
  local -a post=(--threads "$IO_THREADS" -Ou)
  [ $# -gt 0 ] && post=(--threads "$IO_THREADS" "$@" -Ou)
  bcftools view --threads "$IO_THREADS" -S "$samples" --force-samples -Ou "$src" \
    | bcftools view --threads "$IO_THREADS" -m2 -M2 -v snps -g ^miss -p -Ou - \
    | bcftools norm --rm-dup snps -Ou - \
    | bcftools +fill-tags -Ou - -- -t AC,AN,AF \
    | bcftools view "${post[@]}" - \
    | bcftools annotate --set-id '%CHROM\_%POS' --threads "$IO_THREADS" \
      -Oz -o "$out" -
  bcftools index -f --csi --threads "$IO_THREADS" "$out"
}

# Write the site list and the Table 1 numbers for a finished VCF.
summarise() {
  local name=$1 vcf=$2
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  bcftools query -f '%CHROM\t%POS\t%ID\n' "$vcf" > "$FILT_DIR/$name.sites.tsv"
  local n_sites n_maf n_indiv
  n_sites=$(wc -l < "$FILT_DIR/$name.sites.tsv")
  # An empty result is always a mistake (a region that names the chromosome
  # differently from the VCF, a filter that rejected everything), and one that
  # otherwise only shows up much later as a tool scoring no loci.
  [ "$n_sites" -gt 0 ] || die "$name: $vcf has no sites; remove it and the" \
    "files beside it in $FILT_DIR, then look at the filters in 02_filter.sh"
  n_maf=$(bcftools view -H -q "$P_MAF:minor" "$vcf" | wc -l)
  n_indiv=$(bcftools query -l "$vcf" | wc -l)
  record "$SUMMARY" $'dataset\tn_indiv\tn_hap\tn_sites\tn_sites_maf\tvcf' \
    "$name" "$n_indiv" "$((n_indiv * 2))" "$n_sites" "$n_maf" "$vcf"
  msg "$name: $n_indiv individuals, $n_sites sites ($n_maf with MAF >= $P_MAF)"
}

# Optionally keep a decompressed copy for the timed selscan runs.
maybe_decompress() {
  [ "$DECOMPRESS_VCF" = 1 ] || return 0
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local vcf=$1
  msg "decompressing $(basename "$vcf") (DECOMPRESS_VCF=1)"
  bgzip -c -d -@ "$IO_THREADS" "$vcf" > "${vcf%.gz}"
}

have_source() { # the source VCF, or a message in a dry run
  if [ -s "$1" ]; then return 0; fi
  if [ "${DRY_RUN:-0}" = 1 ]; then
    msg "would need $1 (run 01_download.sh vcf)"
    return 1
  fi
  die "missing $1 (run 01_download.sh vcf)"
}

filter_single() { # one population, all individuals pooled
  local name=$1 release=$2 chrom=$3 samples=$4
  local src out
  src=$(raw_of "$release" "$chrom")
  out=$(vcf_of "$name")
  have_source "$src" || return 0
  if [ -s "$out" ]; then msg "have $(basename "$out")"; else
    msg "filtering $name from $(basename "$src")"
    filter_vcf "$src" "$(samples_file "$name" "$release" "$samples" "$src")" "$out"
  fi
  summarise "$name" "$out"
  maybe_decompress "$out"
}

filter_xp() { # two populations, identical site lists
  local name=$1 release=$2 chrom=$3 pops=$4
  local src pop_a pop_b fa fb pooled sites
  src=$(raw_of "$release" "$chrom")
  have_source "$src" || return 0
  pop_a=${pops%%,*}
  pop_b=${pops##*,}
  fa=$(samples_file "$name" "$release" "$pops" "$src" "$pop_a")
  fb=$(samples_file "$name" "$release" "$pops" "$src" "$pop_b")
  pooled=$FILT_DIR/$name.pooled.vcf.gz
  sites=$FILT_DIR/$name.keep.tsv
  if [ ! -s "$pooled" ]; then
    msg "filtering $name ($pop_a + $pop_b) from $(basename "$src")"
    cat "$fa" "$fb" > "$FILT_DIR/$name.samples"
    # "We only kept the sites present in both populations": the two files must
    # hold the same loci (selscan reads them together), so keep the sites that
    # segregate in the pooled sample -- which is also the set of loci where
    # selscan v3 and tidygensel compute an XP core.
    filter_vcf "$src" "$FILT_DIR/$name.samples" "$pooled" -c "1:minor"
  fi
  [ "${DRY_RUN:-0}" = 1 ] || bcftools query -f '%CHROM\t%POS\n' "$pooled" > "$sites"
  local pop f out
  for pop in "$pop_a" "$pop_b"; do
    f=$FILT_DIR/$name.$pop.samples
    out=$(vcf_of "$name" "$pop")
    if [ -s "$out" ]; then msg "have $(basename "$out")"; continue; fi
    if [ "${DRY_RUN:-0}" = 1 ]; then
      printf 'DRY: subset %s -> %s\n' "$pooled" "$out" >&2
      continue
    fi
    # no further site filtering: both files keep every site of the pooled VCF
    bcftools view --threads "$IO_THREADS" -S "$f" --force-samples \
      -Oz -o "$out" "$pooled"
    bcftools index -f --csi --threads "$IO_THREADS" "$out"
  done
  summarise "$name" "$(vcf_of "$name" "$pop_a")"
  summarise "$name.$pop_b" "$(vcf_of "$name" "$pop_b")"
  # the map is built once, from the pooled (= common) site list
  [ "${DRY_RUN:-0}" = 1 ] || bcftools query -f '%CHROM\t%POS\t%ID\n' "$pooled" \
    > "$FILT_DIR/$name.sites.tsv"
  maybe_decompress "$(vcf_of "$name" "$pop_a")"
  maybe_decompress "$(vcf_of "$name" "$pop_b")"
}

# A window of the filtered VCF of a parent dataset (kind "region", the small
# datasets of the all-tools comparison): the same filters and the same
# individuals as the parent, the sites of the window only. The parent is
# filtered first if needed. Cross population windows get a pooled VCF and one
# VCF per population, with the same sites, as filter_xp() writes.
# The chromosome names of datasets.tsv are the ones in the file names of the
# release ("chr1"), which are not always the ones inside the VCF: the NYGC
# 30x panel says "chr19", the phase 3 GRCh38 VCFs say "1". Return <region>
# with the name the source VCF uses, so that `-r` matches.
region_in_vcf() { # region_in_vcf <in.vcf.gz> <chrom:start-end>
  local src=$1 chrom=${2%%:*} span=${2#*:} name
  for name in "$chrom" "${chrom#chr}" "chr${chrom#chr}"; do
    if bcftools index --stats "$src" | cut -f1 | grep -qxF -- "$name"; then
      printf '%s:%s' "$name" "$span"
      return 0
    fi
  done
  die "no chromosome matching '$chrom' in $src (it has:" \
    "$(bcftools index --stats "$src" | cut -f1 | head -3 | tr '\n' ' '))"
}

cut_region() { # cut_region <in.vcf.gz> <chrom:start-end> <out.vcf.gz>
  local src=$1 region=$2 out=$3
  if [ -s "$out" ]; then msg "have $(basename "$out")"; return 0; fi
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: cut %s from %s -> %s\n' "$region" "$src" "$out" >&2
    return 0
  fi
  region=$(region_in_vcf "$src" "$region")
  bcftools view --threads "$IO_THREADS" -r "$region" -Oz -o "$out" "$src"
  bcftools index -f --csi --threads "$IO_THREADS" "$out"
}

filter_region() { # filter_region <name> <parent> <region> <samples>
  local name=$1 parent=$2 region=$3 samples=$4
  local pkind prelease pchrom psamples
  IFS=$'\t' read -r _ pkind prelease pchrom psamples _ < <(
    awk -F'\t' -v n="$parent" '!/^#/ && $1 == n' "$BENCH_DIR/datasets.tsv")
  [ "$pkind" = real ] || die "$name: its parent $parent is not a real dataset"
  [ "$psamples" = "$samples" ] || die "$name: samples differ from those of $parent"
  if [ "$samples" = all ]; then
    [ -s "$(vcf_of "$parent")" ] || filter_single "$parent" "$prelease" "$pchrom" "$psamples"
    msg "cutting $name ($region) from $parent"
    cut_region "$(vcf_of "$parent")" "$region" "$(vcf_of "$name")"
    [ "${DRY_RUN:-0}" = 1 ] || cp "$FILT_DIR/$parent.samples" "$FILT_DIR/$name.samples"
    summarise "$name" "$(vcf_of "$name")"
    maybe_decompress "$(vcf_of "$name")"
    return 0
  fi
  local pop_a=${samples%%,*} pop_b=${samples##*,} pop
  [ -s "$FILT_DIR/$parent.pooled.vcf.gz" ] && [ -s "$(vcf_of "$parent" "$pop_b")" ] ||
    filter_xp "$parent" "$prelease" "$pchrom" "$psamples"
  msg "cutting $name ($region) from $parent"
  cut_region "$FILT_DIR/$parent.pooled.vcf.gz" "$region" "$FILT_DIR/$name.pooled.vcf.gz"
  for pop in "$pop_a" "$pop_b"; do
    cut_region "$(vcf_of "$parent" "$pop")" "$region" "$(vcf_of "$name" "$pop")"
    [ "${DRY_RUN:-0}" = 1 ] || cp "$FILT_DIR/$parent.$pop.samples" "$FILT_DIR/$name.$pop.samples"
  done
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  cp "$FILT_DIR/$parent.samples" "$FILT_DIR/$name.samples"
  summarise "$name" "$(vcf_of "$name" "$pop_a")"
  summarise "$name.$pop_b" "$(vcf_of "$name" "$pop_b")"
  bcftools query -f '%CHROM\t%POS\t%ID\n' "$FILT_DIR/$name.pooled.vcf.gz" \
    > "$FILT_DIR/$name.sites.tsv"
  maybe_decompress "$(vcf_of "$name" "$pop_a")"
  maybe_decompress "$(vcf_of "$name" "$pop_b")"
}

wanted=("$@")
while IFS=$'\t' read -r name kind release chrom samples rest; do
  if [ ${#wanted[@]} -gt 0 ]; then
    case " ${wanted[*]} " in *" $name "*) ;; *) continue ;; esac
  fi
  case $kind in
    sim)
      msg "$name: simulated, written by 04_simulate.py (skipping)"
      ;;
    example)
      msg "$name: test data, written by 00_example_data.R (skipping)"
      ;;
    region)
      filter_region "$name" "$release" "$chrom" "$samples"
      ;;
    real)
      if [ "$samples" = all ]; then
        filter_single "$name" "$release" "$chrom" "$samples"
      else
        filter_xp "$name" "$release" "$chrom" "$samples"
      fi
      ;;
    *) die "unknown kind $kind for $name" ;;
  esac
done < <(dataset_rows)
msg "02_filter: done; site counts in $SUMMARY"
