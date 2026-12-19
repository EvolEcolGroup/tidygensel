#!/usr/bin/env bash
# 01 - Download everything the benchmark needs: the 1000 Genomes phased VCFs,
# the sample/population lists, a GRCh38 genetic map and the selscan binary.
#
# Usage: bash 01_download.sh [what ...]
#   what: vcf | panel | map | selscan | all (default)
# Honours PROFILE / DATASETS (only the chromosomes actually used are fetched)
# and DRY_RUN=1 (print the URLs and sizes, download nothing).
#
# Nothing is downloaded twice: wget -c resumes, and files that are already
# complete are left alone.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs

what=${1:-all}

# ---------------------------------------------------------------- the sources
#
# Real data (plan.md section 2.1):
#
# 1. "nygc3202": the 1000 Genomes 30x high coverage phased panel, 3,202
#    samples (2,504 unrelated + 698 relatives), GRCh38, SHAPEIT2-duohmm
#    phased, 2022-04-22 release. Used by the paper for chr19 and chr6
#    (3,202 individuals / 6,404 haplotypes).
# 2. "phase3_2504": the phase 3 call set re-called and phased on GRCh38
#    (Lowy-Gallego et al. 2019), ALL.chr*.shapeit2_integrated_snvindels_
#    v2a_27022019.GRCh38.phased.vcf.gz, 2,548 samples. The paper quotes
#    2,504 individuals, so 02_filter.sh subsets it to the 2,504 unrelated
#    phase 3 samples listed in integrated_call_samples_v3.20130502.ALL.panel
#    (which also gives the CEU / CHB population codes).
FTP=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp
NYGC_DIR=$FTP/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
NYGC_TMPL=1kGP_high_coverage_Illumina.%s.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
P3_DIR=$FTP/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL
P3_TMPL=ALL.%s.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
PANEL_URL=$FTP/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
PED3202_URL=$FTP/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt

# Genetic maps (plan.md section 2.2)
BEAGLE_MAP_URL=https://bochet.gcc.biostat.washington.edu/beagle/genetic_maps/plink.GRCh38.map.zip
SHAPEIT_MAP_URL=https://raw.githubusercontent.com/odelaneau/shapeit4/master/maps/genetic_maps.b38.tar.gz

fetch() { # fetch <url> <destination>
  local url=$1 dest=$2
  if [ -s "$dest" ]; then
    msg "have $(basename "$dest")"
    return 0
  fi
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: wget -c -O %s %s\n' "$dest" "$url" >&2
    return 0
  fi
  msg "downloading $(basename "$dest")"
  wget -c -q --show-progress -O "$dest.part" "$url"
  mv "$dest.part" "$dest"
}

url_of() { # url_of <release> <chrom>  -> the source URL
  case $1 in
    nygc3202) printf '%s/%s' "$NYGC_DIR" "$(printf "$NYGC_TMPL" "$2")" ;;
    phase3_2504) printf '%s/%s' "$P3_DIR" "$(printf "$P3_TMPL" "$2")" ;;
    *) die "unknown release $1" ;;
  esac
}

raw_of() { # raw_of <release> <chrom> -> the local file
  printf '%s/%s.%s.vcf.gz' "$RAW_DIR" "$1" "$2"
}

do_vcf() {
  local seen=""
  local name kind release chrom rest
  while IFS=$'\t' read -r name kind release chrom rest; do
    if [ "$kind" = region ]; then
      # a window of another dataset: fetch the parent's chromosome
      chrom=$(dataset_field "$release" 4)
      release=$(dataset_field "$release" 3)
    elif [ "$kind" != real ]; then
      continue
    fi
    case " $seen " in *" $release.$chrom "*) continue ;; esac
    seen="$seen $release.$chrom"
    local url dest
    url=$(url_of "$release" "$chrom")
    dest=$(raw_of "$release" "$chrom")
    fetch "$url" "$dest"
    fetch "$url.tbi" "$dest.tbi"
  done < <(dataset_rows)
}

do_panel() {
  fetch "$PANEL_URL" "$RAW_DIR/integrated_call_samples_v3.20130502.ALL.panel"
  fetch "$PED3202_URL" "$RAW_DIR/20130606_g1k_3202_samples_ped_population.txt"
}

do_map() {
  case $GMAP_SOURCE in
    beagle)
      fetch "$BEAGLE_MAP_URL" "$RAW_DIR/plink.GRCh38.map.zip"
      if [ "${DRY_RUN:-0}" != 1 ] && [ ! -d "$RAW_DIR/gmap_beagle" ]; then
        mkdir -p "$RAW_DIR/gmap_beagle"
        unzip -q -o -j "$RAW_DIR/plink.GRCh38.map.zip" -d "$RAW_DIR/gmap_beagle"
        msg "unpacked $(ls "$RAW_DIR/gmap_beagle" | wc -l) map files"
      fi
      ;;
    shapeit)
      fetch "$SHAPEIT_MAP_URL" "$RAW_DIR/genetic_maps.b38.tar.gz"
      if [ "${DRY_RUN:-0}" != 1 ] && [ ! -d "$RAW_DIR/gmap_shapeit" ]; then
        mkdir -p "$RAW_DIR/gmap_shapeit"
        tar -xzf "$RAW_DIR/genetic_maps.b38.tar.gz" -C "$RAW_DIR/gmap_shapeit"
      fi
      ;;
    *) die "unknown GMAP_SOURCE $GMAP_SOURCE (beagle | shapeit)" ;;
  esac
}

# selscan v3.1.0, the latest release, from its release archive (a .tar.gz
# holding the binary; older releases were a bare binary). selscan v2.1 (the
# paper's version) and v2.0.3 are built from source by 01b_build_tools.sh.
# fetch_selscan <url> <binary>
fetch_selscan() {
  local url=$1 bin=$2
  case $url in
    *.tar.gz)
      fetch "$url" "$bin.tar.gz"
      if [ "${DRY_RUN:-0}" != 1 ] && [ ! -x "$bin" ]; then
        local member
        member=$(tar -tzf "$bin.tar.gz" | grep -E '(^|/)selscan$' | head -1)
        [ -n "$member" ] || die "no selscan binary in $bin.tar.gz"
        tar -xzOf "$bin.tar.gz" "$member" > "$bin.part"
        mv "$bin.part" "$bin"
      fi
      ;;
    *) fetch "$url" "$bin" ;;
  esac
  [ "${DRY_RUN:-0}" = 1 ] || chmod +x "$bin"
  [ "${DRY_RUN:-0}" = 1 ] || "$bin" --help 2>&1 | head -2 >&2 || true
}
do_selscan() { fetch_selscan "$SELSCAN3_URL" "$SELSCAN3"; }
# selscan v3.2.0, whose default algorithm is tidygensel's PBWT (selscan32)
do_selscan32() { fetch_selscan "$SELSCAN32_URL" "$SELSCAN32"; }

case $what in
  vcf) do_vcf ;;
  panel) do_panel ;;
  map) do_map ;;
  selscan) do_selscan ;;
  selscan32) do_selscan32 ;;
  all) do_panel; do_map; do_selscan; do_vcf ;;
  *) die "usage: 01_download.sh [vcf|panel|map|selscan|selscan32|all]" ;;
esac
msg "01_download: done"
