#!/bin/bash
# Run selscan binaries on the inputs written by prepare_inputs.R.
# Usage: run_selscan.sh <dir with inputs> <label>=<binary> [<label>=<binary> ...]
# e.g. run_selscan.sh inputs v2=selscan-2.0.0 v3=selscan-3.0.1 v31=selscan-3.1.0
# Each binary writes its outputs to <dir>/<label>/.
set -e
dir=$1
shift
cd "$dir"
for spec in "$@"; do
  out=${spec%%=*}
  s=${spec#*=}
  mkdir -p $out
  # phased, single population
  for st in ihs nsl; do
    $s --$st --hap pop.hap --map pop.map --out $out/pop --threads 1 > $out/pop.$st.stdout 2>&1
    $s --$st --unphased --vcf pop.unphased.vcf --map pop.map --out $out/pop.unphased --threads 1 > $out/pop.unphased.$st.stdout 2>&1
  done
  # iHH12 (phased only)
  $s --ihh12 --hap pop.hap --map pop.map --out $out/pop --threads 1 > $out/pop.ihh12.stdout 2>&1
  # cross population
  for st in xpehh xpnsl; do
    $s --$st --hap xp1.hap --ref xp2.hap --map xp.map --out $out/xp --threads 1 > $out/xp.$st.stdout 2>&1
    $s --$st --unphased --vcf xp1.unphased.vcf --vcf-ref xp2.unphased.vcf --map xp.map --out $out/xp.unphased --threads 1 > $out/xp.unphased.$st.stdout 2>&1
  done
done
