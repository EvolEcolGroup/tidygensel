# Integrated haplotype homozygosity pooled (iHH12)

`loci_ihh12()` computes iHH12 (Torres et al. 2018) at each locus: the
integral of EHH12, the homozygosity of all haplotypes in which the two
most frequent haplotypes are pooled into one (as in Garud's H12
statistic, Garud et al. 2015), which is sensitive to soft as well as
hard sweeps. The definition follows selscan (`--ihh12`, Rahman et al.
2026).

## Usage

``` r
loci_ihh12(
  .x,
  maf = 0.05,
  cutoff = 0.05,
  max_extend = 1e+06,
  gap_scale = 20000,
  max_gap = 2e+05,
  keep_low_freq = FALSE,
  trunc_ok = FALSE,
  map = c("genetic", "physical"),
  n_cores = 1
)
```

## Arguments

- .x:

  a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
  possibly grouped by population (in which case statistics are computed
  separately for each group).

- maf:

  minimum minor allele frequency of core loci (and, unless
  `keep_low_freq = TRUE`, of loci used to build haplotypes).

- cutoff:

  EHH value at which integration stops (iHS only).

- max_extend:

  maximum extension from the core, in bp for iHS (default 1 Mb) and in
  loci for nSL (default 100). Set to 0 or a negative value for no limit.

- gap_scale:

  gaps between loci longer than this (in bp) have their distance scaled
  by `gap_scale / gap`.

- max_gap:

  a core is skipped if its extension reaches a gap between loci longer
  than this (in bp).

- keep_low_freq:

  if `TRUE`, loci with a minor allele frequency below `maf` are used to
  build haplotypes (but are still not used as cores).

- trunc_ok:

  if `TRUE`, cores whose extension reaches the end of the chromosome
  before stopping are integrated up to the end, rather than skipped.

- map:

  for iHS, either "genetic" (the default, using the `genetic_dist`
  column of the loci table) or "physical" (using the physical position
  in Mb, as selscan's `--pmap`).

- n_cores:

  number of threads. With very large samples (more than about 300,000
  haplotypes) the scan is limited by the memory of the machine rather
  than by its processor, and can be faster with fewer threads (e.g. 4
  instead of 8): it is worth timing a few values.

## Value

A tibble with one row per locus (and group, if `.x` is grouped), with
columns `group` (only if `.x` is grouped), `name`, `chromosome`,
`position`, `freq` (frequency of the alternate allele), `ihh12`,
`ihh12_std` (standardised genome-wide) and `status` (see
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)).

## Details

From each core, EHH12 is integrated (trapezoid rule, genetic distance)
in each direction until it decays to `cutoff`, starting from its value
at the core itself (1), as in selscan v3.1.0 and Torres et al. (2018)
(selscan v2.0 to v3.0.1 stopped when the homozygosity of all haplotypes,
which decays earlier, reached `cutoff`). Loci, cores, gaps, `max_extend`
and truncation are handled as for
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)
(but no core is "too_few": EHH12 uses all the haplotypes). As in
selscan, iHH12 is only defined for phased data, and its scores are
standardised genome-wide (column `ihh12_std`).

## References

Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history has
amplified the effects of background selection across the genome. PLoS
Genetics 14: e1007387.

Garud NR, Messer PW, Buzbas EO, Petrov DA (2015) Recent selective sweeps
in North American Drosophila melanogaster show signatures of soft
sweeps. PLoS Genetics 11: e1005004.

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005.
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)

## See also

[`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
computes iHH12 with iHS and nSL in one faster pass.

## Examples

``` r
x <- example_phased_gt()
ihh12 <- loci_ihh12(dplyr::group_by(x, population))
ihh12[ihh12$status == "ok", ]
#> # A tibble: 11,063 × 8
#>    group name    chromosome position  freq  ihh12 ihh12_std status
#>    <chr> <chr>   <fct>         <int> <dbl>  <dbl>     <dbl> <fct> 
#>  1 pop1  1_42147 1             42147  0.21 0.0178    -0.636 ok    
#>  2 pop1  1_42815 1             42815  0.09 0.0180    -0.634 ok    
#>  3 pop1  1_43443 1             43443  0.13 0.0179    -0.634 ok    
#>  4 pop1  1_43614 1             43614  0.22 0.0174    -0.640 ok    
#>  5 pop1  1_43914 1             43914  0.31 0.0167    -0.650 ok    
#>  6 pop1  1_44775 1             44775  0.5  0.0173    -0.642 ok    
#>  7 pop1  1_45548 1             45548  0.18 0.0170    -0.646 ok    
#>  8 pop1  1_45633 1             45633  0.28 0.0176    -0.639 ok    
#>  9 pop1  1_45707 1             45707  0.22 0.0175    -0.640 ok    
#> 10 pop1  1_45901 1             45901  0.28 0.0185    -0.627 ok    
#> # ℹ 11,053 more rows
```
