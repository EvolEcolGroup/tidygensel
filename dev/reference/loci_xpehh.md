# Cross-population EHH (XP-EHH) and XP-nSL

`loci_xpehh()` computes the cross-population extended haplotype
homozygosity (XP-EHH, Sabeti et al. 2007) and `loci_xpnsl()` its
SNP-based equivalent (XP-nSL, Szpiech et al. 2021) at each locus,
comparing population `pop_a` to the reference population `pop_b`, for
phased haplotypes or, as in selscan 2.0 (Szpiech 2024), unphased
multilocus genotypes. The definitions follow selscan (Rahman et al.
2026).

## Usage

``` r
loci_xpehh(
  .x,
  pop_a = NULL,
  pop_b = NULL,
  cutoff = 0.05,
  max_extend = 1e+06,
  gap_scale = 20000,
  max_gap = 2e+05,
  trunc_ok = FALSE,
  alt = FALSE,
  map = c("genetic", "physical"),
  phased = NULL,
  n_cores = 1
)

loci_xpnsl(
  .x,
  pop_a = NULL,
  pop_b = NULL,
  cutoff = 0.05,
  max_extend = 100,
  gap_scale = 20000,
  max_gap = 2e+05,
  trunc_ok = FALSE,
  alt = FALSE,
  phased = NULL,
  n_cores = 1
)
```

## Arguments

- .x:

  a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html)
  grouped by population.

- pop_a:

  the name of the group of interest: its value in the grouping column,
  compared as a character string, as in the `group` column of
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md).
  `NA` is the group of the individuals whose value is `NA` (which
  [`dplyr::group_by()`](https://dplyr.tidyverse.org/reference/group_by.html)
  keeps as a group of its own).

- pop_b:

  the name of the reference group (as for `pop_a`). If `pop_a` and
  `pop_b` are both `NULL` and `.x` has exactly two groups, the first is
  used as `pop_a` and the second as `pop_b`.

- cutoff:

  value of the EHH of the two populations pooled together at which the
  extension stops (for both XP-EHH and XP-nSL).

- max_extend:

  maximum extension from the core, in bp for XP-EHH (default 1 Mb) and
  in loci for XP-nSL (default 100). Set to 0 or a negative value for no
  limit.

- gap_scale:

  gaps between loci longer than this (in bp) have their distance scaled
  by `gap_scale / gap`.

- max_gap:

  a core is skipped if its extension reaches a gap between loci longer
  than this (in bp).

- trunc_ok:

  if `TRUE`, cores whose extension reaches the end of the chromosome
  before stopping are integrated up to the end, rather than skipped.

- alt:

  if `TRUE`, homozygosity is computed as the sum of squared haplotype
  frequencies, rather than from pairs of haplotypes (selscan's `--alt`).
  This never falls below 1 / m in a class of m haplotypes, so iHS and
  nSL then also stop extending once all haplotypes (individuals, for
  unphased data) are distinct, as selscan v3.1.0 does.

- map:

  for XP-EHH, either "genetic" (the default, using the `genetic_dist`
  column of the loci table) or "physical" (using the physical position
  in Mb, as selscan's `--pmap`).

- phased:

  `NULL` (the default) to use the phased statistics if the data are
  phased (see
  [`is_phased()`](https://evolecolgroup.github.io/tidypopgen/reference/is_phased.html))
  and the unphased ones otherwise; `FALSE` to use the unphased
  statistics on phased data.

- n_cores:

  number of threads. With very large samples (more than about 300,000
  haplotypes) the scan is limited by the memory of the machine rather
  than by its processor, and can be faster with fewer threads (e.g. 4
  instead of 8): it is worth timing a few values.

## Value

A tibble with one row per locus, with columns `name`, `chromosome`,
`position`, `freq_a` and `freq_b` (frequency of the alternate allele in
each population), `ihh_a` and `ihh_b` (`sl_a` and `sl_b` for XP-nSL),
the unstandardised (`xpehh`, `xpnsl`) and standardised (`xpehh_std`,
`xpnsl_std`) scores, and `status` (see
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)).

## Details

For each core, EHH of all haplotypes of each population is integrated
outwards (from the homozygosity at the core itself) until the EHH of the
two populations pooled together decays to `cutoff`, giving `ihh_a` and
`ihh_b` (`sl_a` and `sl_b` for XP-nSL). The unstandardised score is
`log10(ihh_a / ihh_b)`, so that positive values suggest selection in
`pop_a`. Scores are standardised genome-wide, with the mean and standard
deviation of the unstandardised scores of all loci with a score (Rahman
et al. 2026, Eq. 15), in the `xpehh_std` (or `xpnsl_std`) column. This
includes the loci where `pop_a` carries only the derived allele
(`freq_a = 1`), which selscan's `norm --xpehh` and `--xpnsl` leave out,
as a side effect of using a single frequency bin `[0, 1)`: the
standardised scores can therefore differ slightly from selscan's (by up
to 0.008 on selscan's example data). Distances, gaps and truncation are
handled as for
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)
(iHS for XP-EHH, nSL for XP-nSL, where each locus counts as a distance
of 1). The loci that segregate in the two populations pooled together
are used to build haplotypes and as cores (there is no filter on allele
frequency). Loci that are monomorphic in the pooled sample are not used,
as in selscan v3.1.0: they split no haplotypes, but would count in the
distance of XP-nSL and change the gap scaling. Loci can not have missing
genotypes. With unphased data, a population of a single individual has a
single multilocus genotype, whose EHH (a fraction of pairs) is
undefined: all cores then have status "too_few" (unless `alt = TRUE`).

## References

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005.
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)

Sabeti PC, Varilly P, Fry B, et al. (2007) Genome-wide detection and
characterization of positive selection in human populations. Nature 449:
913-918.

Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a
novel haplotype-based scan for local adaptation to study high-altitude
adaptation in rhesus macaques. Evolution Letters 5: 408-421.

Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
Bioinformatics 40: btae006.

## See also

[`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
computes XP-EHH and XP-nSL (or one of them with several sets of
parameters) in one faster pass.

## Examples

``` r
x <- example_phased_gt()
x <- dplyr::group_by(x, population)
xp <- loci_xpehh(x, pop_a = "pop1", pop_b = "pop2")
xp[xp$status == "ok", ]
#> # A tibble: 14,801 × 10
#>    name    chromosome position freq_a freq_b   ihh_a   ihh_b  xpehh xpehh_std
#>    <chr>   <fct>         <int>  <dbl>  <dbl>   <dbl>   <dbl>  <dbl>     <dbl>
#>  1 1_15834 1             15834   0.67   0.44 0.00502 0.00418 0.0793    -0.179
#>  2 1_16673 1             16673   0.02   0    0.00595 0.00515 0.0629    -0.236
#>  3 1_17142 1             17142   0      0.06 0.00613 0.00487 0.0999    -0.107
#>  4 1_17315 1             17315   0      0.01 0.00631 0.00517 0.0868    -0.153
#>  5 1_17373 1             17373   0.43   0.14 0.00524 0.00471 0.0461    -0.295
#>  6 1_17617 1             17617   0.06   0.12 0.00549 0.00470 0.0673    -0.221
#>  7 1_17689 1             17689   0      0.01 0.00600 0.00496 0.0829    -0.166
#>  8 1_17778 1             17778   0      0.01 0.00600 0.00497 0.0820    -0.169
#>  9 1_17948 1             17948   0.17   0.06 0.00561 0.00458 0.0881    -0.148
#> 10 1_18060 1             18060   0      0.01 0.00577 0.00460 0.0982    -0.113
#> # ℹ 14,791 more rows
#> # ℹ 1 more variable: status <fct>
```
