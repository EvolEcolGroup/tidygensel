# Good practice for haplotype-based selection scans

Statistics based on extended haplotype homozygosity (EHH) are among the
most widely used tools to detect recent positive selection. They are
easy to compute, but their power and reliability depend on the data, on
the choice of statistic and parameters, and on how the scores are
normalised and summarised. This vignette collects good practice for
selection scans with `tidygensel` and `tidypopgen`.

The guidance here draws heavily on the comprehensive overview of
EHH-based statistics, their normalisation and downstream analysis by
**Rahman, Smith & Szpiech (2026)**, and on selscan (Szpiech & Hernandez
2014) and its manual: the definitions and rules of `tidygensel` follow
selscan’s current version, v3.1.0, whose results it reproduces wherever
EHH is defined; we adapt their recommendations to the `tidypopgen`
workflow, and refer to the original papers for each statistic. Readers
are encouraged to consult Rahman et al. (2026) for simulations
illustrating the behaviour of each statistic.

``` r

library(tidygensel)
library(tidypopgen)
library(dplyr)
```

## 1. What the statistics detect

When a beneficial allele sweeps through a population faster than
recombination breaks down its haplotype, it leaves a long, low-diversity
haplotype around it. EHH (Sabeti et al. 2002) measures the probability
that two haplotypes carrying a given allele are identical over
increasing distances from a core locus; the statistics below summarise
how slowly it decays.

| statistic | function | compares | best for |
|----|----|----|----|
| iHS (Voight et al. 2006) | [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md) | haplotypes carrying the two alleles, within a population, along a genetic map | incomplete (ongoing) sweeps |
| nSL (Ferrer-Admetlla et al. 2014) | [`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md) | as iHS, but distance in number of loci | incomplete sweeps; no genetic map; robust to recombination rate variation |
| XP-EHH (Sabeti et al. 2007) | [`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md) | all haplotypes of a population with those of a reference population | complete or nearly complete sweeps |
| XP-nSL (Szpiech et al. 2021) | [`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md) | as XP-EHH, distance in number of loci | as XP-EHH, without a genetic map |
| iHH12 (Torres et al. 2018) | [`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md) | all haplotypes, pooling the two most common ones (Garud et al. 2015) | soft sweeps (selection on several haplotypes) |

Following Rahman et al. (2026, section 2.6.2), the choice depends on:

- **Sweep completeness.** Single-population statistics (iHS, nSL)
  contrast haplotypes carrying the two alleles at a locus: they are
  powerful while the selected allele is at intermediate to high
  frequency, but lose power as it approaches fixation, when few
  haplotypes without it remain (and the locus may no longer be
  polymorphic). Cross-population statistics (XP-EHH, XP-nSL) retain
  power for completed sweeps, when a closely related reference
  population is available. A sweep in both populations at the same locus
  cancels out in the cross-population statistics.
- **Hard vs soft sweeps.** When selection acts on several haplotype
  backgrounds, no single haplotype dominates, and iHS and nSL are
  weaker; iHH12 recovers part of the signal by pooling the two most
  common haplotypes.
- **Phasing.** All statistics except iHH12 have unphased versions
  (Szpiech 2024), which treat each individual’s multilocus genotype as a
  haplotype. They avoid phasing errors, but heterozygous genotypes
  contribute little information, so they need larger samples for the
  same power.
- **Genetic map.** iHS and XP-EHH integrate EHH over genetic distance:
  with a dense, accurate recombination map they account for local
  variation in recombination rate, but sparse or heavily interpolated
  maps can distort them. nSL and XP-nSL measure distance in number of
  loci, and are less sensitive to map errors and to recombination rate
  variation (Ferrer-Admetlla et al. 2014).

Since the correlation among statistics is often modest, they tend to
highlight different candidate regions: candidates supported by several
complementary statistics are more convincing than single extreme values
(Rahman et al. 2026).

## 2. Preparing the data

The example dataset has two populations of 50 diploid individuals,
phased, typed at 14,922 loci of a chromosome of 4 Mb with a genetic map.
It was simulated with msprime, with an incomplete sweep in `pop1` at 2
Mb
([`?example_phased_gt`](https://evolecolgroup.github.io/tidygensel/dev/reference/example_phased_gt.md)):

``` r

x <- example_phased_gt()
x
#> # A gen_tibble: 14922 loci
#> # A tibble:     100 × 3
#>    id    population  genotypes
#>    <chr> <chr>      <vctr_SNP>
#>  1 p1_1  pop1        [0,0,...]
#>  2 p1_2  pop1        [0,0,...]
#>  3 p1_3  pop1        [0,1,...]
#>  4 p1_4  pop1        [0,1,...]
#>  5 p1_5  pop1        [0,0,...]
#>  6 p1_6  pop1        [0,1,...]
#>  7 p1_7  pop1        [0,1,...]
#>  8 p1_8  pop1        [1,1,...]
#>  9 p1_9  pop1        [0,1,...]
#> 10 p1_10 pop1        [0,0,...]
#> # ℹ 90 more rows
```

**Loci.** EHH statistics use biallelic SNPs sorted along each
chromosome, without duplicated positions; `tidypopgen` can check and fix
this:

``` r

is_loci_table_ordered(x, ignore_genetic_dist = FALSE)
#> [1] TRUE
```

If the loci are not ordered, use
[`gt_order_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_order_loci.html);
[`find_duplicated_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/find_duplicated_loci.html)
lists duplicated positions.

**Missing data.** Haplotype homozygosity is not defined with missing
genotypes, so loci used in a scan must be complete (selscan also
requires complete data). The best option is usually to impute and phase
the data before the analysis (phasing software imputes missing
genotypes); otherwise, remove loci with missing genotypes in the
populations analysed:

``` r

x <- x %>% select_loci_if(loci_missingness(genotypes) == 0)
```

**Samples.** Scans are computed separately for each group of a grouped
`gen_tibble`, so group individuals by population. Close relatives share
long haplotypes by descent and inflate EHH, so they should be removed
(e.g. with
[`filter_high_relatedness()`](https://evolecolgroup.github.io/tidypopgen/reference/filter_high_relatedness.html)
on a matrix from
[`pairwise_king()`](https://evolecolgroup.github.io/tidypopgen/reference/pairwise_king.html)).
Haplotype homozygosity is estimated less precisely in small samples:
Rahman et al. (2026) show that an incomplete sweep, with the selected
allele at about 70% frequency, can be detected with iHS or nSL in a
sample of 10 diploid individuals, but estimates become noisier and
signals weaker with fewer individuals; unphased statistics need larger
samples, and with small samples a cross-population statistic may retain
more power if a suitable reference population is available.

``` r

x <- group_by(x, population)
```

**Marker density.** Power depends on SNP density and on the distance
between markers; densities of at least about 1 SNP/kb give reasonable
power in many settings (see Rahman et al. 2026 and references therein).
Gaps between markers are handled as in selscan (Voight et al. 2006):
distances across gaps longer than `gap_scale` (20 kb) are down-weighted,
and a core is skipped if the extension reaches a gap longer than
`max_gap` (200 kb). With sparse data (e.g. SNP arrays), increase both,
and consider wider windows when summarising scores (section 5).

**Alleles.** `tidygensel` treats the alternate allele as the derived
one. If ancestral states are known, recode the alleles so that the
alternate allele is the derived one; otherwise, interpret the sign of
iHS and nSL with care and focus on absolute values (which is common
practice anyway, as ancestral alleles linked to an adaptive allele are
also informative; Rahman et al. 2026). Loci with a minor allele
frequency below 5% are excluded by default (`maf`), as in selscan: rare
alleles are young and carry long haplotypes even under neutrality.

## 3. Running the scans

``` r

ihs <- loci_ihs(x)
nsl <- loci_nsl(x)
xpehh <- loci_xpehh(x, pop_a = "pop1", pop_b = "pop2")
xpnsl <- loci_xpnsl(x, pop_a = "pop1", pop_b = "pop2")
ihh12 <- loci_ihh12(x)
```

The same scans run faster in two calls of
[`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
which compute several statistics in one pass and return the same results
(see
[`vignette("tidygensel")`](https://evolecolgroup.github.io/tidygensel/dev/articles/tidygensel.md)):

``` r

single <- loci_ehh_stats(x,
  ihs = stat_ihs(), nsl = stat_nsl(), ihh12 = stat_ihh12()
)
xp <- loci_ehh_stats(x,
  xpehh = stat_xpehh(), xpnsl = stat_xpnsl(),
  pop_a = "pop1", pop_b = "pop2"
)
```

Each result has one row per locus. Loci without a score have a `status`
explaining why (selscan omits them, with a warning in its log):

``` r

count(ihs, group, status)
#> # A tibble: 6 × 3
#>   group status       n
#>   <chr> <fct>    <int>
#> 1 pop1  not_core  9424
#> 2 pop1  ok        4317
#> 3 pop1  edge      1181
#> 4 pop2  not_core  9010
#> 5 pop2  ok        4908
#> 6 pop2  edge      1004
```

- `not_core`: the locus is not a core (minor allele frequency below
  `maf`; for XP statistics, a locus that does not segregate in the two
  populations pooled, which is not used at all).
- `edge`: the extension reached the end of the chromosome before EHH
  decayed. Set `trunc_ok = TRUE` to integrate up to the end instead
  (scores near chromosome ends are then based on truncated curves).
- `gap`: the extension reached a gap longer than `max_gap`.
- `hets` (unphased data only): too many heterozygotes at the core.
- `too_few` (iHS, nSL; XP statistics on unphased data): fewer than 2
  haplotypes (phased data), or fewer than 2 individuals homozygous for
  the allele (unphased data), carry the alternate or the reference
  allele at the core. EHH, a fraction of the pairs of haplotypes that
  are identical, is not defined for fewer than 2 (Rahman et al. 2026),
  so these cores are skipped, whereas selscan scores them. With unphased
  data from small samples this can be many cores; `alt = TRUE`
  (homozygosity as the sum of squared haplotype frequencies) only needs
  one. For XP statistics, it means a population of a single individual
  (unphased data).
- `zero_ihh`: the core was scanned, but one of its integrals is zero
  (e.g. with `cutoff = 1`), so the score, a log ratio, is not defined
  (iHH12, which is not a ratio, never has this status).

If many loci lack scores, the status helps to decide which parameters to
adjust (`maf`, `max_gap`, `max_extend`, `cutoff`), or which regions
(e.g. with unreliable genetic distances) to mask, as discussed by Rahman
et al. (2026). Scattered missing values are not a problem for
window-based summaries.

The defaults and rules follow selscan v3.1.0. EHH is integrated until it
decays to `cutoff = 0.05`, up to `max_extend = 1` Mb from the core, for
iHS (each allele until its own EHH decays), XP-EHH (until the EHH of the
two populations pooled decays) and iHH12 (until EHH12 itself decays).
nSL has no cutoff: its curves are integrated until all haplotypes are
distinct, up to 100 loci; XP-nSL stops on the pooled EHH, up to 100
loci. With `alt = TRUE`, EHH never falls below one over the number of
haplotypes, so iHS and nSL also stop as soon as all haplotypes (for
unphased data, all individuals) are distinct, as in selscan.

## 4. Normalisation

Unstandardised iHS and nSL are correlated with the frequency of the
derived allele (low-frequency alleles are younger, and sit on longer
haplotypes even under neutrality), so they are standardised within bins
of allele frequency across the whole genome (Voight et al. 2006; Rahman
et al. 2026, figures 2 and 3). XP-EHH, XP-nSL and iHH12 do not depend on
allele frequency, but are standardised genome-wide so that scores are on
the same scale across analyses. `tidygensel` returns both the raw and
the standardised scores (`ihs` and `ihs_std`, etc.), standardised across
all chromosomes of the input:

``` r

summary(ihs$ihs_std)
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#> -3.4264 -0.6730  0.0469  0.0000  0.7040  3.3527   20971
```

Good practice:

- Normalise **all chromosomes together** (as is done when the whole
  genome is in one `gen_tibble`). If scans are run separately, bind the
  results and standardise them again with
  [`standardise_by_freq()`](https://evolecolgroup.github.io/tidygensel/dev/reference/standardise_by_freq.md).
- By default there are 100 frequency bins (as in selscan), and loci in
  bins with fewer than 20 scores are not standardised. In this example,
  with about 9,200 scores, a few percent are left without a standardised
  score (in the sparse bins of rare and common alleles):

``` r

table(standardised = !is.na(ihs$ihs_std), ihs$status)
#>             
#> standardised not_core    ok  edge   gap  hets too_few zero_ihh
#>        FALSE    18434   352  2185     0     0       0        0
#>        TRUE         0  8873     0     0     0       0        0
```

- With small datasets, use fewer bins (`n_bins`). In the first 500 kb of
  the example alone, no score would be standardised with 100 bins:

``` r

x_500kb <- x %>% select_loci_if(show_loci(x)$position <= 5e5)
ihs_500kb <- loci_ihs(x_500kb)
sum(!is.na(ihs_500kb$ihs_std))
#> [1] 0
ihs_500kb <- loci_ihs(x_500kb, n_bins = 10)
sum(!is.na(ihs_500kb$ihs_std))
#> [1] 184
```

- Genome-wide normalisation assumes that most of the genome evolves
  neutrally. When possible, normalising empirical scores against scores
  from neutral simulations under a realistic demographic model is
  preferable (Rahman et al. 2026), and also protects against demographic
  histories that inflate haplotype homozygosity genome-wide.

## 5. From scores to candidate regions

A standardised score is not a p-value. By convention, scores with an
absolute value of at least 2 are called extreme (Voight et al. 2006),
but individual extreme scores are noisy. Clusters of extreme scores
provide stronger evidence of a sweep (Voight et al. 2006; Szpiech et
al. 2021), so it is common to look for genomic windows enriched in
extreme scores.
[`windows_extreme_scores()`](https://evolecolgroup.github.io/tidygensel/dev/reference/windows_extreme_scores.md)
follows the approach of selscan’s `norm` (Rahman et al. 2026): it
computes the fraction of extreme scores in non-overlapping windows, and
flags windows in the top 1% and 5% within bins of windows with similar
numbers of scored loci (as the fraction depends on the number of loci):

``` r

win_ihs <- windows_extreme_scores(ihs, n_quantiles = 1)
win_ihs %>% filter(top %in% c(1, 5))
#> # A tibble: 4 × 8
#>   group chromosome   start     end n_loci frac_extreme max_abs_score   top
#>   <chr> <chr>        <dbl>   <dbl>  <dbl>        <dbl>         <dbl> <dbl>
#> 1 pop1  1          1900001 2000000     77        0.247          3.13     5
#> 2 pop1  1          2000001 2100000    138        0.283          3.10     1
#> 3 pop2  1           200001  300000     73        0.164          3.43     1
#> 4 pop2  1          2100001 2200000    137        0.117          3.03     5
```

The example has only 40 windows of 100 kb per population, too few to bin
them by their number of loci, hence a single bin (`n_quantiles = 1`);
with genome-wide data there are thousands of windows. In `pop1`, the
windows in the top 1% and 5% are next to the sweep at 2 Mb. `pop2`,
which had no sweep, has top windows too: some windows are always in the
top 1% and 5%, so these are candidates to examine, not evidence of
selection.

For XP-EHH and XP-nSL, high and low scores (selection in `pop_a` and
`pop_b` respectively) are counted and ranked separately, since they
point to sweeps in different populations:

``` r

win_xp <- windows_extreme_scores(xpehh, n_quantiles = 1)
win_xp %>% filter(top_high %in% c(1, 5) | top_low %in% c(1, 5))
#> # A tibble: 2 × 10
#>   chromosome   start     end n_loci frac_high frac_low max_score min_score
#>   <chr>        <dbl>   <dbl>  <dbl>     <dbl>    <dbl>     <dbl>     <dbl>
#> 1 1          1900001 2000000    320     0.791        0      3.18      1.71
#> 2 1          2000001 2100000    380     1            0      3.27      2.38
#> # ℹ 2 more variables: top_high <dbl>, top_low <dbl>
```

Choosing windows (following Rahman et al. 2026):

- The default window of 100 kb suits dense human data; sparse data (e.g.
  SNP arrays in livestock) need larger windows (e.g. 1 Mb), and very
  dense data can use smaller ones (e.g. 50 kb).
- Require a minimum number of scored loci per window (`min_loci`, 10 by
  default), and reduce the number of bins of windows (`n_quantiles`)
  with few windows.
- The top 1% windows are typically taken as candidates; the top 5% can
  reveal weaker signals.

``` r

library(ggplot2)
ggplot(filter(ihs, !is.na(ihs_std)), aes(position / 1e6, abs(ihs_std))) +
  geom_point(size = 0.4, colour = "grey50") +
  geom_hline(yintercept = 2, linetype = 2) +
  facet_wrap(~group, ncol = 1) +
  labs(x = "position (Mb)", y = "|standardised iHS|") +
  theme_minimal()
```

![](good_practice_files/figure-html/unnamed-chunk-15-1.png)

Finally, candidate regions supported by several statistics (e.g. iHS and
nSL within a population, plus XP-EHH against a reference) are more
convincing:

``` r

win_nsl <- windows_extreme_scores(nsl, n_quantiles = 1)
both <- inner_join(
  filter(win_ihs, top %in% c(1, 5)),
  filter(win_nsl, top %in% c(1, 5)),
  by = c("group", "chromosome", "start", "end"),
  suffix = c("_ihs", "_nsl")
)
select(both, group, chromosome, start, end, top_ihs, top_nsl)
#> # A tibble: 2 × 6
#>   group chromosome   start     end top_ihs top_nsl
#>   <chr> <chr>        <dbl>   <dbl>   <dbl>   <dbl>
#> 1 pop1  1          1900001 2000000       5       1
#> 2 pop1  1          2000001 2100000       1       5
```

iHS and nSL agree only on the two windows on either side of the sweep of
`pop1`, which are also the top windows of XP-EHH (above), while each top
window of `pop2` is flagged by a single statistic. With real data,
neutral simulations under a realistic demographic model give the number
of such windows expected by chance.

## 6. Interpretation and caveats

- **Sign.** In `tidygensel`, as in selscan, positive iHS and nSL mean
  that haplotypes carrying the alternate (derived) allele are longer
  than those carrying the reference allele (note that Voight et al. 2006
  defined iHS with the opposite sign). Positive XP-EHH and XP-nSL mean
  longer haplotypes in `pop_a` than in `pop_b`.
- **Demography.** Bottlenecks and founder events increase haplotype
  homozygosity across the genome and can create clusters of extreme
  scores; population structure and admixture can do the same.
  Normalising against neutral simulations under a realistic demographic
  model helps.
- **Background selection.** Rahman et al. (2026) show that iHS, nSL and
  iHH12 peaks around a sweep remain clear in the presence of background
  selection in their simulations.
- **Recombination.** Regions of low recombination have long haplotypes
  under neutrality; with iHS and XP-EHH, a good genetic map corrects for
  this, while nSL and XP-nSL are less sensitive to recombination rate
  variation.
- **Data quality.** Phasing switch errors break long haplotypes and
  reduce power; unphased statistics are a useful check. Imputation in
  regions of low coverage can create artefactual long haplotypes.
- **Validation.** Scans generate hypotheses: candidates should be
  followed up with other lines of evidence (functional annotation, other
  statistics, independent samples).

## References

Ferrer-Admetlla A, Liang M, Korneliussen T, Nielsen R (2014) On
detecting incomplete soft or hard selective sweeps using haplotype
structure. Molecular Biology and Evolution 31: 1275-1291.

Garud NR, Messer PW, Buzbas EO, Petrov DA (2015) Recent selective sweeps
in North American Drosophila melanogaster show signatures of soft
sweeps. PLoS Genetics 11: e1005004.

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005. <https://doi.org/10.47248/hpgg2606020005>

Sabeti PC, Reich DE, Higgins JM, et al. (2002) Detecting recent positive
selection in the human genome from haplotype structure. Nature 419:
832-837.

Sabeti PC, Varilly P, Fry B, et al. (2007) Genome-wide detection and
characterization of positive selection in human populations. Nature 449:
913-918.

Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
Bioinformatics 40: btae006.

Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
program to perform EHH-based scans for positive selection. Molecular
Biology and Evolution 31: 2824-2827.

Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a
novel haplotype-based scan for local adaptation to study high-altitude
adaptation in rhesus macaques. Evolution Letters 5: 408-421.

Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history has
amplified the effects of background selection across the genome. PLoS
Genetics 14: e1007387.

Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
positive selection in the human genome. PLoS Biology 4: e72.
