# Windows enriched for extreme scores

Clusters of extreme scores are stronger evidence of a sweep than
isolated extreme loci (Voight et al. 2006; Szpiech et al. 2021).
Following selscan's `norm --bp-win` (as described by Rahman, Smith &
Szpiech 2026), each chromosome is divided into non-overlapping windows
of `window_size` bp (from `(k - 1) * window_size + 1` to
`k * window_size`, computed with
[`tidypopgen::windows_stats_generic()`](https://evolecolgroup.github.io/tidypopgen/reference/windows_stats_generic.html)),
and for each window the fraction of loci with an extreme standardised
score is computed. Windows are then grouped into `n_quantiles` bins
according to their number of scored loci (as the fraction of extreme
scores depends on it), and windows whose fraction is at or above the
99th (95th) percentile of their bin are flagged as being in the top 1%
(5%).

## Usage

``` r
windows_extreme_scores(
  scores,
  score = NULL,
  two_sided = NULL,
  window_size = 1e+05,
  crit = 2,
  n_quantiles = 10,
  min_loci = 10
)
```

## Arguments

- scores:

  the output of
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md),
  [`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md),
  [`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/reference/loci_xpehh.md)
  or
  [`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/reference/loci_xpehh.md)
  (or any data frame with columns `chromosome`, `position` and the
  score, plus `group` if computed for several groups).

- score:

  the name of the column with the standardised scores. If `NULL`, the
  single column whose name ends in `_std` is used.

- two_sided:

  if `TRUE`, high and low scores are counted separately (the default for
  XP-EHH and XP-nSL scores); if `FALSE`, absolute scores are used. If
  `NULL`, it is `TRUE` if the score column starts with "xp".

- window_size:

  the size of the windows, in bp.

- crit:

  the threshold for a score to be extreme.

- n_quantiles:

  the number of bins of windows by number of loci.

- min_loci:

  windows with fewer scored loci are not ranked.

## Value

A tibble with one row per window (and group), with columns `group` (if
present in `scores`), `chromosome`, `start`, `end`, `n_loci` (number of
loci with a score), and either `frac_extreme`, `max_abs_score` and `top`
(for absolute scores) or `frac_high`, `frac_low`, `max_score`,
`min_score`, `top_high` and `top_low` (for two-sided scores). `top` is 1
for windows in the top 1% of their bin, 5 for the top 5% (but not 1%),
100 for other ranked windows, and `NA` for windows with fewer than
`min_loci` scored loci.

## Details

For single-population scores (iHS, nSL), a score is extreme if its
absolute value is at least `crit`. For cross-population scores (XP-EHH,
XP-nSL), high (\>= `crit`) and low (\<= `-crit`) scores are counted
separately, as they indicate selection in different populations, and
windows are ranked separately for each.

Differences from selscan's `norm`: the last window of each chromosome is
included (selscan omits it), every window in a bin of the number of loci
is used to compute the percentiles of that bin (selscan's loop leaves
out the first window of each bin but the first), and windows without any
extreme score are never flagged (with selscan's rule, if most windows of
a bin have no extreme scores, all of them are flagged as top 1%).

## References

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005.
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)

Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a
novel haplotype-based scan for local adaptation to study high-altitude
adaptation in rhesus macaques. Evolution Letters 5: 408-421.

Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
positive selection in the human genome. PLoS Biology 4: e72.

## Examples

``` r
x <- example_phased_gt()
nsl <- loci_nsl(dplyr::group_by(x, population))
windows_extreme_scores(nsl, window_size = 50000, min_loci = 5)
#> # A tibble: 26 × 8
#>    group chromosome  start    end n_loci frac_extreme max_abs_score   top
#>    <chr> <chr>       <dbl>  <dbl>  <dbl>        <dbl>         <dbl> <dbl>
#>  1 pop1  1               1  50000      3       0              0.920    NA
#>  2 pop1  1           50001 100000     14       0              1.95    100
#>  3 pop1  1          100001 150000     33       0              1.61    100
#>  4 pop1  1          150001 200000     23       0.0435         2.22      1
#>  5 pop1  1          200001 250000     21       0.0476         2.20      1
#>  6 pop1  1          250001 300000     15       0              1.43    100
#>  7 pop1  1          300001 350000     17       0              1.97    100
#>  8 pop1  1          350001 400000     20       0              1.81    100
#>  9 pop1  1          400001 450000     12       0.0833         2.09      1
#> 10 pop1  1          450001 500000     18       0              1.72    100
#> # ℹ 16 more rows
```
