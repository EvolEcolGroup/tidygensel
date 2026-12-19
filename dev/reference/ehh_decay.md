# Decay of extended haplotype homozygosity around a locus

Computes extended haplotype homozygosity (EHH, Sabeti et al. 2002) at
each locus within `window` bp of a focal locus, for the haplotypes
carrying the alternate and the reference allele at the focal locus, and
for all haplotypes (selscan's `--ehh`). For unphased data, EHH is
computed for the multilocus genotypes of individuals homozygous for the
alternate (`ehh2`) and reference (`ehh0`) allele at the focal locus
(Szpiech 2024).

## Usage

``` r
ehh_decay(
  .x,
  locus,
  window = 1e+05,
  maf = 0.05,
  keep_low_freq = FALSE,
  alt = FALSE,
  phased = NULL
)
```

## Arguments

- .x:

  a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
  possibly grouped by population (in which case EHH is computed
  separately for each group).

- locus:

  the name of the focal locus (as in `show_loci(.x)$name`) or its index
  in the loci table. If the names of the loci are integers (a
  `gen_tibble` read with `names_as_int = TRUE`), a number is taken as a
  name, not as an index.

- window:

  the distance (in bp) from the focal locus, in each direction, over
  which to compute EHH.

- maf:

  minimum minor allele frequency of core loci (and, unless
  `keep_low_freq = TRUE`, of loci used to build haplotypes).

- keep_low_freq:

  if `TRUE`, loci with a minor allele frequency below `maf` are used to
  build haplotypes (but are still not used as cores).

- alt:

  if `TRUE`, homozygosity is computed as the sum of squared haplotype
  frequencies, rather than from pairs of haplotypes (selscan's `--alt`).
  This never falls below 1 / m in a class of m haplotypes, so iHS and
  nSL then also stop extending once all haplotypes (individuals, for
  unphased data) are distinct, as selscan v3.1.0 does.

- phased:

  `NULL` (the default) to use the phased statistics if the data are
  phased (see
  [`is_phased()`](https://evolecolgroup.github.io/tidypopgen/reference/is_phased.html))
  and the unphased ones otherwise; `FALSE` to use the unphased
  statistics on phased data.

## Value

a tibble with one row per locus used within the window (loci removed by
the `maf` filter, which is applied separately in each group, are
omitted), for each group if `.x` is grouped, with columns `group` (only
if grouped), `name`, `chromosome` and `position` (as in the loci table,
and in the results of
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
so that, e.g.,
[`tidypopgen::gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
finds the original names of loci read with `names_as_int = TRUE`),
`distance` (in bp, negative before the focal locus), `genetic_distance`
(from `genetic_dist`), and the EHH of each category of haplotypes:
`ehh1`, `ehh0` and `ehh` for phased data, `ehh2`, `ehh0` and `ehh` for
unphased data.

## Details

As in
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
loci with a minor allele frequency below `maf` are not used to build
haplotypes, unless `keep_low_freq = TRUE`; the focal locus is always
used.

With `alt = TRUE`, EHH is the sum of squared haplotype frequencies, as
in
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md).
This differs from selscan's `--ehh --alt` (v2.1.0 and v3.0.1), where
each group of `g` identical haplotypes contributes `choose(g, 2) + g` (0
if `g = 1`), divided by `choose(n, 2) + n` for `n` haplotypes. For
example, at a focal locus where 7 and 43 of 50 haplotypes carry the two
alleles, the EHH of all haplotypes is `(7^2 + 43^2) / 50^2 = 0.7592`
here, and `(28 + 946) / 1275 = 0.7639` in selscan. With `alt = FALSE`,
phased data give the values of selscan's `--ehh` (v2.1.0).

## References

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005.
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)

Sabeti PC, Reich DE, Higgins JM, et al. (2002) Detecting recent positive
selection in the human genome from haplotype structure. Nature 419:
832-837.

## Examples

``` r
x <- example_phased_gt()
# a locus close to the sweep of pop1 in the example data
decay <- ehh_decay(dplyr::group_by(x, population),
  locus = "1_1970366", window = 3e5
)
head(decay)
#> # A tibble: 6 × 9
#>   group name    chromosome position distance genetic_distance   ehh1  ehh0   ehh
#>   <chr> <chr>   <fct>         <int>    <int>            <dbl>  <dbl> <dbl> <dbl>
#> 1 pop1  1_1670… 1           1670825  -299541           -0.300 0.0128 0.182 0.138
#> 2 pop1  1_1677… 1           1677569  -292797           -0.293 0.0128 0.182 0.138
#> 3 pop1  1_1684… 1           1684603  -285763           -0.286 0.0128 0.182 0.138
#> 4 pop1  1_1685… 1           1685723  -284643           -0.285 0.0128 0.182 0.138
#> 5 pop1  1_1686… 1           1686055  -284311           -0.284 0.0128 0.182 0.138
#> 6 pop1  1_1687… 1           1687400  -282966           -0.283 0.0128 0.182 0.138
```
