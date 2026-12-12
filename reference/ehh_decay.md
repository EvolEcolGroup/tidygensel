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
if grouped), `name`, `position`, `distance` (in bp, negative before the
focal locus), `genetic_distance` (from `genetic_dist`), and the EHH of
each category of haplotypes: `ehh1`, `ehh0` and `ehh` for phased data,
`ehh2`, `ehh0` and `ehh` for unphased data.

## Details

As in
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md),
loci with a minor allele frequency below `maf` are not used to build
haplotypes, unless `keep_low_freq = TRUE`; the focal locus is always
used.

With `alt = TRUE`, EHH is the sum of squared haplotype frequencies, as
in
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md).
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
decay <- ehh_decay(x, locus = "Locus1000", window = 50000)
head(decay)
#> # A tibble: 6 × 7
#>   name     position distance genetic_distance  ehh1   ehh0    ehh
#>   <chr>       <int>    <int>            <dbl> <dbl>  <dbl>  <dbl>
#> 1 Locus866   255600   -48001          -0.0480 0.141 0.0317 0.0261
#> 2 Locus869   256000   -47601          -0.0476 0.141 0.0317 0.0261
#> 3 Locus874   258000   -45601          -0.0456 0.141 0.0319 0.0263
#> 4 Locus877   258402   -45199          -0.0452 0.141 0.0329 0.0270
#> 5 Locus878   258799   -44802          -0.0448 0.141 0.0329 0.0270
#> 6 Locus879   259200   -44401          -0.0444 0.141 0.0329 0.0270
```
