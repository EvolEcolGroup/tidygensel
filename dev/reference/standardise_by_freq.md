# Standardise scores within allele frequency bins

Haplotype-based scores such as iHS and nSL depend on the frequency of
the core allele, and are standardised by subtracting the mean and
dividing by the standard deviation of the scores of loci with a similar
frequency (Voight et al. 2006). As in selscan's `norm` (Rahman et al.
2026), the frequency range \[0, 1) is divided into `n_bins` bins of
equal width, the mean and (sample) standard deviation are computed
within each bin, and loci in bins with fewer than `min_n` scores (or
whose scores are all equal) are given `NA`. With `freq = NULL` (or
`n_bins = 1`), the scores are standardised genome-wide, as done for
XP-EHH and XP-nSL.

## Usage

``` r
standardise_by_freq(score, freq = NULL, n_bins = 100, min_n = 20)
```

## Arguments

- score:

  a numeric vector of unstandardised scores (`NA` for loci without a
  score; infinite scores are also ignored).

- freq:

  the frequency of the alternate allele at each locus, or `NULL` to
  standardise genome-wide.

- n_bins:

  the number of frequency bins.

- min_n:

  the minimum number of scores in a bin for its loci to be standardised.

## Value

a numeric vector of standardised scores.

## Details

The standardisation should use all the loci of the genome: the scores
returned by
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)
and
[`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)
are already standardised across all the chromosomes of their input. Use
this function to standardise scores computed in separate runs (e.g.
after binding the results of several chromosomes).

## References

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005.
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)

Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
positive selection in the human genome. PLoS Biology 4: e72.

## Examples

``` r
score <- c(rnorm(50, 1), rnorm(50, -1))
freq <- rep(c(0.2, 0.8), each = 50)
standardise_by_freq(score, freq, n_bins = 10)
#>   [1] -1.216411e+00  3.266229e-01 -2.183249e+00  8.343750e-02  6.680072e-01
#>   [6]  1.159115e+00 -1.609565e+00 -1.419120e-01 -1.389984e-01 -1.748914e-01
#>  [11] -4.274966e-01  6.749324e-01  2.013531e+00 -1.431686e+00  5.662863e-01
#>  [16] -1.647964e+00 -3.979599e-01  3.959820e-02  5.947813e-01 -7.634183e-01
#>  [21]  5.250179e-01  4.269535e-01 -1.127391e+00  7.763443e-01  1.848989e+00
#>  [26] -2.202096e-03 -7.837134e-01  7.376276e-02 -6.820553e-01 -1.321143e+00
#>  [31]  9.605236e-01  2.531435e-01  3.157806e-01  1.602012e+00  1.930663e-01
#>  [36] -3.627373e-02 -1.691845e+00 -1.716585e-01 -2.035459e-01  1.083515e+00
#>  [41]  1.539133e-01 -5.071240e-01  4.205628e-02 -1.457880e-01  5.032456e-01
#>  [46]  2.657076e+00  1.320047e-01  6.271386e-01  1.988053e-01 -1.693367e+00
#>  [51]  6.179619e-01 -4.741711e-01 -4.374648e-01 -2.148882e-01 -2.046290e-01
#>  [56]  3.094293e-01 -2.480814e+00  2.416708e+00 -5.907476e-01 -2.302725e-02
#>  [61]  8.276884e-01 -8.909885e-01  8.668223e-01 -4.767990e-01 -1.397348e+00
#>  [66] -1.198042e+00  8.185107e-01 -1.037376e-01  2.489609e-01 -1.913007e+00
#>  [71] -1.687022e+00  4.692252e-02  1.087525e+00  3.475056e-05  1.068725e+00
#>  [76]  2.838208e-01  3.656706e-01 -3.424607e-01 -6.370994e-02 -3.230863e-01
#>  [81]  1.667543e+00  1.049062e+00  5.060187e-01  3.157498e-01 -7.755517e-01
#>  [86]  8.634455e-01 -2.814997e+00 -3.876728e-01  1.948751e-01 -6.112301e-01
#>  [91]  1.852886e-01  8.165787e-01  8.023610e-01 -2.714852e-01  2.465106e-01
#>  [96]  1.419083e+00 -5.839694e-01  7.012178e-01  1.067275e+00 -5.269371e-01
```
