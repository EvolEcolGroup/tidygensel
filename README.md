# tidygensel

<!-- badges: start -->
<!-- badges: end -->

`tidygensel` computes haplotype-based statistics to detect positive
selection (EHH, iHS, nSL, XP-EHH, XP-nSL and iHH12) on the `gen_tibble`
objects of
[tidypopgen](https://github.com/EvolEcolGroup/tidypopgen), for phased
haplotypes and, except iHH12, for unphased genotypes (multilocus genotypes,
as in selscan 2.0).

The statistics follow the definitions and conventions of
[selscan](https://github.com/szpiech/selscan) (Szpiech & Hernandez 2014;
Szpiech 2024; Rahman, Smith & Szpiech 2026), and reproduce its results
(see [Validation](#validation)), but are computed differently: each
chromosome is swept once in each direction with a positional
Burrows-Wheeler transform, reading the genotypes straight from the file
backed matrix of the `gen_tibble`. The cost of a scan is linear in the number
of haplotypes and loci, and depends little on how far EHH extends from each
core.

## Installation

```r
# install.packages("remotes")
remotes::install_github("EvolEcolGroup/tidypopgen@speed_to_merge")
remotes::install_github("EvolEcolGroup/tidygensel")
```

## Documentation

The website of tidygensel (its help pages and articles) is built by GitHub
Actions from the branch `main`. While the repository is private, the website
is not published on GitHub Pages: read it with
[privatesite](https://github.com/EvolEcolGroup/privatesite), which uses the
same GitHub token as the installation of tidygensel:

``` r
pak::pak("EvolEcolGroup/privatesite")
privatesite::browse_site("EvolEcolGroup/tidygensel")
```

## Phased data

Phased genotypes are stored in the usual file backed matrix, with one byte
per genotype: `0|0` = 0, `0|1` = 1, `1|1` = 2, missing = 3 and `1|0` = 4.
Bytes 0 to 3 thus mean the same as in unphased data, and the `code256` of the
matrix, `code_phased` (`c(0, 1, 2, NA, 1, NA, ...)`), translates bytes into
dosages, so that all `tidypopgen` functions treat phased data as ordinary
genotypes. `is_phased()` recognises phased data from their `code256`.

`tidypopgen::gen_tibble()` with `phased = TRUE` creates a phased
`gen_tibble` from a phased VCF file or from a matrix of haplotypes.

## Example

```r
library(tidygensel)
x <- example_phased_gt() # 2 populations x 62 individuals, 2000 loci
x_grouped <- dplyr::group_by(x, population)

# iHS and nSL, for each population (with standardised scores)
ihs <- loci_ihs(x_grouped)
nsl <- loci_nsl(x_grouped)

# XP-EHH and XP-nSL of pop1 against pop2
xpehh <- loci_xpehh(x_grouped, pop_a = "pop1", pop_b = "pop2")

# iHH12 (soft sweeps)
ihh12 <- loci_ihh12(x_grouped)

# windows enriched in extreme scores
windows_extreme_scores(nsl, window_size = 50000, min_loci = 5)

# unphased versions (selscan 2.0) on the same data
ihs_unphased <- loci_ihs(x_grouped, phased = FALSE)

# EHH decay around a locus
decay <- ehh_decay(x, locus = "Locus1000", window = 50000)
```

## Validation

On selscan's example data, with default parameters, `tidygensel` gives the
same values as selscan v3.1.0 (to the 6 digits printed by selscan) for
every statistic, phased and unphased, and scores the same loci, except the
unphased cores where EHH is undefined (below):

| statistic | phased | unphased |
|-----------|--------|----------|
| iHS | 4782 / 4782 loci (also v3.0.1; v2.0.0 differs at 56 exact ties between EHH and the cutoff) | 2200 / 2200 loci (also v3.0.1) |
| nSL | 5374 / 5374 loci (also v2.0.0) | 2161 / 2161 loci (also v3.0.1) |
| XP-EHH | 12737 / 12737 loci | 12831 / 12831 loci |
| XP-nSL | 12737 / 12737 loci | 12831 / 12831 loci |
| iHH12 | 5392 / 5392 loci | (not defined) |

The same holds with `alt = TRUE` (phased), `keep_low_freq = TRUE`, gaps
longer than `gap_scale` and `max_gap`, and for XP statistics from VCF
input. Earlier versions of selscan differ from v3.1.0, and from
`tidygensel`, where v3.1.0 changed their rules: v3.0.1 applied the EHH
cutoff to phased nSL, ignored `max_gap` for phased iHS and nSL, and skipped
most unphased XP cores; v2.0.0 and v3.0.1 used the loci that are
monomorphic in the pooled sample to build XP haplotypes, and stopped iHH12
when the EHH of all haplotypes, rather than EHH12, reached the cutoff; v2.0.0
stopped the complementary curves of unphased nSL with the homozygous ones.
Unlike selscan, `tidygensel` does not score a core where fewer than 2
haplotypes (phased data), or fewer than 2 individuals homozygous for an
allele (unphased data), carry the derived or the ancestral allele (status
`too_few`): EHH, a fraction of pairs of haplotypes, is undefined for fewer
than 2 (selscan sets EHH to 1 at the core). With the default `maf = 0.05`
this only affects phased data with at most 20 haplotypes, but many
unphased cores in small samples: 3346 unphased iHS cores of the example (25
individuals) are scored by selscan v3.1.0 but not by `tidygensel`. These differences between selscan versions, and
the choices made, are discussed in `dev_notes/decisions.md`. In addition, a
slow but transparent, independent R implementation of selscan's rules (in the
tests) agrees with `tidygensel` to 1e-10 over a range of parameters.

## Acknowledgements

The definitions of the statistics, their default parameters, the
normalisation and the window-based outlier analysis follow selscan and its
documentation, in particular the description of selscan 3 by Rahman, Smith &
Szpiech (2026), which also informed the guidance on good practice in the
vignettes. The example data are the example data distributed with selscan
(GPL-3).

## Speed

On a dataset of 2 populations of 500 diploid individuals (1000 haplotypes
each) and 100,000 loci (one chromosome; seconds, laptop CPU; selscan times
include reading its text input files, while `tidygensel` reads the file
backed matrix of an existing `gen_tibble`):

| analysis | tidygensel, 1 thread | selscan v3.0.1, 1 thread | tidygensel, 4 threads | selscan v3.0.1, 4 threads |
|----------|-----------|-----------|-----------|-----------|
| iHS | 1.1 | 159 | 0.44 | 59 |
| nSL | 1.1 | 176 | 0.41 | 62 |
| iHH12 | 2.3 | 32 | 1.0 | 14 |
| XP-EHH | 8.2 | 195 | 4.2 | 76 |
| XP-nSL | 7.0 | 185 | 3.5 | 75 |

The scripts are in `benchmarks/`. A formal benchmark on the datasets of
Rahman, Smith & Szpiech (2025) is planned.

## Vignettes

- `vignette("tidygensel")`: getting started.
- `vignette("good_practice")`: good practice for selection scans (choice of
  statistics, data preparation, normalisation, outlier windows,
  interpretation), based on Rahman, Smith & Szpiech (2026).

## References

- Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
  analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
  <https://doi.org/10.47248/hpgg2606020005>
- Rahman A, Smith TQ, Szpiech ZA (2025) Fast and memory-efficient dynamic
  programming approach for large-scale EHH-based selection scans. Molecular
  Biology and Evolution 42(11): msaf275.
- Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. Molecular
  Biology and Evolution 31: 2824-2827.
- Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
  Bioinformatics 40: btae006.
- Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history has
  amplified the effects of background selection across the genome. PLoS
  Genetics 14: e1007387.
- Durbin R (2014) Efficient haplotype matching and storage using the
  positional Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.
