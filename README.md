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

Reading phased VCF files will be added to `tidypopgen`; for now,
`gen_tibble_phased()` creates a phased `gen_tibble` from a matrix of
haplotypes.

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
same values as these versions of selscan (to the 6 digits printed by
selscan) at the loci that both score; each cell also says whether they
score the same loci:

| statistic | phased | unphased |
|-----------|--------|----------|
| iHS | selscan v3.0.1, same loci; v2.0.0, same loci, except for the values at exact ties between EHH and the cutoff (56 of 4782 loci) | the rules of selscan v2.0.3, checked against the R implementation below rather than a selscan binary (v2.0.0 had a bug, fixed in v2.0.3), except that `tidygensel` skips the cores with fewer than 2 individuals homozygous for one of the alleles (see below) |
| nSL | selscan v2.0.0, same loci | selscan v2.0.0 at the 2181 loci both score; v2.0.0 also scores 1265 cores with a single individual homozygous for one of the alleles, which `tidygensel` skips (see below) |
| XP-EHH | selscan v3.0.1, same loci; v2.0.0, which also scores 35 cores that are monomorphic in the pooled sample | selscan v2.0.0, which also scores these 35 cores |
| XP-nSL | as XP-EHH | as XP-EHH |
| iHH12 | selscan v3.0.1, same loci (v2.0.0 scores the same loci, but its values cover only one direction, a bug fixed in v2.0.3) | (not defined) |

selscan v3.0.1 gives different results for phased nSL (it stops
integrating at the EHH cutoff, which nSL does not have) and for unphased
data. Unlike selscan, `tidygensel` does not score a core where fewer than 2
haplotypes (phased data), or fewer than 2 individuals homozygous for an
allele (unphased data), carry the derived or the ancestral allele (status
`too_few`): EHH, a fraction of pairs of haplotypes, is undefined for fewer
than 2 (selscan sets EHH to 1 at the core). With the default `maf = 0.05`
this only affects phased data with at most 20 haplotypes, but many
unphased cores in small samples: 3360 of the 5574 unphased cores of the
example (25 individuals). These differences between selscan versions, and
the choices made, are discussed in `DECISIONS.md`. In addition, a slow but transparent,
independent R implementation of selscan's rules (in the tests) agrees with
`tidygensel` to 1e-10 over a range of parameters.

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
