# tidygensel

<!-- badges: start -->
<!-- badges: end -->

`tidygensel` computes haplotype-based statistics to detect positive
selection (EHH, iHS, nSL, XP-EHH and XP-nSL) on the `gen_tibble` objects of
[tidypopgen](https://github.com/EvolEcolGroup/tidypopgen), for phased
haplotypes and for unphased genotypes (multilocus genotypes, as in selscan
2.0).

The statistics follow the definitions and conventions of
[selscan](https://github.com/szpiech/selscan), and reproduce its results
(see [Validation](#validation)), but are computed differently: each
chromosome is swept once in each direction with a positional
Burrows-Wheeler transform, reading the genotypes straight from the file
backed matrix of the `gen_tibble`. The cost of a scan is linear in the number
of haplotypes and loci, and does not depend on how far EHH extends from each
core.

## Installation

```r
# install.packages("remotes")
remotes::install_github("EvolEcolGroup/tidypopgen@speed_to_merge")
remotes::install_github("EvolEcolGroup/tidygensel")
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

# unphased versions (selscan 2.0) on the same data
ihs_unphased <- loci_ihs(x_grouped, phased = FALSE)

# EHH decay around a locus
decay <- ehh_decay(x, locus = "Locus1000", window = 50000)
```

## Validation

On selscan's example data, with default parameters, `tidygensel` gives the
same set of scored loci and the same values (to the 6 digits printed by
selscan) as:

| statistic | phased | unphased |
|-----------|--------|----------|
| iHS | selscan v3.0.1 (and v2.0.0 except for exact ties with the EHH cutoff) | selscan v2.0.3 rules (v2.0.0 had a bug, fixed in v2.0.3) |
| nSL | selscan v2.0.0 | selscan v2.0.0 |
| XP-EHH | selscan v2.0.0 and v3.0.1 | selscan v2.0.0 |
| XP-nSL | selscan v2.0.0 and v3.0.1 | selscan v2.0.0 |

The few places where selscan versions disagree are discussed in
`DECISIONS.md`. In addition, a slow but literal R transcription of selscan's
algorithm (in the tests) agrees with `tidygensel` to 1e-10 over a range of
parameters.

## References

- Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. Molecular
  Biology and Evolution 31: 2824-2827.
- Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
  Bioinformatics 40: btae006.
- Durbin R (2014) Efficient haplotype matching and storage using the
  positional Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.
