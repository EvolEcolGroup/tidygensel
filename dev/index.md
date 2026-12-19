# tidygensel

`tidygensel` computes haplotype-based statistics to detect positive
selection (EHH, iHS, nSL, XP-EHH, XP-nSL and iHH12) on the `gen_tibble`
objects of [tidypopgen](https://github.com/EvolEcolGroup/tidypopgen),
for phased haplotypes and, except iHH12, for unphased genotypes
(multilocus genotypes, as in selscan 2.0).

The statistics follow the definitions and conventions of
[selscan](https://github.com/szpiech/selscan) (Szpiech & Hernandez 2014;
Szpiech 2024; Rahman, Smith & Szpiech 2026), and reproduce the results
of its current version, v3.1.0, wherever EHH is defined (see
[Validation](#validation)), but are computed differently: each
chromosome is swept once in each direction with a positional
Burrows-Wheeler transform, reading the genotypes straight from the file
backed matrix of the `gen_tibble`. The cost of a scan is linear in the
number of haplotypes and loci, and grows far more slowly than selscan’s
with how far EHH extends from each core.

A full description of the algorithm and implementation is found in [Han
& Manica
(2026)](https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1).

To run the same scans from the command line, directly on VCF files and
without R, use [gensel](https://github.com/EvolEcolGroup/gensel), which
is built on the same C++ code as `tidygensel`.

## Installation

A precompiled version of tidygensel is available from
[R-universe](https://evolecolgroup.r-universe.dev/tidygensel). Install
it, together with its dependencies, with:

``` r

install.packages("tidygensel",
  repos = c("https://evolecolgroup.r-universe.dev",
            "https://cloud.r-project.org"))
```

To build the development version from GitHub instead:

``` r

# install.packages("remotes")
remotes::install_github("EvolEcolGroup/tidypopgen@dev")
remotes::install_github("EvolEcolGroup/tidygensel")
```

## Documentation

The help pages and the articles (see [Vignettes](#vignettes)) are on the
[website](https://evolecolgroup.github.io/tidygensel/), built from the
branch `main`.

## Phased data

Phased genotypes are stored in a file backed matrix (the standard format
of `tidypopgen`), with one byte per genotype. Each byte stores a phased
genotype, and the matrix’s `code256`, `code_phased`, gives the dosage
that `tidypopgen` reads for it:

| byte | genotype | dosage (`code_phased`) |
|-----:|----------|-----------------------:|
|    0 | 0\|0     |                      0 |
|    1 | 0\|1     |                      1 |
|    2 | 1\|1     |                      2 |
|    3 | missing  |                   `NA` |
|    4 | 1\|0     |                      1 |

Bytes 0 to 3 mean the same as in unphased data; only the second
orientation of a heterozygote (`1|0`) needs a new byte. All `tidypopgen`
functions therefore treat phased data as ordinary genotypes, and
[`is_phased()`](https://evolecolgroup.github.io/tidypopgen/reference/is_phased.html)
recognises phased data from their `code256`.

[`tidypopgen::gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html)
with `phased = TRUE` creates a phased `gen_tibble` from a phased VCF
file or from a matrix of haplotypes.

## Example

``` r

library(tidygensel)
x <- example_phased_gt() # 2 populations x 50 individuals, 14,922 loci
x_grouped <- dplyr::group_by(x, population)

# iHS and nSL, for each population (with standardised scores)
ihs <- loci_ihs(x_grouped)
nsl <- loci_nsl(x_grouped)

# XP-EHH and XP-nSL of pop1 against pop2
xpehh <- loci_xpehh(x_grouped, pop_a = "pop1", pop_b = "pop2")

# iHH12 (soft sweeps)
ihh12 <- loci_ihh12(x_grouped)

# several statistics in one faster call: a list of tibbles, each identical
# to the separate call (res$ihs to loci_ihs(x_grouped), ...)
res <- loci_ehh_stats(x_grouped,
  ihs = stat_ihs(), nsl = stat_nsl(), ihh12 = stat_ihh12()
)

# windows enriched in extreme scores
windows_extreme_scores(nsl, n_quantiles = 1)

# unphased versions (selscan 2.0) on the same data
ihs_unphased <- loci_ihs(x_grouped, phased = FALSE)

# EHH decay around a locus
decay <- ehh_decay(x_grouped, locus = "1_1970366", window = 3e5)
```

## Validation

On selscan’s example data, with default parameters, `tidygensel` gives
the same values as selscan v3.1.0 (to the 6 digits printed by selscan)
for every statistic, phased and unphased, and scores the same loci,
except the unphased cores where EHH is undefined (below):

| statistic | phased             | unphased           |
|-----------|--------------------|--------------------|
| iHS       | 4782 / 4782 loci   | 2200 / 2200 loci   |
| nSL       | 5374 / 5374 loci   | 2161 / 2161 loci   |
| XP-EHH    | 12737 / 12737 loci | 12831 / 12831 loci |
| XP-nSL    | 12737 / 12737 loci | 12831 / 12831 loci |
| iHH12     | 5392 / 5392 loci   | (not defined)      |

The same holds with `alt = TRUE` (phased and unphased),
`keep_low_freq = TRUE`, gaps longer than `gap_scale` and `max_gap`, and
for XP statistics from VCF input. Earlier versions of selscan (v2.0 to
v3.0.1) differ from v3.1.0 where v3.1.0 changed their rules
(`data-raw/selscan/compare_versions.R` compares them; the differences
are listed in `dev_notes/decisions.md`). Unlike selscan, `tidygensel`
does not score a core where fewer than 2 haplotypes (phased data), or
fewer than 2 individuals homozygous for an allele (unphased data), carry
the derived or the ancestral allele (status `too_few`): EHH, a fraction
of pairs of haplotypes, is undefined for fewer than 2 (selscan sets EHH
to 1 at the core). With the default `maf = 0.05` this only affects
phased data with at most 20 haplotypes, but many unphased cores in small
samples: 3346 unphased iHS cores of the example (25 individuals) are
scored by selscan v3.1.0 but not by `tidygensel`. In addition, a slow
but transparent, independent R implementation of selscan’s rules (in the
tests) agrees with `tidygensel` to 1e-10 over a range of parameters.

## Acknowledgements

The definitions of the statistics, their default parameters, the
normalisation and the window-based outlier analysis follow selscan and
its documentation, in particular the description of selscan 3 by Rahman,
Smith & Szpiech (2026), which also informed the guidance on good
practice in the vignettes. The example data are the example data
distributed with selscan (GPL-3).

## Speed

`tidygensel` was benchmarked against selscan v3.1.0 and against gensel,
a standalone command-line program that computes the same statistics
directly from VCF files
([EvolEcolGroup/gensel](https://github.com/EvolEcolGroup/gensel)).
selscan v3.2.0, released in December 2026, has adopted the PBWT
algorithm of `tidygensel` and gensel (Han & Manica 2026; its default,
`--algorithm pbwt`), so we timed it too, next to selscan v3.1.0. The
data were whole human chromosomes from the 1000 Genomes Project (the
datasets of Rahman, Smith & Szpiech 2025) and simulations, all phased.
Each time is the fastest of the repeated runs on a desktop with an Intel
Core i9-13900, with one thread or with its eight performance cores:
selscan v3.1.0 on 9 and 10 December 2026, `tidygensel` 0.1.4, gensel
0.1.4 and selscan v3.2.0 on 19 December 2026 (`tidygensel` reading the
VCF files with integer locus names, `names_as_int = TRUE`).

**Total times.** These are the times of whole runs, from the VCF file to
the scores. selscan and gensel parse the VCF file on every run;
`tidygensel` imports it into a `gen_tibble` once, with as many threads
as the run, and every analysis of the same data then starts from it (the
run includes starting R and loading the `gen_tibble`).

| statistic | data | threads | selscan v3.1.0 | selscan v3.2.0 | gensel | tidygensel: import (once) + run |
|----|----|---:|---:|---:|---:|---:|
| iHS | human chr19 (6,404 haplotypes, 1.4 M sites) | 1 | 7.2 min | 36 s | 7.5 s | 11 s + 5.0 s |
| iHS | human chr19 | 8 | 1.1 min | 14 s | 1.4 s | 5.5 s + 2.1 s |
| nSL | human chr19 | 8 | 36 s | 13 s | 1.3 s | 5.5 s + 1.9 s |
| iHH12 | human chr19 | 8 | 52 s | 14 s | 1.5 s | 5.5 s + 2.1 s |
| iHS | human chr1 (5,006 haplotypes, 5.8 M sites) | 8 | 2.7 min | 37 s | 3.9 s | 17 s + 5.0 s |
| nSL | human chr1 | 8 | 1.6 min | 34 s | 3.4 s | 17 s + 4.8 s |
| iHH12 | human chr1 | 8 | 2.2 min | 36 s | 3.9 s | 17 s + 5.0 s |
| XP-EHH | human chr1, CEU (198 haplotypes) vs CHB (206), 1.3 M sites | 8 | 29 s | 4.1 s | 1.3 s | 3.0 s + 1.8 s |
| XP-nSL | human chr1, CEU vs CHB | 8 | 16 s | 3.4 s | 1.1 s | 3.0 s + 1.7 s |
| iHS | simulated sweep (20,000 haplotypes, 0.8 M sites) | 8 | 11.1 min | 18 s | 1.3 s | 5.6 s + 1.7 s |
| iHS | simulated, neutral (10,000 haplotypes, 3.9 M sites) | 8 | 14.5 min | 59 s | 5.9 s | 17 s + 5.7 s |
| iHS | simulated (500,000 haplotypes, 54,000 sites) | 8 | 6.7 min | 44 s | 6.4 s | 8.0 s + 7.2 s |

Over the 38 analyses run with eight threads on whole chromosomes and on
samples of at least 100,000 haplotypes (the five statistics, phased and
unphased), a run of `tidygensel` from an existing `gen_tibble` was 8.0
to 380 times as fast as a run of selscan v3.1.0 (median 27), and a run
of gensel 12 to 520 times (median 36). A single analysis with
`tidygensel`, import included, was 2.7 to 91 times as fast (median 6.7).
gensel and `tidygensel` give identical results. With very large samples,
fewer threads can be faster: with 500,000 haplotypes, phased iHS took
`tidygensel` 4.5 s with four threads (5.1 s in gensel).

selscan v3.2.0, with our algorithm, was 2.0 to 38 times as fast as
v3.1.0 over the same 38 analyses (median 4.4), but gensel was still 3.0
to 14 times as fast as selscan v3.2.0 (median 9.6), and a run of
`tidygensel` 2.0 to 14 times (median 7.0).

**Many populations.** Scans of a whole sample usually run population by
population. From the VCF file of human chromosome 19 (all 3,202
individuals), with eight threads:

| workflow | selscan v3.1.0 | selscan v3.2.0 | gensel | tidygensel (import included) |
|----|---:|---:|---:|---:|
| iHS and nSL in each of the 26 populations | 9.2 min | 7.7 min | 6.3 s | 16 s |
| XP-EHH between each pair of the 5 continental groups | 17.4 min | 5.0 min | 23 s | 19 s |

selscan (both versions) needs one VCF file per population (written with
`bcftools +split`) and one run per population or pair and statistic,
each followed by `selscan norm`; `tidygensel` imports the data once and
scans the `gen_tibble` grouped by population. The four programs scored
the same loci.

**Scan times.** The time of the scan alone leaves out reading the input:
selscan’s and gensel’s parsing of the VCF file, and tidygensel’s loading
of the `gen_tibble`.

| statistic | data | threads | selscan v3.1.0 | selscan v3.2.0 | gensel | tidygensel |
|----|----|---:|---:|---:|---:|---:|
| iHS | human chr19 | 1 | 6.8 min | 11 s | 2.9 s | 3.8 s |
| iHS | human chr19 | 8 | 52 s | 1.6 s | 0.4 s | 0.8 s |
| nSL | human chr19 | 8 | 24 s | 1.1 s | 0.3 s | 0.7 s |
| iHH12 | human chr19 | 8 | 39 s | 1.4 s | 0.5 s | 0.9 s |
| iHS | human chr1 | 8 | 2.0 min | 4.2 s | 1.2 s | 2.1 s |
| nSL | human chr1 | 8 | 58 s | 2.8 s | 0.9 s | 1.9 s |
| iHH12 | human chr1 | 8 | 1.5 min | 3.5 s | 1.2 s | 2.2 s |
| XP-EHH | human chr1, CEU vs CHB | 8 | 27 s | 2.3 s | 0.8 s | 0.7 s |
| XP-nSL | human chr1, CEU vs CHB | 8 | 15 s | 2.3 s | 0.7 s | 0.6 s |
| iHS | simulated sweep | 8 | 10.8 min | 1.2 s | 0.2 s | 0.7 s |
| iHS | simulated, neutral | 8 | 13.6 min | 11 s | 2.3 s | 3.4 s |
| iHS | simulated, 500,000 haplotypes | 8 | 6.1 min | 10 s | 4.7 s | 6.1 s |

Over the same 38 analyses, the scan of `tidygensel` was 21 to 970 times
as fast as that of selscan v3.1.0 (median 45), and the scan of gensel 16
to 2,800 times (median 81). The scans of selscan v3.2.0 were 5.4 to 530
times as fast as those of v3.1.0 (median 28), and those of gensel 2.1 to
7.8 times as fast as those of v3.2.0 (median 3.0).

The benchmark scripts are in `paper/benchmark/`, and the full results
are in the [benchmark
article](https://evolecolgroup.github.io/tidygensel/articles/benchmark.html)
on the website.

## Vignettes

- [`vignette("tidygensel")`](https://evolecolgroup.github.io/tidygensel/dev/articles/tidygensel.md):
  getting started.
- [`vignette("good_practice")`](https://evolecolgroup.github.io/tidygensel/dev/articles/good_practice.md):
  good practice for selection scans (choice of statistics, data
  preparation, normalisation, outlier windows, interpretation), based on
  Rahman, Smith & Szpiech (2026).

## References

- Han J-X, Manica A (2026) tidygensel and gensel: exact EHH-based
  selection scans with the positional Burrows-Wheeler transform.
  bioRxiv.
  <https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1>
- Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
  analysis with selscan. Human Population Genetics and Genomics
  6(2): 0005. <https://doi.org/10.47248/hpgg2606020005>
- Rahman A, Smith TQ, Szpiech ZA (2025) Fast and memory-efficient
  dynamic programming approach for large-scale EHH-based selection
  scans. Molecular Biology and Evolution 42(11): msaf275.
- Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
  program to perform EHH-based scans for positive selection. Molecular
  Biology and Evolution 31: 2824-2827.
- Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
  Bioinformatics 40: btae006.
- Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history
  has amplified the effects of background selection across the genome.
  PLoS Genetics 14: e1007387.
- Durbin R (2014) Efficient haplotype matching and storage using the
  positional Burrows-Wheeler transform (PBWT). Bioinformatics 30:
  1266-1272.
