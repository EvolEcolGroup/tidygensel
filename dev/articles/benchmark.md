# Benchmark: tidygensel, gensel and selscan

This article compares the speed, memory and results of `tidygensel`
0.1.4 with those of:

- [selscan](https://github.com/szpiech/selscan) v3.1.0, the reference
  implementation of these statistics, and selscan v3.2.0, which has
  adopted the PBWT algorithm of `tidygensel` and `gensel` (see [What
  does selscan 3.2 change?](#selscan-32));
- [gensel](https://github.com/EvolEcolGroup/gensel) 0.1.4, the command
  line program built on the same C++ code as `tidygensel`;
- [rehh](https://cran.r-project.org/package=rehh) 3.2.3 and
  [hapbin](https://github.com/evotools/hapbin) v1.3.0, on small datasets
  only.

The datasets are whole human chromosomes and simulations of up to half a
million haplotypes, and follow, with the command lines, the benchmark of
selscan 2.1 (Rahman, Smith & Szpiech 2025). All the programs ran on the
same desktop, on its eight performance cores unless stated otherwise.
The actual times depend on the machine and the data, so they only give a
general idea of the relative speeds. Unless stated otherwise, selscan
means selscan v3.1.0, against which all the speed-ups are given.

We compare the total times of whole runs, from starting the program to
the scores. selscan and `gensel` read the VCF file at every run.
`tidygensel` imports it once into a `gen_tibble`, from which every
analysis of the same data then starts, so we give the time of the import
separately.

The [results](#results) come first, as figures. The tables with all the
numbers are in the [detailed results](#detailed-results), and the last
section describes [how the benchmark was
run](#how-the-benchmark-was-run).

## Results

### Summary

- **Same results.** `tidygensel` and `gensel` reproduce the scores of
  selscan wherever EHH is defined (see [Do the programs give the same
  results?](#same-results)).
- **Much faster.** With eight threads, `tidygensel` was 8.0 to 380 times
  as fast as selscan (median 27), and `gensel` 12 to 520 times (median
  36). Even a single analysis with `tidygensel`, with the import, was
  2.7 to 91 times as fast (median 6.7; see [How long does an analysis
  take?](#whole-runs)).
- **Many populations in seconds.** iHS and nSL in each of 26
  populations, for chromosome 19, took 15.5 s with `tidygensel`, with
  the import, and 9.2 min with selscan (see [How long do many
  populations take?](#many-populations)).
- **Large samples are practical.** With 500,000 haplotypes, phased iHS
  took 7.2 s with `tidygensel` and 6.7 min with selscan (see [How do the
  programs scale with sample size?](#sample-size)).
- **selscan 3.2 adopts our algorithm.** selscan v3.2.0 computes these
  statistics with the positional Burrows-Wheeler transform of
  `tidygensel` and `gensel` (Han & Manica 2026), with the same scores as
  selscan v3.1.0. Its runs were 2.0 to 38 times as fast as those of
  selscan v3.1.0 (median 4.4), but `gensel` was still 3.0 to 14 times as
  fast as selscan 3.2 (median 9.6; see [What does selscan 3.2
  change?](#selscan-32)).
- **Memory is modest.** On whole chromosomes and genomes, `tidygensel`
  used at most 1.0 GB, selscan 1.9 GB and `gensel`, which holds the
  genotypes in memory, 1.9 GB (see [How much memory do they
  use?](#memory)).

### How long does an analysis take?

The total time of one statistic for each dataset (phased iHS, or XP-EHH
for CEU vs CHB), with eight threads. The open circles add the import to
the time of `tidygensel`, as for the first analysis of a dataset. The
scale is logarithmic, so each vertical line is a ten-fold difference:

![](benchmark_files/figure-html/whole-figure-1.png)

`tidygensel` and `gensel` took seconds, where selscan took from half a
minute to almost a quarter of an hour, and selscan 3.2 from a few
seconds to a minute. The other statistics, phased and unphased, give the
same picture ([all the times](#table-whole)). The gain is largest for
iHS and iHH12 on the simulated sweep, where haplotypes stay identical
over long distances, and smallest for nSL and the comparisons of two
populations, which look at shorter stretches around each locus (see [Why
are they fast?](#why-fast)).

For a single analysis of a VCF file, `gensel` is the quickest. The
import of `tidygensel` soon pays off when the same data are analysed
more than once.

### How long do many populations take?

Selection scans are usually run population by population. We timed two
such analyses of chromosome 19 (3,202 individuals), from the VCF file to
standardised scores: iHS and nSL in each of the 26 populations of the
1000 Genomes Project, and XP-EHH between each pair of its five
continental groups.

![](benchmark_files/figure-html/workflow-figure-1.png)

selscan needs a VCF file for each population, and writing these files
takes much of its time. `gensel` and `tidygensel` take all the
populations from one file, and finish in 6.3 s and 15.5 s for the 26
populations, and 23.1 s and 18.8 s for the pairs of groups
([details](#table-workflows)). selscan 3.2 scans faster than selscan
3.1, but it needs the same files, and took 7.7 min and 5.0 min.

### How do the programs scale with sample size?

We simulated samples of 10,000 to 500,000 haplotypes, with about 12,000
sites to score, and ran phased iHS with eight threads:

![](benchmark_files/figure-html/scaling-1.png)

`tidygensel` took about a second for up to 100,000 haplotypes, most of
it spent starting R and loading the data, and stayed more than ten times
as fast as selscan 3.1 for every sample size. For the largest samples,
fewer threads can be faster: with 500,000 haplotypes, `tidygensel` took
4.5 s with four threads ([details](#table-scaling)).

### How much memory do they use?

The peak memory allocated by each program, with eight threads; each
point is a statistic:

![](benchmark_files/figure-html/memory-figure-1.png)

On most of the real chromosomes, `tidygensel` used somewhat more memory
than selscan, and on the simulated genome and the comparison of two
populations, less. It reads the genotypes from the file of the
`gen_tibble`, which the system keeps in memory only as far as there is
room, and which is not counted here. `gensel` holds all the genotypes in
memory, so it used the most on the large datasets ([memory of each run,
and of the import](#table-memory)).

### How do rehh and hapbin compare?

rehh and hapbin would take too long, or too much memory, on whole
chromosomes, so all five programs were compared on two small datasets: 5
Mb of chromosome 19 (phased iHS, 3,202 individuals) and 50 Mb of
chromosome 1 (phased XP-EHH, CEU vs CHB). As above, the total time of
`tidygensel` leaves out the import:

![](benchmark_files/figure-html/alltools-figure-1.png)

`gensel` and `tidygensel` took less than two seconds, even with one
thread, and selscan 3.2 one to three seconds; the other programs took
from a few seconds to several minutes ([table](#table-all-tools)).

### Do the programs give the same results?

Yes. Over 73 comparisons with selscan, covering every dataset and
statistic, at least 99.99% of the scores of each run were identical to
the precision that selscan prints. The few others differ in the last
printed digit, where the score is the logarithm of a ratio close to one
(for example, 96 of the 1.3 million unphased XP-EHH scores on chromosome
1). `gensel` and `tidygensel` gave identical results in 102 of 102
comparisons, and the outputs of selscan v3.2.0 were identical to those
of selscan v3.1.0 in 46 of 69 analyses, and differed in the last printed
digit in the others.

The one difference is by design. With unphased data, selscan also scores
cores with fewer than two individuals homozygous for one of the alleles,
where EHH is undefined; `tidygensel` does not score them ([all the
comparisons](#table-agreement)).

### Why are they fast?

selscan extends each core separately, so its cost grows with how far the
haplotypes around the core stay identical. `tidygensel` and `gensel`
sweep each chromosome once in each direction, and share that work
between all the cores. Their time therefore grows far more slowly than
that of selscan when the haplotypes are long, as an
[experiment](#table-extension) confirms.

### What does selscan 3.2 change?

selscan v3.2.0, released in December 2026, has adopted the algorithm of
`tidygensel` and `gensel`: by default (`--algorithm pbwt`), it computes
iHS, nSL, XP-EHH, XP-nSL and iHH12 with the positional Burrows-Wheeler
transform of Han & Manica (2026). Its scores are those of selscan
v3.1.0. We timed it on the same analyses as selscan v3.1.0.

Its scans, with eight threads, were 5.4 to 530 times as fast as those of
selscan v3.1.0 (median 28), and their time hardly grows with the length
of the haplotypes, as for `tidygensel` and `gensel`
([experiment](#table-extension)). Its whole runs gained less, 2.0 to 38
times (median 4.4). The gain is largest where the haplotypes are long:
11.1 min with selscan v3.1.0 and 17.6 s with selscan 3.2 for phased iHS
on the simulated sweep.

`gensel` remained 3.0 to 14 times as fast as selscan 3.2 in whole runs
(median 9.6), and 2.1 to 7.8 times in the scans alone (median 3.0);
`tidygensel`, from an existing `gen_tibble`, was 2.0 to 14 times as fast
as selscan 3.2 (median 7.0).

## Detailed results

The datasets are named as in the table of [the data](#the-data).

### Total times

The total times of gensel and tidygensel include the standardisation of
the scores, which selscan does in a separate run (`selscan norm`) that
is not counted here. The run of tidygensel includes starting R and
loading the `gen_tibble`.

| dataset | statistic | phasing | selscan 3.1 | selscan 3.2 | gensel | tidygensel: import (once) + run |
|:---|:---|:---|:---|:---|:---|:---|
| chr1 | iHH12 | phased | 2.2 min | 36.4 s | 3.9 s | 17.1 s + 5.0 s |
| chr1 | iHS | phased | 2.7 min | 37.1 s | 3.9 s | 17.1 s + 5.0 s |
| chr1 | iHS | unphased | 2.2 min | 36.5 s | 4.2 s | 17.1 s + 5.4 s |
| chr1 | nSL | phased | 1.6 min | 34.4 s | 3.4 s | 17.1 s + 4.8 s |
| chr1 | nSL | unphased | 1.9 min | 34.5 s | 3.9 s | 17.1 s + 5.3 s |
| chr10 | iHH12 | phased | 1.5 min | 23.1 s | 2.5 s | 11.1 s + 3.6 s |
| chr10 | iHS | phased | 1.8 min | 23.6 s | 2.5 s | 11.1 s + 3.6 s |
| chr10 | iHS | unphased | 1.5 min | 23.2 s | 2.8 s | 11.1 s + 3.9 s |
| chr10 | nSL | phased | 1.1 min | 21.7 s | 2.1 s | 11.1 s + 3.4 s |
| chr10 | nSL | unphased | 1.3 min | 21.8 s | 2.5 s | 11.1 s + 3.7 s |
| chr19 | iHH12 | phased | 51.7 s | 14.0 s | 1.5 s | 5.5 s + 2.1 s |
| chr19 | iHS | phased | 1.1 min | 14.1 s | 1.4 s | 5.5 s + 2.1 s |
| chr19 | iHS | unphased | 50.9 s | 13.9 s | 1.6 s | 5.5 s + 2.2 s |
| chr19 | nSL | phased | 35.9 s | 13.2 s | 1.3 s | 5.5 s + 1.9 s |
| chr19 | nSL | unphased | 43.8 s | 13.3 s | 1.5 s | 5.5 s + 2.1 s |
| chr6 | iHH12 | phased | 3.5 min | 37.2 s | 3.8 s | 13.1 s + 4.2 s |
| chr6 | iHS | phased | 4.8 min | 38.3 s | 3.8 s | 13.1 s + 4.2 s |
| chr6 | iHS | unphased | 4.0 min | 37.5 s | 4.1 s | 13.1 s + 4.6 s |
| chr6 | nSL | phased | 1.6 min | 35.3 s | 3.2 s | 13.1 s + 3.8 s |
| chr6 | nSL | unphased | 1.9 min | 35.4 s | 3.7 s | 13.1 s + 4.1 s |
| scale_100k | iHS | phased | 1.4 min | 7.5 s | 0.5 s | 2.1 s + 1.1 s |
| scale_100k | iHS | unphased | 43.2 s | 7.5 s | 0.7 s | 2.1 s + 1.1 s |
| scale_500k | iHS | phased | 6.7 min | 43.5 s | 6.4 s | 8.0 s + 7.2 s |
| scale_500k | iHS | unphased | 2.9 min | 39.9 s | 3.1 s | 8.0 s + 2.9 s |
| sim_neutral | iHH12 | phased | 4.2 min | 57.5 s | 5.7 s | 16.8 s + 5.6 s |
| sim_neutral | iHS | phased | 14.5 min | 59.1 s | 5.9 s | 16.8 s + 5.7 s |
| sim_neutral | iHS | unphased | 8.6 min | 1.0 min | 8.2 s | 16.8 s + 7.5 s |
| sim_neutral | nSL | phased | 4.6 min | 55.9 s | 5.6 s | 16.8 s + 5.5 s |
| sim_neutral | nSL | unphased | 6.5 min | 56.6 s | 7.6 s | 16.8 s + 7.0 s |
| sim_sweep | iHH12 | phased | 5.9 min | 17.6 s | 1.3 s | 5.6 s + 1.7 s |
| sim_sweep | iHS | phased | 11.1 min | 17.6 s | 1.3 s | 5.6 s + 1.7 s |
| sim_sweep | iHS | unphased | 10.3 min | 17.5 s | 1.4 s | 5.6 s + 1.8 s |
| sim_sweep | nSL | phased | 33.6 s | 16.9 s | 1.2 s | 5.6 s + 1.6 s |
| sim_sweep | nSL | unphased | 36.1 s | 16.8 s | 1.2 s | 5.6 s + 1.6 s |
| xp_chr1 | XP-EHH | phased | 28.5 s | 4.1 s | 1.3 s | 3.0 s + 1.8 s |
| xp_chr1 | XP-EHH | unphased | 13.9 s | 3.8 s | 1.2 s | 3.0 s + 1.6 s |
| xp_chr1 | XP-nSL | phased | 16.2 s | 3.4 s | 1.1 s | 3.0 s + 1.7 s |
| xp_chr1 | XP-nSL | unphased | 12.7 s | 3.3 s | 1.1 s | 3.0 s + 1.6 s |

Total time of each analysis, with eight threads. {.table}

| comparison | analyses | median speed-up over selscan 3.1 | range |
|:---|---:|:---|:---|
| gensel | 38 | 36 x | 12-520 x |
| tidygensel, with the import | 38 | 6.7 x | 2.7-91 x |
| tidygensel, from an existing gen_tibble | 38 | 27 x | 8.0-380 x |
| selscan 3.2 | 38 | 4.4 x | 2.0-38 x |

Total time of selscan 3.1 divided by that of gensel, tidygensel or
selscan 3.2, with eight threads, over the analyses above. {.table}

### Many populations

selscan reads one population per VCF file, so its workflow first writes
one file per population or group (`bcftools +split`, one thread), then
runs selscan for each population or pair and statistic, and
`selscan norm` on each output. gensel scans all the populations of a
sample file in one run per statistic, and each pair in one run; it
standardises the scores itself. tidygensel imports the data once, with
the population and group of each individual, and scans the grouped
`gen_tibble` (one R process per statistic, and one for all the pairs).

| workflow | tool | runs | preparation | analyses | total | speed-up | scored loci | peak memory |
|:---|:---|---:|:---|:---|:---|:---|---:|:---|
| iHS and nSL, each of 26 populations | selscan v3.1.0 | 52 | 5.6 min | 3.5 min | 9.2 min | 1.0 x | 8,127,036 | 0.10 GB |
| iHS and nSL, each of 26 populations | selscan v3.2.0 | 52 | 5.6 min | 2.0 min | 7.7 min | 1.2 x | 8,127,036 | 0.11 GB |
| iHS and nSL, each of 26 populations | gensel | 2 | none | 6.3 s | 6.3 s | 88 x | 8,127,036 | 1.54 GB |
| iHS and nSL, each of 26 populations | tidygensel | 2 | 5.5 s | 10.1 s | 15.5 s | 35 x | 8,127,036 | 7.90 GB |
| XP-EHH, each pair of 5 groups | selscan v3.1.0 | 10 | 2.9 min | 14.5 min | 17.4 min | 1.0 x | 8,453,535 | 0.93 GB |
| XP-EHH, each pair of 5 groups | selscan v3.2.0 | 10 | 2.9 min | 2.1 min | 5.0 min | 3.5 x | 8,453,535 | 1.04 GB |
| XP-EHH, each pair of 5 groups | gensel | 10 | none | 23.1 s | 23.1 s | 45 x | 8,453,535 | 0.68 GB |
| XP-EHH, each pair of 5 groups | tidygensel | 1 | 5.4 s | 13.4 s | 18.8 s | 55 x | 8,453,535 | 4.65 GB |

Workflows from the VCF file of chromosome 19, at eight threads (fastest
of two repeats; peak resident memory of the largest step). {.table
style="width:100%;"}

### Sample size

| haplotypes | phasing  | tool           | threads | scan    | total   | memory  |
|-----------:|:---------|:---------------|--------:|:--------|:--------|:--------|
|      1e+04 | phased   | selscan v3.1.0 |       8 | 8.0 s   | 8.5 s   | 0.02 GB |
|      1e+04 | phased   | selscan v3.2.0 |       8 | 0.2 s   | 0.7 s   | 0.02 GB |
|      1e+04 | phased   | gensel         |       1 | 0.2 s   | 0.3 s   | 0.05 GB |
|      1e+04 | phased   | gensel         |       8 | 0.0 s   | 0.1 s   | 0.06 GB |
|      1e+04 | phased   | tidygensel     |       1 | 0.2 s   | 0.9 s   | 0.12 GB |
|      1e+04 | phased   | tidygensel     |       8 | 0.0 s   | 0.7 s   | 0.11 GB |
|      1e+04 | unphased | selscan v3.1.0 |       8 | 4.4 s   | 5.0 s   | 0.02 GB |
|      1e+04 | unphased | selscan v3.2.0 |       8 | 0.2 s   | 0.7 s   | 0.02 GB |
|      1e+04 | unphased | gensel         |       1 | 0.3 s   | 0.5 s   | 0.05 GB |
|      1e+04 | unphased | gensel         |       8 | 0.1 s   | 0.1 s   | 0.05 GB |
|      1e+04 | unphased | tidygensel     |       1 | 0.3 s   | 1.0 s   | 0.12 GB |
|      1e+04 | unphased | tidygensel     |       8 | 0.1 s   | 0.7 s   | 0.11 GB |
|      5e+04 | phased   | selscan v3.1.0 |       8 | 35.6 s  | 38.7 s  | 0.08 GB |
|      5e+04 | phased   | selscan v3.2.0 |       8 | 0.8 s   | 3.5 s   | 0.10 GB |
|      5e+04 | phased   | gensel         |       1 | 0.6 s   | 1.5 s   | 0.12 GB |
|      5e+04 | phased   | gensel         |       8 | 0.1 s   | 0.3 s   | 0.14 GB |
|      5e+04 | phased   | tidygensel     |       1 | 0.9 s   | 1.6 s   | 0.12 GB |
|      5e+04 | phased   | tidygensel     |       8 | 0.2 s   | 0.9 s   | 0.14 GB |
|      5e+04 | unphased | selscan v3.1.0 |       8 | 18.1 s  | 21.6 s  | 0.09 GB |
|      5e+04 | unphased | selscan v3.2.0 |       8 | 0.9 s   | 3.6 s   | 0.09 GB |
|      5e+04 | unphased | gensel         |       1 | 1.2 s   | 2.1 s   | 0.12 GB |
|      5e+04 | unphased | gensel         |       8 | 0.2 s   | 0.4 s   | 0.13 GB |
|      5e+04 | unphased | tidygensel     |       1 | 1.2 s   | 1.9 s   | 0.12 GB |
|      5e+04 | unphased | tidygensel     |       8 | 0.2 s   | 0.9 s   | 0.13 GB |
|      1e+05 | phased   | selscan v3.1.0 |       8 | 1.3 min | 1.4 min | 0.16 GB |
|      1e+05 | phased   | selscan v3.2.0 |       8 | 1.6 s   | 7.5 s   | 0.19 GB |
|      1e+05 | phased   | gensel         |       1 | 1.1 s   | 3.0 s   | 0.19 GB |
|      1e+05 | phased   | gensel         |       8 | 0.2 s   | 0.5 s   | 0.24 GB |
|      1e+05 | phased   | tidygensel     |       1 | 1.7 s   | 2.5 s   | 0.13 GB |
|      1e+05 | phased   | tidygensel     |       8 | 0.3 s   | 1.1 s   | 0.15 GB |
|      1e+05 | unphased | selscan v3.1.0 |       8 | 35.8 s  | 43.2 s  | 0.17 GB |
|      1e+05 | unphased | selscan v3.2.0 |       8 | 1.6 s   | 7.5 s   | 0.17 GB |
|      1e+05 | unphased | gensel         |       1 | 2.2 s   | 4.0 s   | 0.19 GB |
|      1e+05 | unphased | gensel         |       8 | 0.3 s   | 0.7 s   | 0.22 GB |
|      1e+05 | unphased | tidygensel     |       1 | 2.2 s   | 3.0 s   | 0.13 GB |
|      1e+05 | unphased | tidygensel     |       8 | 0.4 s   | 1.1 s   | 0.14 GB |
|      5e+05 | phased   | selscan v3.1.0 |       8 | 6.1 min | 6.7 min | 0.72 GB |
|      5e+05 | phased   | selscan v3.2.0 |       8 | 10.1 s  | 43.5 s  | 0.86 GB |
|      5e+05 | phased   | gensel         |       1 | 6.3 s   | 16.0 s  | 0.74 GB |
|      5e+05 | phased   | gensel         |       4 | 2.3 s   | 5.1 s   | 0.81 GB |
|      5e+05 | phased   | gensel         |       8 | 4.7 s   | 6.4 s   | 0.90 GB |
|      5e+05 | phased   | tidygensel     |       1 | 9.1 s   | 10.1 s  | 0.17 GB |
|      5e+05 | phased   | tidygensel     |       4 | 3.5 s   | 4.5 s   | 0.24 GB |
|      5e+05 | phased   | tidygensel     |       8 | 6.1 s   | 7.2 s   | 0.34 GB |
|      5e+05 | unphased | selscan v3.1.0 |       8 | 2.3 min | 2.9 min | 0.74 GB |
|      5e+05 | unphased | selscan v3.2.0 |       8 | 6.5 s   | 39.9 s  | 0.76 GB |
|      5e+05 | unphased | gensel         |       1 | 8.9 s   | 18.5 s  | 0.72 GB |
|      5e+05 | unphased | gensel         |       4 | 2.8 s   | 5.6 s   | 0.76 GB |
|      5e+05 | unphased | gensel         |       8 | 1.5 s   | 3.1 s   | 0.81 GB |
|      5e+05 | unphased | tidygensel     |       1 | 9.3 s   | 10.4 s  | 0.15 GB |
|      5e+05 | unphased | tidygensel     |       4 | 3.1 s   | 4.1 s   | 0.19 GB |
|      5e+05 | unphased | tidygensel     |       8 | 1.8 s   | 2.9 s   | 0.24 GB |

iHS on the simulated samples of increasing size. {.table}

Each chunk of a sweep has its own positional Burrows-Wheeler transform,
of 16 bytes per haplotype: with 500,000 haplotypes, those of eight
chunks running at once no longer fit in the 36 MB cache of the
processor, whereas those of four do.

### Memory

Memory is the peak memory allocated by each process (anonymous resident
memory, RssAnon, sampled every 0.2 s; for gensel’s runs shorter than
that, its peak resident memory). tidygensel reads the genotypes through
a memory map of the backing file of the `gen_tibble`, whose pages are
counted separately by the operating system and can be released under
memory pressure.

| dataset | statistic | phasing | gensel | selscan v3.1.0 | selscan v3.2.0 | tidygensel |
|:---|:---|:---|:---|:---|:---|:---|
| chr1 | iHH12 | phased | 0.78 GB | 0.53 GB | 0.55 GB | 0.68 GB |
| chr1 | iHS | phased | 0.78 GB | 0.53 GB | 0.57 GB | 0.77 GB |
| chr1 | iHS | unphased | 0.80 GB | 0.56 GB | 0.60 GB | 0.96 GB |
| chr1 | nSL | phased | 0.70 GB | 0.57 GB | 0.57 GB | 0.79 GB |
| chr1 | nSL | unphased | 0.71 GB | 0.60 GB | 0.60 GB | 0.96 GB |
| chr10 | iHH12 | phased | 0.53 GB | 0.35 GB | 0.37 GB | 0.48 GB |
| chr10 | iHS | phased | 0.53 GB | 0.35 GB | 0.38 GB | 0.53 GB |
| chr10 | iHS | unphased | 0.54 GB | 0.37 GB | 0.40 GB | 0.65 GB |
| chr10 | nSL | phased | 0.46 GB | 0.38 GB | 0.38 GB | 0.53 GB |
| chr10 | nSL | unphased | 0.48 GB | 0.40 GB | 0.40 GB | 0.65 GB |
| chr19 | iHH12 | phased | 0.27 GB | 0.19 GB | 0.20 GB | 0.26 GB |
| chr19 | iHS | phased | 0.28 GB | 0.19 GB | 0.20 GB | 0.28 GB |
| chr19 | iHS | unphased | 0.28 GB | 0.20 GB | 0.21 GB | 0.33 GB |
| chr19 | nSL | phased | 0.25 GB | 0.20 GB | 0.20 GB | 0.26 GB |
| chr19 | nSL | unphased | 0.25 GB | 0.21 GB | 0.21 GB | 0.33 GB |
| chr6 | iHH12 | phased | 0.67 GB | 0.54 GB | 0.55 GB | 0.49 GB |
| chr6 | iHS | phased | 0.68 GB | 0.54 GB | 0.57 GB | 0.56 GB |
| chr6 | iHS | unphased | 0.69 GB | 0.56 GB | 0.58 GB | 0.67 GB |
| chr6 | nSL | phased | 0.62 GB | 0.56 GB | 0.56 GB | 0.55 GB |
| chr6 | nSL | unphased | 0.63 GB | 0.58 GB | 0.58 GB | 0.68 GB |
| sim_neutral | iHH12 | phased | 1.82 GB | 1.85 GB | 1.84 GB | 0.54 GB |
| sim_neutral | iHS | phased | 1.83 GB | 1.85 GB | 1.88 GB | 0.62 GB |
| sim_neutral | iHS | unphased | 1.86 GB | 1.90 GB | 1.93 GB | 0.77 GB |
| sim_neutral | nSL | phased | 1.76 GB | 1.87 GB | 1.87 GB | 0.62 GB |
| sim_neutral | nSL | unphased | 1.80 GB | 1.92 GB | 1.92 GB | 0.78 GB |
| sim_sweep | iHH12 | phased | 0.24 GB | 0.15 GB | 0.16 GB | 0.20 GB |
| sim_sweep | iHS | phased | 0.24 GB | 0.15 GB | 0.17 GB | 0.21 GB |
| sim_sweep | iHS | unphased | 0.24 GB | 0.16 GB | 0.16 GB | 0.23 GB |
| sim_sweep | nSL | phased | 0.23 GB | 0.16 GB | 0.17 GB | 0.21 GB |
| sim_sweep | nSL | unphased | 0.23 GB | 0.16 GB | 0.16 GB | 0.23 GB |
| xp_chr1 | XP-EHH | phased | 0.41 GB | 0.72 GB | 0.70 GB | 0.34 GB |
| xp_chr1 | XP-EHH | unphased | 0.42 GB | 0.84 GB | 0.81 GB | 0.34 GB |
| xp_chr1 | XP-nSL | phased | 0.38 GB | 0.72 GB | 0.70 GB | 0.33 GB |
| xp_chr1 | XP-nSL | unphased | 0.38 GB | 0.84 GB | 0.81 GB | 0.33 GB |

Peak allocated memory with eight threads. {.table}

| dataset | time, 1 thread(s) | time, 8 thread(s) | memory, 1 thread(s) | memory, 8 thread(s) |
|:---|:---|:---|:---|:---|
| chr1 | 34.0 s | 17.1 s | 1.70 GB | 1.70 GB |
| chr10 | 21.7 s | 11.1 s | 0.99 GB | 0.99 GB |
| chr19 | 11.4 s | 5.5 s | 0.49 GB | 0.51 GB |
| chr19_small | 1.7 s | 1.2 s | 0.19 GB | 0.19 GB |
| chr6 | 28.9 s | 13.1 s | 1.07 GB | 1.07 GB |
| scale_100k | 4.6 s | 2.1 s | 0.18 GB | 0.18 GB |
| scale_10k | 1.1 s | 0.9 s | 0.17 GB | 0.13 GB |
| scale_500k | 21.6 s | 8.0 s | 0.19 GB | 0.25 GB |
| scale_50k | 2.6 s | 1.4 s | 0.17 GB | 0.17 GB |
| sim_neutral | 36.1 s | 16.8 s | 1.17 GB | 1.19 GB |
| sim_sweep | 15.0 s | 5.6 s | 0.32 GB | 0.32 GB |
| xp_chr1 | 3.4 s | 3.0 s | 0.47 GB | 0.47 GB |
| xp_chr1_small | 1.3 s | 1.2 s | 0.21 GB | 0.19 GB |

Import of the VCF file into a `gen_tibble` (once per dataset). {.table}

### All the programs on small datasets

| dataset       | statistic | tool           | 1 thread(s) | 8 thread(s) |
|:--------------|:----------|:---------------|:------------|:------------|
| chr19_small   | iHS       | gensel         | 0.6 s       | 0.1 s       |
| chr19_small   | iHS       | hapbin 1.3.0   | 1.6 min     | 12.5 s      |
| chr19_small   | iHS       | rehh 3.2.3     | 9.0 min     | 5.3 min     |
| chr19_small   | iHS       | selscan v3.1.0 | 28.7 s      | 4.5 s       |
| chr19_small   | iHS       | selscan v3.2.0 | 2.9 s       | 1.2 s       |
| chr19_small   | iHS       | tidygensel     | 1.0 s       | 0.8 s       |
| xp_chr1_small | XP-EHH    | gensel         | 1.0 s       | 0.3 s       |
| xp_chr1_small | XP-EHH    | hapbin 1.3.0   | 32.5 s      | 4.8 s       |
| xp_chr1_small | XP-EHH    | rehh 3.2.3     | 6.9 min     | 3.9 min     |
| xp_chr1_small | XP-EHH    | selscan v3.1.0 | 38.7 s      | 5.6 s       |
| xp_chr1_small | XP-EHH    | selscan v3.2.0 | 2.4 s       | 0.9 s       |
| xp_chr1_small | XP-EHH    | tidygensel     | 1.6 s       | 0.9 s       |

Total time. {.table}

### Agreement with selscan

The comparisons of this section were made on 8 December 2026, on the
outputs of a first run of this benchmark; the outputs of the versions
timed here were identical to them in 155 of the 155 outputs compared
(every analysis timed: gensel with 1, 4 and 8 threads, tidygensel with
one thread, leaving out the names of the loci, stored here as integers).

The first table gives the number of loci each program scored, and the
percentage of the common loci at which the two integrals and the score
agree to the precision selscan prints, with and without `--trunc-ok`
(cores whose extension reaches the end of the chromosome kept or
dropped). The largest relative difference among the unphased XP-EHH
scores on chromosome 1 was $`6 \times 10^{-5}`$, on a score of
$`-5 \times 10^{-7}`$. The second table gives the correlations between
the unstandardised scores of each pair of programs. gensel and
tidygensel were compared for every dataset, statistic and phasing, with
1 and 16 threads: they scored the same loci, and every value was equal
to the 10 significant digits gensel writes.

| dataset | statistic | phasing | truncated cores | selscan loci | tidygensel loci | identical (%) | verdict |
|:---|:---|:---|:---|---:|---:|:---|:---|
| chr1 | iHH12 | phased | kept | 524,222 | 524,222 | 100.000 | OK (identical) |
| chr1 | iHS | phased | kept | 523,524 | 523,524 | 100.000 | OK (identical) |
| chr1 | iHS | unphased | kept | 523,687 | 520,379 | 100.000 | OK (identical; 3308 cores only in selscan, EHH undefined) |
| chr1 | nSL | phased | kept | 523,968 | 523,968 | 99.999 | OK (identical) |
| chr1 | nSL | unphased | kept | 523,924 | 520,639 | 100.000 | OK (identical; 3285 cores only in selscan, EHH undefined) |
| chr10 | iHH12 | phased | kept | 350,496 | 350,496 | 100.000 | OK (identical) |
| chr10 | iHS | phased | kept | 349,237 | 349,237 | 100.000 | OK (identical) |
| chr10 | iHS | unphased | kept | 349,144 | 346,890 | 99.999 | OK (identical; 2254 cores only in selscan, EHH undefined) |
| chr10 | nSL | phased | kept | 350,510 | 350,510 | 100.000 | OK (identical) |
| chr10 | nSL | unphased | kept | 350,422 | 348,145 | 100.000 | OK (identical; 2277 cores only in selscan, EHH undefined) |
| chr19_small | iHH12 | phased | dropped | 12,012 | 12,012 | 100.000 | OK (identical) |
| chr19_small | iHH12 | phased | kept | 12,123 | 12,123 | 100.000 | OK (identical) |
| chr19_small | iHS | phased | dropped | 11,749 | 11,749 | 100.000 | OK (identical) |
| chr19_small | iHS | phased | kept | 12,123 | 12,123 | 100.000 | OK (identical) |
| chr19_small | iHS | unphased | dropped | 11,977 | 11,965 | 100.000 | OK (identical; 12 cores only in selscan, EHH undefined) |
| chr19_small | iHS | unphased | kept | 12,123 | 12,111 | 100.000 | OK (identical; 12 cores only in selscan, EHH undefined) |
| chr19_small | nSL | phased | dropped | 11,923 | 11,923 | 100.000 | OK (identical) |
| chr19_small | nSL | phased | kept | 12,123 | 12,123 | 100.000 | OK (identical) |
| chr19_small | nSL | unphased | dropped | 11,923 | 11,911 | 100.000 | OK (identical; 12 cores only in selscan, EHH undefined) |
| chr19_small | nSL | unphased | kept | 12,123 | 12,111 | 100.000 | OK (identical; 12 cores only in selscan, EHH undefined) |
| chr19 | iHH12 | phased | dropped | 161,926 | 161,926 | 100.000 | OK (identical) |
| chr19 | iHH12 | phased | kept | 161,992 | 161,992 | 100.000 | OK (identical) |
| chr19 | iHS | phased | dropped | 161,747 | 161,747 | 100.000 | OK (identical) |
| chr19 | iHS | phased | kept | 161,871 | 161,871 | 100.000 | OK (identical) |
| chr19 | iHS | unphased | dropped | 162,117 | 161,064 | 100.000 | OK (identical; 1053 cores only in selscan, EHH undefined) |
| chr19 | iHS | unphased | kept | 162,166 | 161,106 | 100.000 | OK (identical; 1060 cores only in selscan, EHH undefined) |
| chr19 | nSL | phased | dropped | 162,083 | 162,083 | 99.999 | OK (identical) |
| chr19 | nSL | phased | kept | 162,283 | 162,283 | 99.999 | OK (identical) |
| chr19 | nSL | unphased | dropped | 162,083 | 161,121 | 100.000 | OK (identical; 962 cores only in selscan, EHH undefined) |
| chr19 | nSL | unphased | kept | 162,283 | 161,296 | 100.000 | OK (identical; 987 cores only in selscan, EHH undefined) |
| chr6 | iHH12 | phased | kept | 461,333 | 461,333 | 100.000 | OK (identical) |
| chr6 | iHS | phased | kept | 461,292 | 461,292 | 99.999 | OK (identical) |
| chr6 | iHS | unphased | kept | 461,358 | 458,362 | 100.000 | OK (identical; 2996 cores only in selscan, EHH undefined) |
| chr6 | nSL | phased | kept | 461,237 | 461,237 | 100.000 | OK (identical) |
| chr6 | nSL | unphased | kept | 461,237 | 458,249 | 100.000 | OK (identical; 2988 cores only in selscan, EHH undefined) |
| scale_100k | iHS | phased | kept | 11,832 | 11,832 | 100.000 | OK (identical) |
| scale_100k | iHS | unphased | kept | 11,832 | 11,832 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| scale_10k | iHS | phased | dropped | 11,142 | 11,142 | 100.000 | OK (identical) |
| scale_10k | iHS | phased | kept | 11,986 | 11,986 | 100.000 | OK (identical) |
| scale_10k | iHS | unphased | dropped | 11,729 | 11,729 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| scale_10k | iHS | unphased | kept | 11,986 | 11,986 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| scale_500k | iHS | phased | kept | 11,136 | 11,136 | 100.000 | OK (identical) |
| scale_500k | iHS | unphased | kept | 11,136 | 11,136 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| scale_50k | iHS | phased | dropped | 11,068 | 11,068 | 100.000 | OK (identical) |
| scale_50k | iHS | phased | kept | 11,963 | 11,963 | 100.000 | OK (identical) |
| scale_50k | iHS | unphased | dropped | 11,730 | 11,730 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| scale_50k | iHS | unphased | kept | 11,963 | 11,963 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| sim_neutral | iHH12 | phased | kept | 1,171,923 | 1,171,923 | 100.000 | OK (identical) |
| sim_neutral | iHS | phased | kept | 1,171,923 | 1,171,923 | 99.999 | OK (identical) |
| sim_neutral | iHS | unphased | kept | 1,171,923 | 1,171,923 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| sim_neutral | nSL | phased | kept | 1,171,923 | 1,171,923 | 100.000 | OK (identical) |
| sim_neutral | nSL | unphased | kept | 1,171,923 | 1,171,923 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| sim_sweep | iHH12 | phased | kept | 54,454 | 54,454 | 100.000 | OK (identical) |
| sim_sweep | iHS | phased | kept | 54,454 | 54,454 | 100.000 | OK (identical) |
| sim_sweep | iHS | unphased | kept | 54,454 | 54,454 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| sim_sweep | nSL | phased | kept | 54,454 | 54,454 | 100.000 | OK (identical) |
| sim_sweep | nSL | unphased | kept | 54,454 | 54,454 | 100.000 | OK (identical; 0 cores only in selscan, EHH undefined) |
| xp_chr1_small | XP-EHH | phased | dropped | 294,060 | 294,060 | 100.000 | OK (identical) |
| xp_chr1_small | XP-EHH | phased | kept | 294,251 | 294,251 | 100.000 | OK (identical) |
| xp_chr1_small | XP-EHH | unphased | dropped | 294,191 | 294,191 | 100.000 | OK (identical) |
| xp_chr1_small | XP-EHH | unphased | kept | 294,250 | 294,250 | 100.000 | OK (identical) |
| xp_chr1_small | XP-nSL | phased | dropped | 294,081 | 294,081 | 100.000 | OK (identical) |
| xp_chr1_small | XP-nSL | phased | kept | 294,251 | 294,251 | 100.000 | OK (identical) |
| xp_chr1_small | XP-nSL | unphased | dropped | 294,191 | 294,191 | 100.000 | OK (identical) |
| xp_chr1_small | XP-nSL | unphased | kept | 294,250 | 294,250 | 100.000 | OK (identical) |
| xp_chr1 | XP-EHH | phased | dropped | 1,326,236 | 1,326,236 | 99.998 | OK (identical) |
| xp_chr1 | XP-EHH | phased | kept | 1,326,408 | 1,326,408 | 99.998 | OK (identical) |
| xp_chr1 | XP-EHH | unphased | dropped | 1,326,477 | 1,326,477 | 99.993 | OK (identical) |
| xp_chr1 | XP-EHH | unphased | kept | 1,326,556 | 1,326,556 | 99.993 | OK (identical) |
| xp_chr1 | XP-nSL | phased | dropped | 1,328,018 | 1,328,018 | 100.000 | OK (identical) |
| xp_chr1 | XP-nSL | phased | kept | 1,328,142 | 1,328,142 | 100.000 | OK (identical) |
| xp_chr1 | XP-nSL | unphased | dropped | 1,328,429 | 1,328,429 | 100.000 | OK (identical) |
| xp_chr1 | XP-nSL | unphased | kept | 1,328,508 | 1,328,508 | 100.000 | OK (identical) |

| dataset       | statistic | phasing  | tools                 | common loci | Pearson  |
|:--------------|:----------|:---------|:----------------------|------------:|:---------|
| chr1          | iHS       | phased   | selscan vs tidygensel |     523,524 | 1.000000 |
| chr1          | iHS       | phased   | selscan vs gensel     |     523,524 | 1.000000 |
| chr1          | iHS       | phased   | tidygensel vs gensel  |     523,524 | 1.000000 |
| chr1          | iHS       | unphased | selscan vs tidygensel |     520,379 | 1.000000 |
| chr1          | iHS       | unphased | selscan vs gensel     |     520,379 | 1.000000 |
| chr1          | iHS       | unphased | tidygensel vs gensel  |     520,379 | 1.000000 |
| chr10         | iHS       | phased   | selscan vs tidygensel |     349,237 | 1.000000 |
| chr10         | iHS       | phased   | selscan vs gensel     |     349,237 | 1.000000 |
| chr10         | iHS       | phased   | tidygensel vs gensel  |     349,237 | 1.000000 |
| chr10         | iHS       | unphased | selscan vs tidygensel |     346,890 | 1.000000 |
| chr10         | iHS       | unphased | selscan vs gensel     |     346,890 | 1.000000 |
| chr10         | iHS       | unphased | tidygensel vs gensel  |     346,890 | 1.000000 |
| chr19_small   | iHS       | phased   | selscan vs tidygensel |      12,123 | 1.000000 |
| chr19_small   | iHS       | phased   | selscan vs gensel     |      12,123 | 1.000000 |
| chr19_small   | iHS       | phased   | selscan vs rehh       |      12,123 | 0.955330 |
| chr19_small   | iHS       | phased   | selscan vs hapbin     |      12,021 | 1.000000 |
| chr19_small   | iHS       | phased   | tidygensel vs gensel  |      12,123 | 1.000000 |
| chr19_small   | iHS       | phased   | tidygensel vs rehh    |      12,123 | 0.955330 |
| chr19_small   | iHS       | phased   | tidygensel vs hapbin  |      12,021 | 1.000000 |
| chr19_small   | iHS       | phased   | gensel vs rehh        |      12,123 | 0.955330 |
| chr19_small   | iHS       | phased   | gensel vs hapbin      |      12,021 | 1.000000 |
| chr19_small   | iHS       | phased   | rehh vs hapbin        |      12,021 | 0.955081 |
| chr19_small   | iHS       | unphased | selscan vs tidygensel |      12,111 | 1.000000 |
| chr19_small   | iHS       | unphased | selscan vs gensel     |      12,111 | 1.000000 |
| chr19_small   | iHS       | unphased | selscan vs rehh       |      12,111 | 0.874059 |
| chr19_small   | iHS       | unphased | tidygensel vs gensel  |      12,111 | 1.000000 |
| chr19_small   | iHS       | unphased | tidygensel vs rehh    |      12,111 | 0.874059 |
| chr19_small   | iHS       | unphased | gensel vs rehh        |      12,111 | 0.874059 |
| chr19         | iHS       | phased   | selscan vs tidygensel |     161,871 | 1.000000 |
| chr19         | iHS       | phased   | selscan vs gensel     |     161,871 | 1.000000 |
| chr19         | iHS       | phased   | tidygensel vs gensel  |     161,871 | 1.000000 |
| chr19         | iHS       | unphased | selscan vs tidygensel |     161,106 | 1.000000 |
| chr19         | iHS       | unphased | selscan vs gensel     |     161,106 | 1.000000 |
| chr19         | iHS       | unphased | tidygensel vs gensel  |     161,106 | 1.000000 |
| chr6          | iHS       | phased   | selscan vs tidygensel |     461,292 | 1.000000 |
| chr6          | iHS       | phased   | selscan vs gensel     |     461,292 | 1.000000 |
| chr6          | iHS       | phased   | tidygensel vs gensel  |     461,292 | 1.000000 |
| chr6          | iHS       | unphased | selscan vs tidygensel |     458,362 | 1.000000 |
| chr6          | iHS       | unphased | selscan vs gensel     |     458,362 | 1.000000 |
| chr6          | iHS       | unphased | tidygensel vs gensel  |     458,362 | 1.000000 |
| scale_100k    | iHS       | phased   | selscan vs tidygensel |      11,832 | 1.000000 |
| scale_100k    | iHS       | phased   | selscan vs gensel     |      11,832 | 1.000000 |
| scale_100k    | iHS       | phased   | tidygensel vs gensel  |      11,832 | 1.000000 |
| scale_100k    | iHS       | unphased | selscan vs tidygensel |      11,832 | 1.000000 |
| scale_100k    | iHS       | unphased | selscan vs gensel     |      11,832 | 1.000000 |
| scale_100k    | iHS       | unphased | tidygensel vs gensel  |      11,832 | 1.000000 |
| scale_10k     | iHS       | phased   | selscan vs tidygensel |      11,986 | 1.000000 |
| scale_10k     | iHS       | phased   | selscan vs gensel     |      11,986 | 1.000000 |
| scale_10k     | iHS       | phased   | tidygensel vs gensel  |      11,986 | 1.000000 |
| scale_10k     | iHS       | unphased | selscan vs tidygensel |      11,986 | 1.000000 |
| scale_10k     | iHS       | unphased | selscan vs gensel     |      11,986 | 1.000000 |
| scale_10k     | iHS       | unphased | tidygensel vs gensel  |      11,986 | 1.000000 |
| scale_500k    | iHS       | phased   | selscan vs tidygensel |      11,136 | 1.000000 |
| scale_500k    | iHS       | phased   | selscan vs gensel     |      11,136 | 1.000000 |
| scale_500k    | iHS       | phased   | tidygensel vs gensel  |      11,136 | 1.000000 |
| scale_500k    | iHS       | unphased | selscan vs tidygensel |      11,136 | 1.000000 |
| scale_500k    | iHS       | unphased | selscan vs gensel     |      11,136 | 1.000000 |
| scale_500k    | iHS       | unphased | tidygensel vs gensel  |      11,136 | 1.000000 |
| scale_50k     | iHS       | phased   | selscan vs tidygensel |      11,963 | 1.000000 |
| scale_50k     | iHS       | phased   | selscan vs gensel     |      11,963 | 1.000000 |
| scale_50k     | iHS       | phased   | tidygensel vs gensel  |      11,963 | 1.000000 |
| scale_50k     | iHS       | unphased | selscan vs tidygensel |      11,963 | 1.000000 |
| scale_50k     | iHS       | unphased | selscan vs gensel     |      11,963 | 1.000000 |
| scale_50k     | iHS       | unphased | tidygensel vs gensel  |      11,963 | 1.000000 |
| sim_neutral   | iHS       | phased   | selscan vs tidygensel |   1,171,923 | 1.000000 |
| sim_neutral   | iHS       | phased   | selscan vs gensel     |   1,171,923 | 1.000000 |
| sim_neutral   | iHS       | phased   | tidygensel vs gensel  |   1,171,923 | 1.000000 |
| sim_neutral   | iHS       | unphased | selscan vs tidygensel |   1,171,923 | 1.000000 |
| sim_neutral   | iHS       | unphased | selscan vs gensel     |   1,171,923 | 1.000000 |
| sim_neutral   | iHS       | unphased | tidygensel vs gensel  |   1,171,923 | 1.000000 |
| sim_sweep     | iHS       | phased   | selscan vs tidygensel |      54,454 | 1.000000 |
| sim_sweep     | iHS       | phased   | selscan vs gensel     |      54,454 | 1.000000 |
| sim_sweep     | iHS       | phased   | tidygensel vs gensel  |      54,454 | 1.000000 |
| sim_sweep     | iHS       | unphased | selscan vs tidygensel |      54,454 | 1.000000 |
| sim_sweep     | iHS       | unphased | selscan vs gensel     |      54,454 | 1.000000 |
| sim_sweep     | iHS       | unphased | tidygensel vs gensel  |      54,454 | 1.000000 |
| xp_chr1_small | XP-EHH    | phased   | selscan vs tidygensel |     294,251 | 1.000000 |
| xp_chr1_small | XP-EHH    | phased   | selscan vs gensel     |     294,251 | 1.000000 |
| xp_chr1_small | XP-EHH    | phased   | selscan vs rehh       |     294,251 | 0.892683 |
| xp_chr1_small | XP-EHH    | phased   | selscan vs hapbin     |     294,032 | 0.999860 |
| xp_chr1_small | XP-EHH    | phased   | tidygensel vs gensel  |     294,251 | 1.000000 |
| xp_chr1_small | XP-EHH    | phased   | tidygensel vs rehh    |     294,251 | 0.892683 |
| xp_chr1_small | XP-EHH    | phased   | tidygensel vs hapbin  |     294,032 | 0.999860 |
| xp_chr1_small | XP-EHH    | phased   | gensel vs rehh        |     294,251 | 0.892683 |
| xp_chr1_small | XP-EHH    | phased   | gensel vs hapbin      |     294,032 | 0.999860 |
| xp_chr1_small | XP-EHH    | phased   | rehh vs hapbin        |     294,032 | 0.892838 |
| xp_chr1_small | XP-EHH    | unphased | selscan vs tidygensel |     294,250 | 1.000000 |
| xp_chr1_small | XP-EHH    | unphased | selscan vs gensel     |     294,250 | 1.000000 |
| xp_chr1_small | XP-EHH    | unphased | selscan vs rehh       |     294,239 | 0.563754 |
| xp_chr1_small | XP-EHH    | unphased | tidygensel vs gensel  |     294,250 | 1.000000 |
| xp_chr1_small | XP-EHH    | unphased | tidygensel vs rehh    |     294,239 | 0.563754 |
| xp_chr1_small | XP-EHH    | unphased | gensel vs rehh        |     294,239 | 0.563754 |
| xp_chr1       | XP-EHH    | phased   | selscan vs tidygensel |   1,326,408 | 1.000000 |
| xp_chr1       | XP-EHH    | phased   | selscan vs gensel     |   1,326,408 | 1.000000 |
| xp_chr1       | XP-EHH    | phased   | tidygensel vs gensel  |   1,326,408 | 1.000000 |
| xp_chr1       | XP-EHH    | unphased | selscan vs tidygensel |   1,326,556 | 1.000000 |
| xp_chr1       | XP-EHH    | unphased | selscan vs gensel     |   1,326,556 | 1.000000 |
| xp_chr1       | XP-EHH    | unphased | tidygensel vs gensel  |   1,326,556 | 1.000000 |

### Scan times

The scan time is the part of the total time spent computing the
statistic: it leaves out reading the input, that is, the parsing of the
VCF file by selscan and gensel, and the start of R and the loading of
the `gen_tibble` for tidygensel. Each point is a statistic, with eight
threads:

![](benchmark_files/figure-html/scan-figure-1.png)

| dataset     | statistic | phasing  | gensel | selscan v3.1.0 | selscan v3.2.0 | tidygensel |
|:------------|:----------|:---------|:-------|:---------------|:---------------|:-----------|
| chr1        | iHH12     | phased   | 1.2 s  | 1.5 min        | 3.5 s          | 2.2 s      |
| chr1        | iHS       | phased   | 1.2 s  | 2.0 min        | 4.2 s          | 2.1 s      |
| chr1        | iHS       | unphased | 1.5 s  | 1.6 min        | 3.5 s          | 2.3 s      |
| chr1        | nSL       | phased   | 0.9 s  | 58.0 s         | 2.8 s          | 1.9 s      |
| chr1        | nSL       | unphased | 1.3 s  | 1.3 min        | 2.9 s          | 2.2 s      |
| chr10       | iHH12     | phased   | 0.8 s  | 1.1 min        | 2.3 s          | 1.5 s      |
| chr10       | iHS       | phased   | 0.8 s  | 1.4 min        | 2.8 s          | 1.5 s      |
| chr10       | iHS       | unphased | 1.1 s  | 1.1 min        | 2.4 s          | 1.6 s      |
| chr10       | nSL       | phased   | 0.6 s  | 38.8 s         | 1.8 s          | 1.2 s      |
| chr10       | nSL       | unphased | 0.9 s  | 53.2 s         | 1.9 s          | 1.4 s      |
| chr19       | iHH12     | phased   | 0.5 s  | 39.0 s         | 1.4 s          | 0.9 s      |
| chr19       | iHS       | phased   | 0.4 s  | 52.3 s         | 1.6 s          | 0.8 s      |
| chr19       | iHS       | unphased | 0.6 s  | 38.5 s         | 1.4 s          | 0.9 s      |
| chr19       | nSL       | phased   | 0.3 s  | 23.5 s         | 1.1 s          | 0.7 s      |
| chr19       | nSL       | unphased | 0.5 s  | 31.8 s         | 1.2 s          | 0.8 s      |
| chr6        | iHH12     | phased   | 1.2 s  | 2.9 min        | 3.7 s          | 2.1 s      |
| chr6        | iHS       | phased   | 1.2 s  | 4.3 min        | 4.8 s          | 2.0 s      |
| chr6        | iHS       | unphased | 1.6 s  | 3.4 min        | 4.0 s          | 2.2 s      |
| chr6        | nSL       | phased   | 0.8 s  | 1.0 min        | 2.7 s          | 1.6 s      |
| chr6        | nSL       | unphased | 1.2 s  | 1.3 min        | 2.8 s          | 1.8 s      |
| scale_100k  | iHS       | phased   | 0.2 s  | 1.3 min        | 1.6 s          | 0.3 s      |
| scale_100k  | iHS       | unphased | 0.3 s  | 35.8 s         | 1.6 s          | 0.4 s      |
| scale_500k  | iHS       | phased   | 4.7 s  | 6.1 min        | 10.1 s         | 6.1 s      |
| scale_500k  | iHS       | unphased | 1.5 s  | 2.3 min        | 6.5 s          | 1.8 s      |
| sim_neutral | iHH12     | phased   | 2.1 s  | 3.3 min        | 9.3 s          | 3.4 s      |
| sim_neutral | iHS       | phased   | 2.3 s  | 13.6 min       | 11.0 s         | 3.4 s      |
| sim_neutral | iHS       | unphased | 4.7 s  | 7.5 min        | 13.6 s         | 5.1 s      |
| sim_neutral | nSL       | phased   | 2.1 s  | 3.7 min        | 8.8 s          | 3.2 s      |
| sim_neutral | nSL       | unphased | 4.0 s  | 5.5 min        | 9.5 s          | 4.5 s      |
| sim_sweep   | iHH12     | phased   | 0.2 s  | 5.5 min        | 1.2 s          | 0.6 s      |
| sim_sweep   | iHS       | phased   | 0.2 s  | 10.8 min       | 1.2 s          | 0.7 s      |
| sim_sweep   | iHS       | unphased | 0.3 s  | 10.0 min       | 1.2 s          | 0.7 s      |
| sim_sweep   | nSL       | phased   | 0.1 s  | 12.9 s         | 0.8 s          | 0.6 s      |
| sim_sweep   | nSL       | unphased | 0.2 s  | 16.7 s         | 0.6 s          | 0.6 s      |
| xp_chr1     | XP-EHH    | phased   | 0.8 s  | 26.7 s         | 2.3 s          | 0.7 s      |
| xp_chr1     | XP-EHH    | unphased | 0.7 s  | 11.8 s         | 2.1 s          | 0.6 s      |
| xp_chr1     | XP-nSL    | phased   | 0.7 s  | 15.0 s         | 2.3 s          | 0.6 s      |
| xp_chr1     | XP-nSL    | unphased | 0.7 s  | 11.3 s         | 2.1 s          | 0.5 s      |

Scan time with eight threads. {.table}

| tool       | threads | analyses | median speed-up over selscan 3.1 | range     |
|:-----------|--------:|---------:|:---------------------------------|:----------|
| gensel     |       1 |        2 | 88 x                             | 35-141 x  |
| gensel     |       8 |       38 | 81 x                             | 16-2818 x |
| selscan32  |       1 |        2 | 25 x                             | 14-37 x   |
| selscan32  |       8 |       38 | 28 x                             | 5-527 x   |
| tidygensel |       1 |        2 | 71 x                             | 34-108 x  |
| tidygensel |       8 |       38 | 45 x                             | 21-972 x  |

Scan time of selscan 3.1 divided by that of tidygensel, gensel or
selscan 3.2. With one thread, selscan 3.1 was run on few of the
datasets. {.table}

The scan times with one and eight threads:

![](benchmark_files/figure-html/chromosomes-figure-1.png)

### Length of the extensions

To measure how the cost of a scan grows with the length of the
haplotypes, we changed how far each core may extend, and timed the scan
alone, with one thread: nSL on 5 Mb of chromosome 19, and iHS on the
simulated sweep (without selscan 3.1, which would have taken hours per
point).

![](benchmark_files/figure-html/extension-experiment-1.png)

On chromosome 19, as the mean extension grew 96-fold, the time per core
grew 134-fold in selscan 3.1, but only 4.2-fold in gensel, 3.3-fold in
tidygensel and 2.8-fold in selscan 3.2 (it grows at all because nSL has
no EHH cutoff, so that longer extensions keep more of the curve). On the
simulated sweep, a 47-fold longer extension added only 25% to the time
of gensel, 13% to that of tidygensel and 18% to that of selscan 3.2.

The mean extension (in loci, per direction) in each analysis shows how
far each core reaches, and so how much work selscan does that a single
sweep shares between cores:

| dataset | statistic | phasing | cores scored | mean extension (loci) | 95th percentile |
|:---|:---|:---|---:|---:|---:|
| chr19 | iHS | phased | 161,871 | 233 | 648 |
| chr19 | iHS | unphased | 161,106 | 132 | 387 |
| chr19 | nSL | phased | 162,283 | 100 | 100 |
| chr19 | nSL | unphased | 161,296 | 100 | 100 |
| chr19 | iHH12 | phased | 162,197 | 127 | 365 |
| xp_chr1 | XP-EHH | phased | 1,328,058 | 169 | 291 |
| xp_chr1 | XP-EHH | unphased | 1,328,508 | 60 | 124 |
| xp_chr1 | XP-nSL | phased | 1,328,142 | 96 | 100 |
| xp_chr1 | XP-nSL | unphased | 1,328,508 | 56 | 100 |
| chr19_small | iHS | phased | 12,123 | 204 | 469 |
| chr19_small | iHS | unphased | 12,111 | 115 | 316 |
| chr19_small | nSL | phased | 12,123 | 100 | 100 |
| chr19_small | nSL | unphased | 12,111 | 100 | 100 |
| chr19_small | iHH12 | phased | 12,123 | 124 | 350 |
| xp_chr1_small | XP-EHH | phased | 294,251 | 164 | 277 |
| xp_chr1_small | XP-EHH | unphased | 294,250 | 60 | 121 |
| xp_chr1_small | XP-nSL | phased | 294,251 | 96 | 100 |
| xp_chr1_small | XP-nSL | unphased | 294,250 | 57 | 100 |
| sim_sweep | iHS | phased | 54,454 | 5,173 | 6,760 |
| sim_sweep | iHS | unphased | 54,454 | 2,473 | 6,337 |
| sim_sweep | nSL | phased | 54,454 | 100 | 100 |
| sim_sweep | nSL | unphased | 54,454 | 100 | 100 |
| sim_sweep | iHH12 | phased | 54,454 | 701 | 1,537 |
| scale_10k | iHS | phased | 11,986 | 415 | 1,087 |
| scale_10k | iHS | unphased | 11,986 | 114 | 321 |
| scale_50k | iHS | phased | 11,963 | 407 | 1,056 |
| scale_50k | iHS | unphased | 11,963 | 113 | 324 |
| scale_100k | iHS | phased | 11,832 | 414 | 1,061 |
| scale_100k | iHS | unphased | 11,832 | 116 | 336 |
| scale_500k | iHS | phased | 11,136 | 397 | 1,032 |
| scale_500k | iHS | unphased | 11,136 | 111 | 318 |
| chr10 | iHS | phased | 350,300 | 220 | 502 |
| chr10 | iHS | unphased | 348,112 | 128 | 330 |
| chr10 | nSL | phased | 350,510 | 100 | 100 |
| chr10 | nSL | unphased | 348,145 | 100 | 100 |
| chr10 | iHH12 | phased | 350,572 | 122 | 293 |
| chr6 | iHS | phased | 461,292 | 401 | 1,056 |
| chr6 | iHS | unphased | 458,362 | 223 | 619 |
| chr6 | nSL | phased | 461,237 | 100 | 100 |
| chr6 | nSL | unphased | 458,249 | 100 | 100 |
| chr6 | iHH12 | phased | 461,371 | 179 | 448 |
| chr1 | iHS | phased | 523,950 | 209 | 465 |
| chr1 | iHS | unphased | 520,941 | 123 | 312 |
| chr1 | nSL | phased | 523,968 | 100 | 100 |
| chr1 | nSL | unphased | 520,639 | 100 | 100 |
| chr1 | iHH12 | phased | 524,384 | 115 | 265 |
| sim_neutral | iHS | phased | 1,171,923 | 413 | 1,070 |
| sim_neutral | iHS | unphased | 1,171,923 | 113 | 327 |
| sim_neutral | nSL | phased | 1,171,923 | 100 | 100 |
| sim_neutral | nSL | unphased | 1,171,923 | 100 | 100 |
| sim_neutral | iHH12 | phased | 1,171,923 | 58 | 91 |

## How the benchmark was run

### The data

| dataset           | individuals | haplotypes |     sites | sites with MAF \>= 0.05 |
|:------------------|------------:|-----------:|----------:|------------------------:|
| sim_sweep         |      10,000 |     20,000 |   775,047 |                  54,444 |
| scale_10k         |       5,000 |     10,000 |    38,986 |                  11,981 |
| scale_50k         |      25,000 |     50,000 |    45,699 |                  11,961 |
| chr19             |       3,202 |      6,404 | 1,396,106 |                 162,528 |
| xp_chr1           |          99 |        198 | 1,328,862 |                 460,868 |
| xp_chr1.CHB       |         103 |        206 | 1,328,862 |                 424,311 |
| chr19_small       |       3,202 |      6,404 |   117,157 |                  12,123 |
| xp_chr1_small     |          99 |        198 |   294,251 |                  95,470 |
| xp_chr1_small.CHB |         103 |        206 |   294,251 |                  91,678 |
| scale_100k        |      50,000 |    100,000 |    48,582 |                  11,832 |
| scale_500k        |     250,000 |    500,000 |    53,996 |                  11,136 |
| chr10             |       2,503 |      5,006 | 3,632,297 |                 350,710 |
| chr6              |       3,202 |      6,404 | 3,713,497 |                 461,437 |
| chr1              |       2,503 |      5,006 | 5,795,045 |                 524,897 |
| sim_neutral       |       5,000 |     10,000 | 3,898,135 |               1,171,034 |

The real data are phased genotypes of the 1000 Genomes Project:
chromosome 19 with all 3,202 individuals of the NYGC high-coverage
release (GRCh38, `chr19`), chromosome 1 of phase 3 for CEU against CHB
(`xp_chr1`, cross-population statistics), and windows of each (5 Mb of
chromosome 19, `chr19_small`; 50 Mb of chromosome 1, `xp_chr1_small`),
on which the slower tools can run. The whole chromosomes `chr1` and
`chr10` (phase 3) and `chr6` (NYGC release) are those of the selscan 2.1
benchmark. The simulations (msprime) are a selective sweep
(`sim_sweep`), samples of 10,000 to 500,000 haplotypes (`scale_*`), and
a 1 Gb neutral genome (`sim_neutral`).

### Running the programs

Every run was timed on an otherwise idle desktop (Intel i9-13900, 8
performance and 16 efficiency cores, 125 GB of RAM). Runs with one
thread were pinned to a performance core, and runs with eight threads to
the eight performance cores (cores 0-7); the efficiency cores were not
used, since run times varied on them. tidygensel and gensel were built
with `-O2`, and selscan, rehh and hapbin are their release versions.
tidygensel and gensel (and tidygensel’s import) were run five times per
cell with eight threads, and two or three times with one; selscan twice,
rehh and hapbin once. When a cell has three or more runs, the first is
dropped; we report the minimum of the others. selscan was run with one
thread only on `chr19`, `xp_chr1` and the small datasets, since its
single-threaded runs on the large ones take hours. selscan 3.2 was run
on the same datasets as selscan 3.1, and with one thread on all of them
but the samples of 10,000 to 500,000 haplotypes. selscan, rehh and
hapbin were run on 9 and 10 December 2026, tidygensel and gensel (with
their workflows) and selscan 3.2 on 19 December 2026, with the versions
above; tidygensel’s import read the VCF files with the names of the loci
stored as integers (`names_as_int = TRUE`). With 500,000 haplotypes,
tidygensel and gensel were also run with four threads (cores 0-3). Every
tool was given the same data and parameters: the selscan defaults
(`--cutoff 0.05`, `--maf 0.05`, `--max-extend 1000000`,
`--max-extend-nsl 100`, `--gap-scale 20000`, `--max-gap 200000`), the
interpolated GRCh38 genetic map, and `--trunc-ok`, as in the selscan 2.1
benchmark.

### Machine and software

| program     | version    | commit  |
|:------------|:-----------|:--------|
| tidygensel  | 0.1.4      | d0119f4 |
| tidypopgen  | 1.1.0.9027 | cc72855 |
| gensel      | 0.1.4      | 5dea8ba |
| selscan     | v3.1.0     |         |
| selscan 3.2 | v3.2.0     |         |
| rehh        | 3.2.3      |         |
| hapbin      | v1.3.0     |         |

- dates: 2026-12-09 to 2026-12-19
- host: manica01
- cpu: 13th Gen Intel(R) Core(TM) i9-13900
- gcc: g++ (Ubuntu 13.3.0-6ubuntu2~24.04.2) 13.3.0
- R: Rscript (R) version 4.5.2 (2025-10-31)
- threads: 1 8 (1: core 2; 8: cores 0-7; 4, for scale_500k: cores 0-3)
- tidygensel locus names: integer (names_as_int = TRUE)

### Reproducing the benchmark

The scripts are in `paper/benchmark/` of the
[repository](https://github.com/EvolEcolGroup/tidygensel), with their
documentation in `paper/benchmark/plan.md`. `config.sh` sets the tools,
the datasets and the parameters; `make` downloads and filters the data,
builds the tools, runs them and writes the tables. On the desktop,
`dev_notes/benchmark/run_desktop.sh` runs the whole benchmark
unattended, and `dev_notes/benchmark/run_retime.sh` times the tools
pinned to the performance cores (and the workflows, with
`10_workflows.sh`). The summary files of the runs are kept in
`dev_notes/benchmark/`, and
`dev_notes/benchmark/collect_article_results.R` collects them into the
files this article reads.

## References

Han J-X, Manica A (2026) tidygensel and gensel: exact EHH-based
selection scans with the positional Burrows-Wheeler transform. bioRxiv.
<https://www.biorxiv.org/content/10.64898/2026.12.15.774234v1>

Rahman A, Smith TQ, Szpiech ZA (2025) Fast and memory-efficient dynamic
programming approach for large-scale EHH-based selection scans.
Molecular Biology and Evolution 42(11): msaf275.

Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
program to perform EHH-based scans for positive selection. Molecular
Biology and Evolution 31: 2824-2827.
