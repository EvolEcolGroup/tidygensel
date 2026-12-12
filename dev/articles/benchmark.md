# Benchmark: tidygensel, gensel and selscan

This article is built from the summary files of the benchmark runs on
our desktop in December 2026 (`benchmark_results/`, next to this file):
the accuracy comparisons of the first run, on 8 December, and the
timings of one series of runs on 9 and 10 December, with tidygensel and
gensel at their final versions (`benchmark_results/retime2/`,
`retime2s/` and `retime3/`).

This article compares the speed, memory and results of `tidygensel`, of
`gensel` (its command-line front end, which shares the same C++ code),
and of [selscan](https://github.com/szpiech/selscan), the reference
implementation of these statistics, on whole human chromosomes and on
simulated data of up to half a million haplotypes. On small datasets it
also includes [rehh](https://cran.r-project.org/package=rehh) and
[hapbin](https://github.com/evotools/hapbin). The datasets and command
lines follow the benchmark of selscan 2.1 (Rahman, Smith & Szpiech
2025), so the results can be compared with theirs.

## Machine and versions

- date: 2026-12-09T12:45:00+00:00
- host: manica01
- benchmark scripts: 0cb0f2529abdfcc82a6e8cd4939883f293d15653
- tidygensel: 75184b5506873d34bb7ba02324bb369e1e2ae45c (0.0.0.9005)
- tidypopgen: 0fb0023018b3efc3472743ac051f7d117ff5736a (1.1.0.9026)
- gensel: 9f0ca14c52498411611e393be3b9e46a296df4a1 (gensel 0.1.0
  (tidygensel core 75184b5506; BGZF blocks decompressed with libdeflate
  1.27))
- selscan: selscan v3.1.0 at 8 threads
- cpu: Model name: 13th Gen Intel(R) Core(TM) i9-13900
- gcc: g++ (Ubuntu 13.3.0-6ubuntu2~24.04.1) 13.3.0
- R: Rscript (R) version 4.5.2 (2025-10-31)
- threads: 1 8 (1: core 2; 8: cores 0-7; 4, for scale_500k: cores 0-3)
- gensel: 0.1.0
- hapbin: 1.3.0
- rehh: 3.2.3
- selscan3: 3.1.0
- tidygensel: 0.0.0.9005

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
single-threaded runs on the large ones take hours. All the runs were
made in one series on 9 and 10 December, after the last optimisations of
tidygensel and gensel. With 500,000 haplotypes, tidygensel and gensel
were also run with four threads (cores 0-3). Every tool was given the
same data and parameters: the selscan defaults (`--cutoff 0.05`,
`--maf 0.05`, `--max-extend 1000000`, `--max-extend-nsl 100`,
`--gap-scale 20000`, `--max-gap 200000`), the interpolated GRCh38
genetic map, and `--trunc-ok`, as in the selscan 2.1 benchmark.

## Datasets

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

## All tools on small datasets

rehh and hapbin are one to several orders of magnitude slower, or need
much more memory, than the other tools, so they were run on the windows
only (phased iHS on `chr19_small`, phased XP-EHH on `xp_chr1_small`),
with one and eight threads. The total time is the whole run, including
reading the input, except for tidygensel, which starts from a
`gen_tibble` built once per dataset (its build time is given under
Memory).

| dataset       | statistic | tool           | threads: 1 | threads: 8 |
|:--------------|:----------|:---------------|:-----------|:-----------|
| chr19_small   | iHS       | gensel         | 0.7 s      | 0.2 s      |
| chr19_small   | iHS       | hapbin 1.3.0   | 1.6 min    | 12.5 s     |
| chr19_small   | iHS       | rehh 3.2.3     | 9.0 min    | 5.3 min    |
| chr19_small   | iHS       | selscan v3.1.0 | 28.7 s     | 4.5 s      |
| chr19_small   | iHS       | tidygensel     | 1.2 s      | 0.8 s      |
| xp_chr1_small | XP-EHH    | gensel         | 1.3 s      | 0.4 s      |
| xp_chr1_small | XP-EHH    | hapbin 1.3.0   | 32.5 s     | 4.8 s      |
| xp_chr1_small | XP-EHH    | rehh 3.2.3     | 6.9 min    | 3.9 min    |
| xp_chr1_small | XP-EHH    | selscan v3.1.0 | 38.7 s     | 5.6 s      |
| xp_chr1_small | XP-EHH    | tidygensel     | 1.9 s      | 1.1 s      |

![](benchmark_files/figure-html/alltools-figure-1.png)

## Whole chromosomes

On whole chromosomes we compare tidygensel and gensel with selscan, for
every statistic, phased and unphased (iHH12 has no unphased version).
Scan times leave out reading the input: selscan and gensel parse the VCF
file on every run, whereas tidygensel reads a `gen_tibble` that is built
once (its build time is given below).

| dataset     | statistic | phasing  | gensel | selscan v3.1.0 | tidygensel |
|:------------|:----------|:---------|:-------|:---------------|:-----------|
| chr1        | iHH12     | phased   | 1.7 s  | 1.5 min        | 3.5 s      |
| chr1        | iHS       | phased   | 1.8 s  | 2.0 min        | 4.0 s      |
| chr1        | iHS       | unphased | 1.7 s  | 1.6 min        | 4.3 s      |
| chr1        | nSL       | phased   | 1.3 s  | 58.0 s         | 3.6 s      |
| chr1        | nSL       | unphased | 1.5 s  | 1.3 min        | 4.2 s      |
| chr10       | iHH12     | phased   | 1.2 s  | 1.1 min        | 2.3 s      |
| chr10       | iHS       | phased   | 1.2 s  | 1.4 min        | 2.6 s      |
| chr10       | iHS       | unphased | 1.2 s  | 1.1 min        | 2.7 s      |
| chr10       | nSL       | phased   | 0.8 s  | 38.8 s         | 2.3 s      |
| chr10       | nSL       | unphased | 1.0 s  | 53.2 s         | 2.6 s      |
| chr19       | iHH12     | phased   | 0.7 s  | 39.0 s         | 1.0 s      |
| chr19       | iHS       | phased   | 0.7 s  | 52.3 s         | 1.1 s      |
| chr19       | iHS       | unphased | 0.7 s  | 38.5 s         | 1.2 s      |
| chr19       | nSL       | phased   | 0.5 s  | 23.5 s         | 0.9 s      |
| chr19       | nSL       | unphased | 0.6 s  | 31.8 s         | 1.1 s      |
| chr6        | iHH12     | phased   | 1.8 s  | 2.9 min        | 3.1 s      |
| chr6        | iHS       | phased   | 1.9 s  | 4.3 min        | 3.4 s      |
| chr6        | iHS       | unphased | 1.9 s  | 3.4 min        | 3.5 s      |
| chr6        | nSL       | phased   | 1.2 s  | 1.0 min        | 2.8 s      |
| chr6        | nSL       | unphased | 1.4 s  | 1.3 min        | 3.1 s      |
| sim_neutral | iHH12     | phased   | 4.1 s  | 3.3 min        | 5.4 s      |
| sim_neutral | iHS       | phased   | 4.3 s  | 13.6 min       | 5.8 s      |
| sim_neutral | iHS       | unphased | 5.8 s  | 7.5 min        | 7.6 s      |
| sim_neutral | nSL       | phased   | 3.3 s  | 3.7 min        | 4.9 s      |
| sim_neutral | nSL       | unphased | 5.0 s  | 5.5 min        | 6.8 s      |
| sim_sweep   | iHH12     | phased   | 0.5 s  | 5.5 min        | 0.9 s      |
| sim_sweep   | iHS       | phased   | 0.4 s  | 10.8 min       | 0.9 s      |
| sim_sweep   | iHS       | unphased | 0.5 s  | 10.0 min       | 1.1 s      |
| sim_sweep   | nSL       | phased   | 0.2 s  | 12.9 s         | 0.7 s      |
| sim_sweep   | nSL       | unphased | 0.2 s  | 16.7 s         | 0.8 s      |
| xp_chr1     | XP-EHH    | phased   | 1.0 s  | 26.7 s         | 1.0 s      |
| xp_chr1     | XP-EHH    | unphased | 0.8 s  | 11.8 s         | 0.7 s      |
| xp_chr1     | XP-nSL    | phased   | 0.8 s  | 15.0 s         | 0.8 s      |
| xp_chr1     | XP-nSL    | unphased | 0.7 s  | 11.3 s         | 0.7 s      |

Scan time at eight threads. {.table}

![](benchmark_files/figure-html/chromosomes-figure-1.png)

| tool       | threads | cells | median speed-up over selscan | range     |
|:-----------|--------:|------:|:-----------------------------|:----------|
| gensel     |       1 |     2 | 57 x                         | 27-87 x   |
| gensel     |       8 |    34 | 57 x                         | 15-1705 x |
| tidygensel |       1 |     2 | 49 x                         | 27-71 x   |
| tidygensel |       8 |    34 | 28 x                         | 16-689 x  |

Scan time of selscan divided by that of tidygensel or gensel, over the
cells above. {.table}

### Whole runs from the VCF file

Whole runs include reading the input. selscan and gensel parse the VCF
file on every run (gensel in parallel); tidygensel builds a `gen_tibble`
from it once, and every analysis of the same data starts from it (its
run includes starting R and loading the `gen_tibble`). For a single
analysis, tidygensel therefore costs the build plus a run, and each
further analysis only a run.

| dataset     | statistic | phasing  | selscan  | gensel | tidygensel: build (once) + run |
|:------------|:----------|:---------|:---------|:-------|:-------------------------------|
| chr1        | iHH12     | phased   | 2.2 min  | 5.1 s  | 22.6 s + 10.3 s                |
| chr1        | iHS       | phased   | 2.7 min  | 5.2 s  | 22.6 s + 10.8 s                |
| chr1        | iHS       | unphased | 2.2 min  | 5.3 s  | 22.6 s + 11.4 s                |
| chr1        | nSL       | phased   | 1.6 min  | 4.1 s  | 22.6 s + 10.5 s                |
| chr1        | nSL       | unphased | 1.9 min  | 4.4 s  | 22.6 s + 11.2 s                |
| chr10       | iHH12     | phased   | 1.5 min  | 3.3 s  | 14.0 s + 6.7 s                 |
| chr10       | iHS       | phased   | 1.8 min  | 3.3 s  | 14.0 s + 7.0 s                 |
| chr10       | iHS       | unphased | 1.5 min  | 3.3 s  | 14.0 s + 7.3 s                 |
| chr10       | nSL       | phased   | 1.1 min  | 2.6 s  | 14.0 s + 6.8 s                 |
| chr10       | nSL       | unphased | 1.3 min  | 2.8 s  | 14.0 s + 7.2 s                 |
| chr19       | iHH12     | phased   | 51.7 s   | 1.9 s  | 6.7 s + 3.1 s                  |
| chr19       | iHS       | phased   | 1.1 min  | 1.9 s  | 6.7 s + 3.4 s                  |
| chr19       | iHS       | unphased | 50.9 s   | 1.9 s  | 6.7 s + 3.4 s                  |
| chr19       | nSL       | phased   | 35.9 s   | 1.6 s  | 6.7 s + 3.2 s                  |
| chr19       | nSL       | unphased | 43.8 s   | 1.7 s  | 6.7 s + 3.3 s                  |
| chr6        | iHH12     | phased   | 3.5 min  | 5.0 s  | 17.2 s + 7.7 s                 |
| chr6        | iHS       | phased   | 4.8 min  | 5.2 s  | 17.2 s + 8.1 s                 |
| chr6        | iHS       | unphased | 4.0 min  | 5.2 s  | 17.2 s + 8.3 s                 |
| chr6        | nSL       | phased   | 1.6 min  | 4.1 s  | 17.2 s + 7.6 s                 |
| chr6        | nSL       | unphased | 1.9 min  | 4.4 s  | 17.2 s + 8.1 s                 |
| sim_neutral | iHH12     | phased   | 4.2 min  | 9.6 s  | 22.3 s + 10.8 s                |
| sim_neutral | iHS       | phased   | 14.5 min | 9.8 s  | 22.3 s + 11.4 s                |
| sim_neutral | iHS       | unphased | 8.6 min  | 11.4 s | 22.3 s + 13.2 s                |
| sim_neutral | nSL       | phased   | 4.6 min  | 8.4 s  | 22.3 s + 10.4 s                |
| sim_neutral | nSL       | unphased | 6.5 min  | 10.0 s | 22.3 s + 12.4 s                |
| sim_sweep   | iHH12     | phased   | 5.9 min  | 1.7 s  | 6.4 s + 2.2 s                  |
| sim_sweep   | iHS       | phased   | 11.1 min | 1.6 s  | 6.4 s + 2.3 s                  |
| sim_sweep   | iHS       | unphased | 10.3 min | 1.7 s  | 6.4 s + 2.5 s                  |
| sim_sweep   | nSL       | phased   | 33.6 s   | 1.4 s  | 6.4 s + 2.2 s                  |
| sim_sweep   | nSL       | unphased | 36.1 s   | 1.4 s  | 6.4 s + 2.2 s                  |
| xp_chr1     | XP-EHH    | phased   | 28.5 s   | 1.6 s  | 3.9 s + 2.9 s                  |
| xp_chr1     | XP-EHH    | unphased | 13.9 s   | 1.4 s  | 3.9 s + 2.7 s                  |
| xp_chr1     | XP-nSL    | phased   | 16.2 s   | 1.3 s  | 3.9 s + 2.8 s                  |
| xp_chr1     | XP-nSL    | unphased | 12.7 s   | 1.2 s  | 3.9 s + 2.6 s                  |

Whole runs from the VCF file at eight threads. {.table}

| comparison | cells | median speed-up over selscan | range |
|:---|---:|:---|:---|
| gensel, each analysis | 34 | 27 x | 10 x - 418 x |
| tidygensel, one analysis (build + run) | 34 | 4.4 x | 2.0 x - 77 x |
| tidygensel, each further analysis (run) | 34 | 15 x | 4.8 x - 291 x |

Whole run of selscan divided by that of gensel or tidygensel, at eight
threads, over the cells above. {.table}

## Sample size

The PBWT sweep costs a constant amount per haplotype and locus, plus the
work of integrating each curve, so the time should grow about linearly
with the number of haplotypes. The `scale_*` datasets hold 10,000 to
500,000 haplotypes over about 12,000 sites with MAF \>= 0.05 (phased
iHS). With 500,000 haplotypes, phased iHS was faster with four threads
than with eight (scan time 4.2 s against 7.1 s in tidygensel, 3.6 s
against 5.6 s in gensel). Each chunk of a sweep has its own PBWT, of 16
bytes per haplotype: with 500,000 haplotypes, those of eight chunks
running at once no longer fit in the 36 MB cache of the processor,
whereas those of four do. How many threads are best therefore depends on
the machine and the data
([`?loci_ihs`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
argument `n_cores`).

![](benchmark_files/figure-html/scaling-1.png)

## Memory

Memory is the peak memory allocated by each process (anonymous resident
memory, RssAnon, sampled every 0.2 s; for gensel’s runs shorter than
that, its peak resident memory). tidygensel reads the genotypes through
a memory map of the `gen_tibble`’s backing file, whose pages are counted
separately by the operating system and can be released under memory
pressure.

| dataset     | statistic | phasing  | gensel  | selscan v3.1.0 | tidygensel |
|:------------|:----------|:---------|:--------|:---------------|:-----------|
| chr1        | iHH12     | phased   | 1.69 GB | 0.53 GB        | 1.09 GB    |
| chr1        | iHS       | phased   | 1.70 GB | 0.53 GB        | 1.22 GB    |
| chr1        | iHS       | unphased | 1.71 GB | 0.56 GB        | 1.50 GB    |
| chr1        | nSL       | phased   | 1.59 GB | 0.57 GB        | 1.21 GB    |
| chr1        | nSL       | unphased | 1.61 GB | 0.60 GB        | 1.41 GB    |
| chr10       | iHH12     | phased   | 1.12 GB | 0.35 GB        | 0.71 GB    |
| chr10       | iHS       | phased   | 1.12 GB | 0.35 GB        | 0.79 GB    |
| chr10       | iHS       | unphased | 1.14 GB | 0.37 GB        | 0.94 GB    |
| chr10       | nSL       | phased   | 1.06 GB | 0.38 GB        | 0.79 GB    |
| chr10       | nSL       | unphased | 1.07 GB | 0.40 GB        | 0.96 GB    |
| chr19       | iHH12     | phased   | 0.64 GB | 0.19 GB        | 0.35 GB    |
| chr19       | iHS       | phased   | 0.64 GB | 0.19 GB        | 0.39 GB    |
| chr19       | iHS       | unphased | 0.64 GB | 0.20 GB        | 0.46 GB    |
| chr19       | nSL       | phased   | 0.61 GB | 0.20 GB        | 0.39 GB    |
| chr19       | nSL       | unphased | 0.62 GB | 0.21 GB        | 0.46 GB    |
| chr6        | iHH12     | phased   | 1.70 GB | 0.54 GB        | 0.73 GB    |
| chr6        | iHS       | phased   | 1.71 GB | 0.54 GB        | 0.82 GB    |
| chr6        | iHS       | unphased | 1.73 GB | 0.56 GB        | 0.99 GB    |
| chr6        | nSL       | phased   | 1.65 GB | 0.56 GB        | 0.81 GB    |
| chr6        | nSL       | unphased | 1.65 GB | 0.58 GB        | 1.00 GB    |
| sim_neutral | iHH12     | phased   | 5.86 GB | 1.85 GB        | 0.78 GB    |
| sim_neutral | iHS       | phased   | 5.88 GB | 1.85 GB        | 0.87 GB    |
| sim_neutral | iHS       | unphased | 5.93 GB | 1.90 GB        | 1.07 GB    |
| sim_neutral | nSL       | phased   | 5.82 GB | 1.87 GB        | 0.87 GB    |
| sim_neutral | nSL       | unphased | 5.85 GB | 1.92 GB        | 1.05 GB    |
| sim_sweep   | iHH12     | phased   | 0.59 GB | 0.15 GB        | 0.24 GB    |
| sim_sweep   | iHS       | phased   | 0.59 GB | 0.15 GB        | 0.27 GB    |
| sim_sweep   | iHS       | unphased | 0.59 GB | 0.16 GB        | 0.31 GB    |
| sim_sweep   | nSL       | phased   | 0.58 GB | 0.16 GB        | 0.27 GB    |
| sim_sweep   | nSL       | unphased | 0.58 GB | 0.16 GB        | 0.30 GB    |
| xp_chr1     | XP-EHH    | phased   | 0.57 GB | 0.72 GB        | 0.43 GB    |
| xp_chr1     | XP-EHH    | unphased | 0.56 GB | 0.84 GB        | 0.42 GB    |
| xp_chr1     | XP-nSL    | phased   | 0.53 GB | 0.72 GB        | 0.42 GB    |
| xp_chr1     | XP-nSL    | unphased | 0.55 GB | 0.84 GB        | 0.42 GB    |

Peak allocated memory at eight threads. {.table}

Building the `gen_tibble` (once per dataset), with one and eight
threads:

| dataset | time, 1 thread(s) | time, 8 thread(s) | memory, 1 thread(s) | memory, 8 thread(s) |
|:---|:---|:---|:---|:---|
| chr1 | 47.1 s | 22.6 s | 1.51 GB | 1.51 GB |
| chr10 | 29.6 s | 14.0 s | 1.03 GB | 1.03 GB |
| chr19 | 16.3 s | 6.7 s | 0.47 GB | 0.50 GB |
| chr19_small | 2.0 s | 1.2 s | 0.19 GB | 0.19 GB |
| chr6 | 42.9 s | 17.2 s | 1.08 GB | 1.08 GB |
| scale_100k | 6.6 s | 2.3 s | 0.18 GB | 0.18 GB |
| scale_10k | 1.4 s | 1.0 s | 0.17 GB | 0.13 GB |
| scale_500k | 31.0 s | 8.7 s | 0.19 GB | 0.19 GB |
| scale_50k | 3.6 s | 1.6 s | 0.17 GB | 0.17 GB |
| sim_neutral | 58.8 s | 22.3 s | 1.05 GB | 1.06 GB |
| sim_sweep | 18.9 s | 6.4 s | 0.31 GB | 0.33 GB |
| xp_chr1 | 4.6 s | 3.9 s | 0.48 GB | 0.44 GB |
| xp_chr1_small | 1.6 s | 1.4 s | 0.21 GB | 0.21 GB |

## Agreement with selscan

tidygensel follows the rules of selscan v3.1.0, and reproduces its
results at every locus where EHH is defined
([`vignette("tidygensel")`](https://evolecolgroup.github.io/tidygensel/dev/articles/tidygensel.md)).
The table compares the outputs of every run: the number of loci each
program scored, and the fraction of the common loci at which the two
integrals and the score agree to the precision selscan prints, with and
without `--trunc-ok` (cores whose extension reaches the end of the
chromosome kept or dropped). With unphased data, selscan also scores
cores with fewer than two individuals homozygous for one of the alleles,
where EHH is undefined, which tidygensel does not score (verdict
`identical_subset`). The few scores that differ do so in the last
printed digit, where the score is the logarithm of a ratio close to one
(for example, 96 of the 1.3 million unphased XP-EHH scores on chromosome
1, the largest relative difference being $`6 \times 10^{-5}`$ on a score
of $`-5 \times 10^{-7}`$). gensel and tidygensel, which share their C++
code, gave identical results in 102 of the 102 comparisons (every
dataset, statistic and phasing, with 1 and 16 threads, in the first
run): the same scored loci, and every value equal to the 10 significant
digits gensel writes. The final versions, re-timed on 9 December, gave
outputs identical to those of the first run in 155 of the 155 outputs
compared (every analysis of the re-timed datasets, with 1, 4 and 8
threads).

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

## Why it is fast

selscan extends each core separately, so its cost grows with the length
of each extension, while tidygensel sweeps each chromosome once in each
direction and integrates each core’s curve from the match lengths of its
neighbouring haplotypes. The mean extension (in loci, per direction)
shows how far each core reaches, and so how much work selscan does that
a single sweep shares between cores:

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

To test this directly, we varied the maximum extension, and so the mean
extension $`\bar T`$, on one dataset at one thread: phased nSL on
`chr19_small` (10 to 1,000 loci, every tool) and phased iHS on
`sim_sweep` (50 kb to 5 Mb, tidygensel and gensel only, since selscan
takes hours per point there at one thread). The time per scored core of
an extension-based scan should grow linearly with $`\bar T`$, and that
of tidygensel far more slowly, only through the edges it keeps and the
bitsets it scans.

![](benchmark_files/figure-html/extension-experiment-1.png)

On `chr19_small`, as $`\bar T`$ rose 96-fold, the time per core of
selscan grew 134-fold, that of gensel 3.9-fold and that of tidygensel
3.1-fold: nSL has no EHH cutoff, so the share of edges that tidygensel
keeps grows with the maximum extension. On `sim_sweep`, a 47-fold rise
in $`\bar T`$ added 39% to the time per core of gensel and 25% to that
of tidygensel.

## Whole workflows

Selection scans of a whole sample usually run population by population.
We timed two such workflows from the VCF file of chromosome 19 (all
3,202 individuals), with eight threads: iHS and nSL in each of the 26
populations, and XP-EHH between each pair of the five continental
groups. selscan reads one population per VCF file, so its workflow first
writes one file per population or group (`bcftools +split`, one thread),
then runs selscan for each population or pair and statistic, and
`selscan norm` on each output. gensel scans all the populations of a
sample file in one run per statistic, and each pair in one run; it
standardises the scores itself. tidygensel imports the data once, with
the population and group of each individual, and scans the grouped
`gen_tibble` (one R process per statistic, and one for all the pairs).

| workflow | tool | runs | preparation | analyses | total | speed-up | scored loci | peak memory |
|:---|:---|---:|:---|:---|:---|:---|---:|:---|
| iHS and nSL, each of 26 populations | selscan v3.1.0 | 52 | 5.6 min | 3.5 min | 9.2 min | 1 x | 8,127,036 | 0.10 GB |
| iHS and nSL, each of 26 populations | gensel | 2 | none | 11.1 s | 11.1 s | 50 x | 8,127,036 | 2.25 GB |
| iHS and nSL, each of 26 populations | tidygensel | 2 | 6.8 s | 18.9 s | 25.6 s | 21 x | 8,127,036 | 7.99 GB |
| XP-EHH, each pair of 5 groups | selscan v3.1.0 | 10 | 2.9 min | 14.5 min | 17.4 min | 1 x | 8,453,535 | 0.93 GB |
| XP-EHH, each pair of 5 groups | gensel | 10 | none | 33.1 s | 33.1 s | 31 x | 8,453,535 | 1.78 GB |
| XP-EHH, each pair of 5 groups | tidygensel | 1 | 6.7 s | 18.0 s | 24.7 s | 42 x | 8,453,535 | 4.82 GB |

Workflows from the VCF file of chromosome 19, at eight threads (fastest
of two repeats; peak resident memory of the largest step). {.table
style="width:100%;"}

## Reproducing the benchmark

The scripts are in `paper/benchmark/` of the
[repository](https://github.com/EvolEcolGroup/tidygensel), with their
documentation in `paper/benchmark/plan.md`. `config.sh` sets the tools,
the datasets and the parameters; `make` downloads and filters the data,
builds the tools, runs them and writes the tables, and
`dev_notes/benchmark/run_desktop.sh` runs the whole benchmark
unattended; `dev_notes/benchmark/run_retime.sh` re-times gensel and
tidygensel (and the workflows, with `10_workflows.sh`). The summary
files this article reads are copied from
`dev_notes/benchmark/desktop_2026-12/`, `desktop_2026-12_retime2/`,
`desktop_2026-12_retime2s/` and `desktop_2026-12_retime3/`.

## References

Rahman A, Smith TQ, Szpiech ZA (2025) Fast and memory-efficient dynamic
programming approach for large-scale EHH-based selection scans.
Molecular Biology and Evolution 42(11): msaf275.

Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
program to perform EHH-based scans for positive selection. Molecular
Biology and Evolution 31: 2824-2827.
