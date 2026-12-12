# Changelog

## tidygensel (development version)

- new example data
  ([`example_phased_gt()`](https://evolecolgroup.github.io/tidygensel/dev/reference/example_phased_gt.md)):
  two populations of 50 individuals typed at 14,922 loci of a chromosome
  of 4 Mb, simulated with msprime, with a sweep in `pop1`. The scans now
  find the sweep, so the vignettes show what a sweep looks like, and the
  scores are standardised with the default 100 frequency bins (the 2,000
  loci of selscan’s example were too few: all standardised iHS scores
  were missing, and the plot of the vignette was empty)

- [`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/dev/reference/ehh_decay.md)
  returns the `chromosome` of each locus, as the scans do, so that
  [`tidypopgen::gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
  takes its output to find the original names of loci read with
  `names_as_int = TRUE`

## tidygensel 0.1.1

- [`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/dev/reference/ehh_decay.md)
  takes the integer name of a locus when the names of the loci are
  integers (a `gen_tibble` read with `names_as_int = TRUE`); it used to
  take any number as a row of the loci table, which is not the same
  locus once loci have been removed. The vignette shows how to read a
  phased VCF file with `names_as_int = TRUE`, and how to get the names
  of the loci of interest back with
  [`tidypopgen::gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)

## tidygensel 0.1.0

- faster scans of very large samples (identical results): with 500,000
  haplotypes the kernel is 1.6x faster on 1 or 4 threads, and about 5%
  faster with a few thousand. The edges of each EHH curve are picked
  four at a time (SSE2), and from 32,768 haplotypes the PBWT update
  reads the alleles from one bit each, so that they stay in the first
  level cache

- faster preparation of the scans on whole chromosomes (identical
  results): allele counts 2x faster (SSE2), and the loci, tasks and
  kernel outputs are handled in C++, so that R spends 2-3x less time in
  garbage collection

- faster scans (1.4-2x end to end with 4 threads, identical results): a
  cheaper EHH/PBWT kernel (branch-free curve building, SSE2 XP
  filtering, a shortcut for monomorphic loci, parallel sweeps without a
  serial PBWT pre-pass when `max_extend` bounds the lookback) and
  parallel allele counting from the backing file
  ([\#12](https://github.com/EvolEcolGroup/tidygensel/issues/12))

- new
  [`gt_add_genetic_dist()`](https://evolecolgroup.github.io/tidygensel/dev/reference/gt_add_genetic_dist.md)
  fills the genetic distances of a `gen_tibble` from a genetic map file
  (PLINK `.map` format, as read by selscan), read exactly as selscan and
  gensel read them
