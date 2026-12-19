# Changelog

## tidygensel (development version)

- the README’s speed section and the benchmark article give the times of
  tidygensel 0.1.4 and gensel 0.1.4, re-timed on 19 December 2026 (every
  output identical to the earlier runs), and add selscan v3.2.0, which
  has adopted the PBWT algorithm of tidygensel and gensel, next to
  selscan v3.1.0

## tidygensel 0.1.4

- no changes to the package: released in step with gensel 0.1.4, which
  fixes repeated runs on Windows (an existing output is now replaced)
  and is the first release of gensel with precompiled binaries for
  Linux, macOS and Windows

## tidygensel 0.1.3

- the haplotypes of a locus whose rarer allele is carried by at most a
  quarter of them are reordered with AVX2 instructions, moving blocks of
  haplotypes that do not carry it whole: iHS, nSL and XP-EHH run 3-13%
  faster on one thread (gensel on 1000 Genomes chromosomes 1 and 19 and
  simulated panels of 100,000-500,000 haplotypes), with identical
  results

- the C++ kernel, shared with the command line program gensel, also
  reads genotypes packed two bits per individual
  (`ehh::PackedGenotypeMatrix`, with masks for missing genotypes), which
  gensel stores in a quarter of the memory of one byte per genotype; the
  results are identical to those from bytes, and tidygensel’s own scans,
  which read the bytes of the `gen_tibble`, are unchanged

- faster EHH curves and allele counts, with identical results: the decay
  of EHH is found without a division per change point, the integrals and
  the merges of the haplotype blocks avoid hard-to-predict branches, and
  the allele counts keep their counters in registers. On 1000 Genomes
  data (chromosomes 1 and 19), XP-EHH with XP-nSL runs about 13% faster
  on one thread (8% on eight), unphased iHS 5-8% faster, and iHS with
  nSL and iHH12 about 4% faster

- a locus that splits the haplotypes exactly as the previous segregating
  locus (perfect LD, or complementary alleles) no longer reorders them,
  and as a core it reuses the EHH curves of the previous core, shifted:
  calls run 2-4% faster on 1000 Genomes chromosomes 1 and 19 (where 5-6%
  of the loci are such), and up to 13% on small groups, with identical
  results

- iHS and nSL guess where EHH decays at each core from the recent cores
  with a similar allele frequency, so that fewer EHH curves are built
  twice: iHS alone runs about 7% faster (1000 Genomes chromosome 19),
  with identical results

- [`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
  with iHH12 and iHS or nSL builds the EHH curves of the alleles and the
  EHH12 step function in one pass: such calls run about 6-9% faster on
  one thread (1000 Genomes chromosomes 1 and 19), with identical results

- the scans build their EHH curves with AVX2 instructions where the CPU
  has them (chosen at run time, with SSE2 or portable code otherwise),
  and with 16-bit indices for panels of up to 65,534 haplotypes: iHS and
  nSL, XP-EHH and XP-nSL, and iHH12 run about 15% faster on one thread,
  and 8-14% faster on several (1000 Genomes chromosomes 1 and 19), with
  identical results

## tidygensel 0.1.2

- new
  [`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
  computes several statistics (or one statistic with several sets of
  parameters) in one call, with statistics given by
  [`stat_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
  [`stat_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
  [`stat_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
  [`stat_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
  and
  [`stat_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md);
  statistics with the same loci share the pass over the genotypes; iHS
  and nSL, and XP-EHH and XP-nSL, also share their EHH curves, so that
  such a pair costs little more than its slower statistic

- Jia-Xu Han is an author of the package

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

- the README and the benchmark article report the timings of tidygensel
  0.1.1, which reads the VCF files with integer locus names

- faster scans of grouped `gen_tibble`s (identical results): the results
  of all the groups are written into the output in one step, in
  parallel, rather than built for each group and then bound in R. With
  the 26 populations of a human chromosome 19 (3,202 individuals, 1.4
  million loci, 36 million rows of results),
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)
  on 4 threads takes 6.7 s rather than 8.5 s, and unphased
  `loci_ihs(detailed = TRUE)` 6.3 s rather than 10.8 s (on a laptop)

- the README points to
  [gensel](https://github.com/EvolEcolGroup/gensel), the command line
  program that runs the same scans on VCF files

- the section Speed of the README leads with the total times of whole
  runs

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
