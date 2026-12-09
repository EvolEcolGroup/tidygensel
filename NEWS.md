# tidygensel (development version)

* faster preparation of the scans on whole chromosomes (identical results):
  allele counts 2x faster (SSE2), and the loci, tasks and kernel outputs
  are handled in C++, so that R spends 2-3x less time in garbage
  collection

* faster scans (1.4-2x end to end with 4 threads, identical results): a
  cheaper EHH/PBWT kernel (branch-free curve building, SSE2 XP filtering,
  a shortcut for monomorphic loci, parallel sweeps without a serial PBWT
  pre-pass when `max_extend` bounds the lookback) and parallel allele
  counting from the backing file (#12)

* new `gt_add_genetic_dist()` fills the genetic distances of a `gen_tibble`
  from a genetic map file (PLINK `.map` format, as read by selscan), read
  exactly as selscan and gensel read them
