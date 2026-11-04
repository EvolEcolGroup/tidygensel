# The sweeps (2 directions x chromosomes x groups, or pairs of groups for
# XP) run in parallel. When there are fewer sweeps than twice the number of
# threads, each sweep is also split into chunks of loci processed in
# parallel, each starting from the exact PBWT state at its first locus: the
# results must not depend on the number of threads or chunks (the option
# tidygensel.min_chunk lowers the minimum chunk size, so that small
# chromosomes are split)

test_that("results do not depend on the number of threads and chunks", {
  # (without OpenMP, nothing runs in parallel and nothing is split, so that
  # the comparisons below would pass trivially)
  skip_if_not(tidygensel_has_openmp(), "tidygensel was built without OpenMP")
  # n_cores may not exceed getOption("bigstatsr.ncores.max") (by default the
  # number of cores of the machine), which is raised here so that the test
  # also runs on machines with fewer cores than the threads used below (e.g.
  # CI runners with 2 cores): oversubscribing threads does not change the
  # results
  old <- options(tidygensel.min_chunk = 7, bigstatsr.ncores.max = 5)
  on.exit(options(old), add = TRUE)
  H <- sim_haplotypes(60, 400, seed = 31)
  loci <- sim_loci(400, n_chrom = 2, seed = 32, big_gaps = 2)
  x <- sim_phased_gt(H, loci, pops = rep(c("a", "b"), each = 15))
  xg <- dplyr::group_by(x, population)
  xa <- dplyr::filter(x, population == "a")
  # Each task (chromosome x group, or chromosome for XP) has two sweeps.
  # With n_sweeps sweeps and n_cores threads, each sweep is split into
  # ceiling(4 n_cores / n_sweeps) chunks if n_sweeps < 2 n_cores, and is
  # not split otherwise (here every chromosome has more than 5 x 7 loci):
  # - xa (2 chromosomes) and the XP scans (2 chromosomes): 4 sweeps, split
  #   into 3, 4 and 5 chunks with 3, 4 and 5 threads;
  # - xg (2 groups x 2 chromosomes): 8 sweeps, not split with 3 and 4
  #   threads (the sweeps run in parallel), split into 3 chunks with 5
  scans <- list(
    function(n) loci_ihs(xa, n_cores = n, detailed = TRUE),
    function(n) loci_nsl(xa, n_cores = n, detailed = TRUE, trunc_ok = TRUE),
    function(n) loci_ihs(xa, n_cores = n, phased = FALSE, detailed = TRUE),
    function(n) loci_nsl(xg, n_cores = n, phased = FALSE),
    function(n) loci_xpehh(xg, "a", "b", n_cores = n),
    function(n) loci_xpnsl(xg, "a", "b", n_cores = n, phased = FALSE),
    function(n) loci_ihh12(xa, n_cores = n)
  )
  for (f in scans) {
    ref <- f(1)
    for (n in 3:5) expect_identical(f(n), ref)
  }
})
