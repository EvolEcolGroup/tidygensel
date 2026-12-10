# The output of a grouped scan is the output of each group, one after the
# other (the columns of all the groups are filled in one step, in C++:
# .collect_groups())

test_that("grouped scans give the scans of each group, in order", {
  # (n_cores may not exceed getOption("bigstatsr.ncores.max"), by default
  # the number of cores of the machine: raised so that the test also runs
  # on machines with fewer cores, as in test-parallel.R)
  old <- options(bigstatsr.ncores.max = 4)
  on.exit(options(old), add = TRUE)
  H <- sim_haplotypes(120, 300, seed = 211)
  loci <- sim_loci(300, n_chrom = 3, seed = 212)
  # three groups of different sizes, with rows that are not contiguous
  pops <- rep(c("b", "a", "c", "a", "b"), times = c(10, 14, 12, 10, 14))
  x <- sim_phased_gt(H, loci, pops = pops)
  xg <- dplyr::group_by(x, population)
  groups <- dplyr::group_keys(xg)$population
  scans <- list(
    function(x, n) loci_ihs(x, n_cores = n, n_bins = 5),
    function(x, n) loci_ihs(x, n_cores = n, phased = FALSE, detailed = TRUE),
    function(x, n) loci_nsl(x, n_cores = n, n_bins = 5, detailed = TRUE),
    function(x, n) loci_nsl(x, n_cores = n, phased = FALSE),
    function(x, n) loci_ihh12(x, n_cores = n)
  )
  for (scan in scans) {
    res <- scan(xg, 1)
    expect_s3_class(res, "tbl_df")
    expect_identical(res$group, rep(groups, each = nrow(loci)))
    for (g in groups) {
      one <- scan(x[x$population == g, ], 1)
      part <- res[res$group == g, names(res) != "group"]
      expect_identical(part, one)
    }
    # the groups are filled in parallel
    expect_identical(scan(xg, 2), res)
    expect_identical(scan(xg, 4), res)
  }
})

test_that("grouped scans repeat the columns of the loci of any type", {
  old <- options(bigstatsr.ncores.max = 4)
  on.exit(options(old), add = TRUE)
  H <- sim_haplotypes(60, 90, seed = 213)
  loci <- sim_loci(90, n_chrom = 2, seed = 214)
  pops <- rep(c("a", "b"), each = 15)
  ref <- loci_nsl(dplyr::group_by(sim_phased_gt(H, loci, pops = pops),
    population))
  variants <- list(
    # integer names (names_as_int = TRUE) and integer chromosomes
    function(l) {
      l$name <- seq_len(nrow(l)) + 100L
      l$chromosome <- as.integer(l$chromosome)
      l
    },
    # character chromosomes
    function(l) {
      l$chromosome <- as.character(l$chromosome)
      l
    },
    # factor chromosomes
    function(l) {
      l$chromosome <- factor(l$chromosome)
      l
    }
  )
  for (v in variants) {
    loci_v <- v(loci)
    x <- sim_phased_gt(H, loci_v, pops = pops)
    res <- loci_nsl(dplyr::group_by(x, population), n_cores = 2)
    shown <- tidypopgen::show_loci(x)
    for (col in c("name", "chromosome", "position")) {
      expect_identical(res[[col]], rep(shown[[col]], times = 2))
    }
    expect_identical(res$nsl, ref$nsl)
    expect_identical(res$status, ref$status)
  }
})

test_that(".rep_times() repeats vectors as vctrs::vec_rep()", {
  xs <- list(
    1:5, c(1.5, NA, 3), c("a", NA, "c"), c(TRUE, NA),
    factor(c("u", "v", "u"), levels = c("v", "u", "w")),
    ordered(c("u", "v")), as.Date("2026-12-09") + 0:2,
    integer(0), character(0)
  )
  for (x in xs) {
    for (times in c(0L, 1L, 3L)) {
      for (n_cores in c(1, 2)) {
        expect_identical(
          .rep_times(x, times, n_cores),
          vctrs::vec_rep(x, times = times)
        )
      }
    }
  }
})
