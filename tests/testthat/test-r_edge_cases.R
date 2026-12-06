# Edge cases of the R layer (grouping, subsets, arguments)

test_that("standardise_by_freq handles small and constant bins", {
  # bins with a single score, or with a few equal scores (whose variance can
  # be a tiny negative number when computed as E[x^2] - E[x]^2), are below
  # min_n: they give NA without warnings
  freq <- c(0.05, rep(0.15, 2), rep(0.25, 3), rep(0.55, 30))
  set.seed(3)
  score <- c(0.3, 0.7, 0.7, -0.7, -0.7, -0.7, rnorm(30))
  expect_silent(std <- standardise_by_freq(score, freq, n_bins = 10))
  expect_identical(std[1:6], rep(NA_real_, 6))
  i <- 7:36
  expect_equal(std[i], (score[i] - mean(score[i])) / sd(score[i]))
  # a bin whose scores are all equal can not be standardised
  for (v in c(0.1, 0.3, 0.7, 2.3)) {
    for (n in c(3, 7, 20, 33)) {
      expect_silent(s <- standardise_by_freq(rep(v, n), min_n = 2))
      expect_identical(s, rep(NA_real_, n))
    }
  }
  # the variance is computed accurately for scores far from 0
  expect_equal(
    standardise_by_freq(1e6 + score[i]),
    standardise_by_freq(score[i]),
    tolerance = 1e-8
  )
  # the example data have bins with few scores
  x <- dplyr::group_by(example_phased_gt(), population)
  expect_no_warning(res <- loci_ihs(x))
  expect_false(any(is.nan(res$ihs_std)))
})

test_that("n_cores and n_bins should be whole numbers", {
  H <- sim_haplotypes(20, 50, seed = 13)
  loci <- sim_loci(50, seed = 14)
  x <- sim_phased_gt(H, loci, pops = rep(c("a", "b"), 5))
  xg <- dplyr::group_by(x, population)
  # these used to be truncated silently
  expect_error(loci_ihs(x, n_cores = 1.5), "n_cores")
  expect_error(loci_xpnsl(xg, n_cores = 1.5), "n_cores")
  expect_error(loci_nsl(x, n_bins = 2.5), "n_bins")
  expect_error(standardise_by_freq(1:5, (1:5) / 5, n_bins = 2.5), "n_bins")
  # a huge number of threads used to abort R (as.integer() gave NA)
  expect_error(loci_ihs(x, n_cores = 1e10), "n_cores")
  expect_error(loci_xpehh(xg, n_cores = 1e10), "n_cores")
  # two threads, also on machines with a single core (n_cores may not
  # exceed getOption("bigstatsr.ncores.max"), by default the number of
  # cores; oversubscribing threads does not change the results)
  old <- options(bigstatsr.ncores.max = 2)
  on.exit(options(old), add = TRUE)
  expect_s3_class(loci_ihs(x, n_cores = 2), "tbl_df")
  # the option is NA where parallel::detectCores() cannot count the cores:
  # no bound then (it used to fail with "missing value where TRUE/FALSE
  # needed")
  options(bigstatsr.ncores.max = NA_integer_)
  expect_s3_class(loci_ihs(x, n_cores = 2), "tbl_df")
  expect_error(loci_ihs(x, n_cores = 1e10), "n_cores")
})

test_that("groups without individuals are handled", {
  H <- sim_haplotypes(40, 80, seed = 15)
  loci <- sim_loci(80, seed = 16)
  pops <- factor(rep(c("b", "a"), c(8, 12)), levels = c("b", "a", "z"))
  x <- sim_phased_gt(H, loci, pops = pops)
  xg <- dplyr::group_by(x, population, .drop = FALSE)
  # XP statistics against an empty group used to return zero_ihh and edges
  expect_error(loci_xpehh(xg, "a", "z"), "group z has no individuals")
  expect_error(loci_xpnsl(xg, "z", "b"), "group z has no individuals")
  expect_identical(
    loci_xpehh(xg, "a", "b"),
    loci_xpehh(dplyr::group_by(x, population), "a", "b")
  )
  # iHS gives no score in an empty group
  ihs <- loci_ihs(xg)
  expect_true(all(ihs$status[ihs$group == "z"] == "not_core"))
  # ehh_decay used to fail with "subscript out of bounds"
  d <- ehh_decay(xg, locus = 30, window = 1e4)
  d_z <- d[d$group == "z", ]
  expect_identical(d_z$name, loci$name[30])
  expect_true(all(is.na(d_z[c("ehh1", "ehh0", "ehh")])))
  expect_identical(
    d[d$group != "z", ],
    ehh_decay(dplyr::group_by(x, population), locus = 30, window = 1e4)
  )
})

test_that("ehh_decay only needs complete data at the loci it uses", {
  H <- sim_haplotypes(40, 60, seed = 9)
  loci <- sim_loci(60, seed = 10)
  # locus 32 is rare (removed by the MAF filter) and has a missing genotype
  H[, 32] <- 0L
  H[1, 32] <- 1L
  H[5:6, 32] <- NA
  x <- sim_phased_gt(H, loci)
  # loci_ihs() ignores it, and so should ehh_decay() (it used to fail)
  expect_s3_class(loci_ihs(x), "tbl_df")
  d <- ehh_decay(x, locus = 30, window = 1e4)
  expect_false("l32" %in% d$name)
  expect_identical(
    d,
    ehh_decay(tidypopgen::select_loci(x, -32), locus = 30, window = 1e4)
  )
  # loci that are used must be complete
  expect_error(
    ehh_decay(x, locus = 30, window = 1e4, keep_low_freq = TRUE),
    "missing genotypes"
  )
})

test_that("ehh_decay finds the focal locus by name or whole index", {
  H <- sim_haplotypes(40, 60, seed = 9)
  loci <- sim_loci(60, seed = 10)
  x <- sim_phased_gt(H, loci)
  d <- ehh_decay(x, locus = "l20", window = 1e4)
  expect_identical(ehh_decay(x, locus = 20, window = 1e4), d)
  expect_identical(ehh_decay(x, locus = 20L, window = 1e4), d)
  # a factor used to be taken as the index of its level (here l1)
  expect_identical(ehh_decay(x, locus = factor("l20"), window = 1e4), d)
  # indices that are not whole numbers used to be truncated
  expect_error(ehh_decay(x, locus = 20.5, window = 1e4), "not found")
  expect_error(ehh_decay(x, locus = TRUE, window = 1e4), "not found")
  expect_error(ehh_decay(x, locus = 1e10, window = 1e4), "not found")
  expect_error(ehh_decay(x, locus = NA, window = 1e4), "not found")
})

test_that("grouped input always gives a group column", {
  H <- sim_haplotypes(20, 50, seed = 17)
  loci <- sim_loci(50, seed = 18)
  x <- sim_phased_gt(H, loci)
  # a single group whose key is NA used to be taken as ungrouped input
  x$population <- NA_character_
  xg <- dplyr::group_by(x, population)
  ihs <- loci_ihs(xg)
  expect_identical(names(ihs)[1], "group")
  expect_true(all(is.na(ihs$group)))
  expect_identical(ihs[-1], loci_ihs(x))
  d <- ehh_decay(xg, locus = 25, window = 1e4)
  expect_identical(d[-1], ehh_decay(x, locus = 25, window = 1e4))
  # and ungrouped input has no group column
  expect_false("group" %in% names(loci_nsl(x)))
})

test_that("show_haplotypes works with empty selections", {
  H <- sim_haplotypes(20, 30, seed = 5)
  loci <- sim_loci(30, seed = 6)
  x <- sim_phased_gt(H, loci)
  # an empty selection of individuals used to fail when setting rownames
  h0 <- show_haplotypes(x, indiv_indices = integer(0))
  expect_identical(dim(h0), c(0L, 30L))
  expect_identical(colnames(h0), loci$name)
  h1 <- show_haplotypes(x, indiv_indices = 3:2, loci_indices = integer(0))
  expect_identical(dim(h1), c(4L, 0L))
  expect_identical(rownames(h1), c("ind3_1", "ind3_2", "ind2_1", "ind2_2"))
})

test_that("a chromosome without a genetic map is an error", {
  H <- sim_haplotypes(20, 60, seed = 15)
  loci <- sim_loci(60, n_chrom = 2, seed = 16)
  loci$genetic_dist[loci$chromosome == 2] <- 0
  x <- sim_phased_gt(H, loci)
  # this used to give zero_ihh at every core of chromosome 2
  expect_error(loci_ihs(x), "chromosome\\(s\\) 2 have no genetic map")
  xg <- dplyr::group_by(sim_phased_gt(H, loci, pops = rep(c("a", "b"), 5)),
    population)
  expect_error(loci_xpehh(xg), "have no genetic map")
  expect_s3_class(loci_ihs(x, map = "physical"), "tbl_df")
})

test_that("maf must be below 0.5", {
  H <- sim_haplotypes(20, 40, seed = 17)
  x <- sim_phased_gt(H, sim_loci(40, seed = 18))
  # maf = 0.5 used to silently drop every locus
  expect_error(loci_ihs(x, maf = 0.5), "maf")
  expect_error(loci_nsl(x, maf = 0.5), "maf")
  expect_error(ehh_decay(x, locus = 20, maf = 0.5), "maf")
  expect_s3_class(loci_ihs(x, maf = 0.49), "tbl_df")
})

test_that("allele counts are right with a single locus or group", {
  H <- matrix(c(
    1, 0, 1, 0, 0, 0, 1, 0,
    1, 1, 1, 0, 1, 0, 0, 1,
    0, 0, 0, 1, 0, 0, 0, 0
  ), ncol = 1)
  loci <- sim_loci(1, seed = 20)
  pops <- rep(c("a", "b", "c"), each = 4)
  x <- sim_phased_gt(H, loci, pops = pops)
  xg <- dplyr::group_by(x, population)
  # with a single locus, loci_alt_freq() returns vectors, which used to be
  # turned into a matrix of the wrong shape
  res <- loci_ihs(xg, maf = 0, keep_low_freq = TRUE)
  expect_equal(res$freq, c(mean(H[1:8]), mean(H[9:16]), mean(H[17:24])))
  expect_s3_class(loci_xpehh(xg, "a", "b"), "tbl_df")
  # a single group
  x1 <- dplyr::group_by(dplyr::filter(x, population == "a"), population)
  expect_equal(loci_ihs(x1, maf = 0)$freq, mean(H[1:8, 1]))
})

test_that("unphased XP cores must have more than one genotype", {
  H <- sim_haplotypes(40, 60, seed = 21)
  # locus 30: every individual is heterozygous
  H[, 30] <- rep(c(0L, 1L), 20)
  loci <- sim_loci(60, seed = 22)
  xg <- dplyr::group_by(
    sim_phased_gt(H, loci, pops = rep(c("a", "b"), each = 10)),
    population
  )
  res <- loci_xpehh(xg, "a", "b", phased = FALSE)
  expect_identical(as.character(res$status[30]), "not_core")
  # but it is a core for phased data (both alleles in the pooled sample)
  expect_false(loci_xpehh(xg, "a", "b")$status[30] == "not_core")
})

test_that("loci with a minor allele frequency equal to maf are kept", {
  H <- sim_haplotypes(40, 80, seed = 23)
  # locus 40: exactly 2 of 40 haplotypes carry the minor allele (MAF 0.05)
  H[, 40] <- 0L
  H[c(5, 17), 40] <- 1L
  x <- sim_phased_gt(H, sim_loci(80, seed = 24))
  res <- loci_ihs(x, maf = 0.05)
  # it used to be removed (selscan v2's prefilter removed MAF <= maf), but
  # selscan v3 and its manual only remove MAF < maf
  expect_false(res$status[40] == "not_core")
  expect_true(res$status[40] %in% c("ok", "edge", "gap"))
  expect_identical(as.character(loci_ihs(x, maf = 0.051)$status[40]), "not_core")
})

test_that("map = \"physical\" uses positions in Mb, as selscan's --pmap", {
  H <- sim_haplotypes(40, 120, seed = 25)
  loci <- sim_loci(120, seed = 26)
  x <- sim_phased_gt(H, loci)
  loci_mb <- loci
  loci_mb$genetic_dist <- loci$position / 1e6
  x_mb <- sim_phased_gt(H, loci_mb)
  # the integrals used to be in bp (1e6 times selscan's)
  expect_equal(loci_ihs(x, map = "physical")$ihh1, loci_ihs(x_mb)$ihh1)
})

test_that("XP populations can be groups whose key is NA or \"\"", {
  H <- sim_haplotypes(60, 80, seed = 29)
  loci <- sim_loci(80, seed = 30)
  xp_groups <- function(pops, H) {
    dplyr::group_by(sim_phased_gt(H, loci, pops = pops), population)
  }
  # the same individuals, with ordinary keys
  xg_z <- xp_groups(rep(c("a", "z", "b"), each = 10), H)
  # two populations can be selected when another group is NA
  xg_na <- xp_groups(rep(c("a", NA, "b"), each = 10), H)
  expect_identical(loci_xpehh(xg_na, "a", "b"), loci_xpehh(xg_z, "a", "b"))
  # NA selects the group whose key is NA (this used to fail with "missing
  # value where TRUE/FALSE needed")
  res <- loci_xpnsl(xg_na, NA, "b")
  expect_identical(attr(res, "pop_a"), NA_character_)
  ref <- loci_xpnsl(xg_z, "z", "b")
  attr(ref, "pop_a") <- NA_character_
  expect_identical(res, ref)
  # and is used by default if one of two groups is NA (sorted last)
  res <- loci_xpehh(xp_groups(rep(c(NA, "b"), each = 10), H[21:60, ]))
  expect_identical(attr(res, "pop_b"), NA_character_)
  ref <- loci_xpehh(xg_z, "b", "z")
  attr(ref, "pop_b") <- NA_character_
  expect_identical(res, ref)
  # a group whose key is "" could not be selected ("has no individuals")
  xg_e <- xp_groups(rep(c("a", "", "b"), each = 10), H)
  res <- loci_xpehh(xg_e, "b", "")
  ref <- loci_xpehh(xg_z, "b", "z")
  attr(ref, "pop_b") <- ""
  expect_identical(res, ref)
  expect_error(loci_xpehh(xg_na, NA, NA), "should be different groups")
  expect_error(loci_xpehh(xg_z, NA, "b"), "should be groups of `.x`")
  expect_error(loci_xpehh(xg_z, "", "b"), "should be groups of `.x`")
})

test_that("grouped scans are the outputs of the groups bound together", {
  # the outputs of the groups are bound one column at a time (to limit the
  # peak memory with many groups), which must give what binding the output
  # of each group with dplyr::bind_rows() gave
  H <- sim_haplotypes(84, 160, seed = 31)
  loci <- sim_loci(160, n_chrom = 2, seed = 32)
  pops <- rep(c("f", "b", NA, "", "d", "a"), each = 7)
  x <- sim_phased_gt(H, loci, pops = pops)
  xg <- dplyr::group_by(x, population)
  keys <- as.character(dplyr::group_keys(xg)$population)
  scans <- list(
    function(x) loci_ihs(x, detailed = TRUE, n_bins = 5),
    function(x) loci_nsl(x, phased = FALSE, keep_low_freq = TRUE),
    function(x) loci_ihh12(x, trunc_ok = TRUE)
  )
  for (f in scans) {
    ref <- dplyr::bind_rows(lapply(keys, function(g) {
      tibble::add_column(f(x[x$population %in% g, ]), group = g, .before = 1)
    }))
    expect_identical(f(xg), ref)
  }
  # XP scans only count the alleles of the two populations (with more than
  # two groups): the same as with only their individuals
  x2 <- dplyr::group_by(x[x$population %in% c("d", NA), ], population)
  expect_identical(loci_xpnsl(xg, "d", NA), loci_xpnsl(x2, "d", NA))
  expect_identical(
    loci_xpehh(xg, NA, "d", phased = FALSE),
    loci_xpehh(x2, NA, "d", phased = FALSE)
  )
})
