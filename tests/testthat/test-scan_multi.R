# loci_ehh_stats() computes several statistics in one call: the statistics
# that use the same haplotypes and loci share the decoding and the PBWT of
# each sweep (ehh::run_scan() with several ScanParams), and each element of
# the result must be identical to the separate call of its function

test_that("each statistic is identical to its own scan", {
  old <- options(tidygensel.min_chunk = 7, bigstatsr.ncores.max = 4)
  on.exit(options(old), add = TRUE)
  haps <- sim_haplotypes(60, 400, seed = 41)
  loci <- sim_loci(400, n_chrom = 2, seed = 42, big_gaps = 2)
  x <- sim_phased_gt(haps, loci, pops = rep(c("a", "b"), each = 15))
  xg <- dplyr::group_by(x, population)
  xa <- dplyr::filter(x, population == "a")
  for (n in c(1, 3)) {
    # phased, grouped: iHS, nSL and iHH12 in one pass; iHS with another
    # cutoff in the same pass; iHS with another maf, and iHH12 with the
    # physical map, in passes of their own
    res <- loci_ehh_stats(xg,
      ihs = stat_ihs(detailed = TRUE), nsl = stat_nsl(trunc_ok = TRUE),
      ihh12 = stat_ihh12(), ihs_c = stat_ihs(cutoff = 0.1, alt = TRUE),
      ihs_m = stat_ihs(maf = 0.1), ihh12_p = stat_ihh12(map = "physical"),
      n_cores = n
    )
    expect_identical(names(res),
      c("ihs", "nsl", "ihh12", "ihs_c", "ihs_m", "ihh12_p")
    )
    expect_identical(res$ihs, loci_ihs(xg, detailed = TRUE, n_cores = n))
    expect_identical(res$nsl, loci_nsl(xg, trunc_ok = TRUE, n_cores = n))
    expect_identical(res$ihh12, loci_ihh12(xg, n_cores = n))
    expect_identical(
      res$ihs_c,
      loci_ihs(xg, cutoff = 0.1, alt = TRUE, n_cores = n)
    )
    expect_identical(res$ihs_m, loci_ihs(xg, maf = 0.1, n_cores = n))
    expect_identical(res$ihh12_p, loci_ihh12(xg, map = "physical"))
    # unphased, with the maf and keep_low_freq of the call
    res <- loci_ehh_stats(xa,
      ihs = stat_ihs(), nsl = stat_nsl(max_extend = 50),
      maf = 0.1, keep_low_freq = TRUE, phased = FALSE, n_cores = n
    )
    expect_identical(res$ihs, loci_ihs(xa,
      maf = 0.1, keep_low_freq = TRUE, phased = FALSE, n_cores = n
    ))
    expect_identical(res$nsl, loci_nsl(xa,
      maf = 0.1, keep_low_freq = TRUE, max_extend = 50, phased = FALSE,
      n_cores = n
    ))
    # XP-EHH and XP-nSL in one pass, XP-EHH with the physical map in another
    res <- loci_ehh_stats(xg,
      xpehh = stat_xpehh(), xpnsl = stat_xpnsl(alt = TRUE),
      xp_p = stat_xpehh(map = "physical", cutoff = 0.1),
      pop_a = "b", pop_b = "a", n_cores = n
    )
    expect_identical(res$xpehh, loci_xpehh(xg, "b", "a", n_cores = n))
    expect_identical(
      res$xpnsl,
      loci_xpnsl(xg, "b", "a", alt = TRUE, n_cores = n)
    )
    expect_identical(res$xp_p, loci_xpehh(xg, "b", "a",
      map = "physical", cutoff = 0.1, n_cores = n
    ))
  }
})

test_that("statistics that share the curves of a core keep their results", {
  # the scorers of one kind share the EHH curves of a core (CurveCache,
  # XpCurveCache), each reading them up to its own cap: the results must not
  # depend on which statistic built the curves, i.e. on the cutoffs, the
  # extensions, alt and the order of the statistics
  old <- options(tidygensel.min_chunk = 7, bigstatsr.ncores.max = 4)
  on.exit(options(old), add = TRUE)
  haps <- sim_haplotypes(60, 400, seed = 43)
  loci <- sim_loci(400, n_chrom = 1, seed = 44, big_gaps = 2)
  x <- sim_phased_gt(haps, loci, pops = rep(c("a", "b"), each = 15))
  xg <- dplyr::group_by(x, population)
  for (phased in c(TRUE, FALSE)) {
    res <- loci_ehh_stats(xg,
      ihs = stat_ihs(alt = TRUE), nsl = stat_nsl(max_extend = 20),
      ihs_c = stat_ihs(cutoff = 0.01, max_extend = 5e4, trunc_ok = TRUE),
      nsl_a = stat_nsl(alt = TRUE, max_extend = 200),
      phased = phased, n_cores = 2
    )
    expect_identical(res$ihs, loci_ihs(xg, alt = TRUE, phased = phased))
    expect_identical(
      res$nsl,
      loci_nsl(xg, max_extend = 20, phased = phased)
    )
    expect_identical(res$ihs_c, loci_ihs(xg,
      cutoff = 0.01, max_extend = 5e4, trunc_ok = TRUE, phased = phased
    ))
    expect_identical(
      res$nsl_a,
      loci_nsl(xg, alt = TRUE, max_extend = 200, phased = phased)
    )
    res <- loci_ehh_stats(xg,
      xpnsl = stat_xpnsl(max_extend = 20), xpehh = stat_xpehh(alt = TRUE),
      xpehh_c = stat_xpehh(cutoff = 0.2, trunc_ok = TRUE),
      pop_a = "a", pop_b = "b", phased = phased, n_cores = 2
    )
    expect_identical(
      res$xpnsl,
      loci_xpnsl(xg, "a", "b", max_extend = 20, phased = phased)
    )
    expect_identical(
      res$xpehh,
      loci_xpehh(xg, "a", "b", alt = TRUE, phased = phased)
    )
    expect_identical(res$xpehh_c, loci_xpehh(xg, "a", "b",
      cutoff = 0.2, trunc_ok = TRUE, phased = phased
    ))
  }
})

test_that("iHH12 keeps its results when it shares a pass with iHS and nSL", {
  # iHH12 may share the curves of a core with iHS and nSL, and several iHH12
  # statistics may share a pass: each must read the curves only up to its
  # own cap (max_extend), whichever statistic built them, and in whatever
  # order the statistics are given; with groups of 100 haplotypes, a core
  # has enough distinct edges for the long and the short builds of a curve
  old <- options(tidygensel.min_chunk = 7, bigstatsr.ncores.max = 4)
  on.exit(options(old), add = TRUE)
  haps <- sim_haplotypes(200, 300, seed = 45)
  loci <- sim_loci(300, n_chrom = 1, seed = 46, big_gaps = 2)
  x <- sim_phased_gt(haps, loci, pops = rep(c("a", "b"), each = 50))
  xg <- dplyr::group_by(x, population)
  for (n in c(1, 3)) {
    res <- loci_ehh_stats(xg,
      ihs = stat_ihs(max_extend = 2e4), ihh12 = stat_ihh12(),
      ihh12_c = stat_ihh12(cutoff = 0.1, max_extend = 2e4, trunc_ok = TRUE),
      nsl = stat_nsl(max_extend = 10, alt = TRUE),
      n_cores = n
    )
    expect_identical(res$ihs, loci_ihs(xg, max_extend = 2e4))
    expect_identical(res$ihh12, loci_ihh12(xg))
    expect_identical(res$ihh12_c, loci_ihh12(xg,
      cutoff = 0.1, max_extend = 2e4, trunc_ok = TRUE
    ))
    expect_identical(res$nsl, loci_nsl(xg, max_extend = 10, alt = TRUE))
    # iHH12 with the longest extension, given first
    res <- loci_ehh_stats(xg,
      ihh12 = stat_ihh12(max_extend = 5e5, cutoff = 0.01),
      ihs = stat_ihs(cutoff = 0.2), nsl = stat_nsl(), n_cores = n
    )
    expect_identical(res$ihh12, loci_ihh12(xg, max_extend = 5e5, cutoff = 0.01))
    expect_identical(res$ihs, loci_ihs(xg, cutoff = 0.2))
    expect_identical(res$nsl, loci_nsl(xg))
    # nSL (cutoff 0, so built first) reaching only 3 loci: the curves it
    # builds end before the decay of iHS, which must then extend them
    res <- loci_ehh_stats(xg,
      nsl = stat_nsl(max_extend = 3), ihs = stat_ihs(),
      ihs_c = stat_ihs(cutoff = 0.01, trunc_ok = TRUE), n_cores = n
    )
    expect_identical(res$nsl, loci_nsl(xg, max_extend = 3))
    expect_identical(res$ihs, loci_ihs(xg))
    expect_identical(res$ihs_c, loci_ihs(xg, cutoff = 0.01, trunc_ok = TRUE))
  }
})

test_that("iHS keeps its results when nSL builds the curves first", {
  # nSL (cutoff 0) builds the curves of a core before iHS: with long
  # haplotypes (rare recombination and mutation), a curve built for nSL can
  # end before the decay of iHS, and iHS must then extend it rather than
  # take the end of the curve for the end of its extension
  haps <- sim_haplotypes(100, 3000, switch_rate = 0.02, mut_rate = 0.002,
    seed = 7
  )
  x <- sim_phased_gt(haps, sim_loci(3000, seed = 8))
  res <- loci_ehh_stats(x, ihs = stat_ihs(), nsl = stat_nsl())
  expect_identical(res$ihs, loci_ihs(x))
  expect_identical(res$nsl, loci_nsl(x))
})

test_that("statistics are grouped into passes by their loci and map", {
  sets <- .sweep_sets(
    list(
      stat_nsl(), stat_ihs(), stat_ihh12(map = "physical"), stat_ihs(),
      stat_nsl(), stat_ihh12()
    ),
    key = c("a", "a", "a", "b", "b", "a")
  )
  # iHS (genetic) and iHH12 (genetic) share a pass, which the first nSL of
  # the same key joins; iHH12 with the physical map has its own; the
  # second key has one pass for iHS and nSL
  expect_identical(sets$set, c(1L, 1L, 2L, 3L, 3L, 1L))
  expect_identical(sets$map, c("genetic", "physical", "genetic"))
  # nSL alone uses no map
  sets <- .sweep_sets(list(stat_nsl(), stat_nsl(alt = TRUE)), key = c("a", "a"))
  expect_identical(sets$set, c(1L, 1L))
  expect_identical(sets$map, NA_character_)
})

test_that("loci_ehh_stats() checks its arguments", {
  x <- example_phased_gt()
  xg <- dplyr::group_by(x, population)
  expect_error(loci_ehh_stats(x), "at least one statistic")
  expect_error(loci_ehh_stats(x, stat_ihs()), "unique name")
  expect_error(
    loci_ehh_stats(x, ihs = stat_ihs(), ihs = stat_nsl()),
    "unique name"
  )
  expect_error(loci_ehh_stats(x, ihs = list()), "`ihs` is not a statistic")
  expect_error(
    loci_ehh_stats(xg, ihs = stat_ihs(), xp = stat_xpehh()),
    "make one call for each"
  )
  expect_error(
    loci_ehh_stats(x, ihh12 = stat_ihh12(), phased = FALSE),
    "only defined for phased data"
  )
  expect_error(
    loci_ehh_stats(x, ihs = stat_ihs(), pop_a = "pop1"),
    "only used by XP"
  )
  expect_error(
    loci_ehh_stats(x, xp = stat_xpehh()),
    "grouped by population"
  )
  expect_error(loci_ehh_stats(x, ihs = stat_ihs(), maf = 0.7), "maf")
  expect_error(stat_ihs(cutoff = 2), "cutoff")
  expect_error(stat_nsl(maf = -1), "maf")
  expect_error(stat_xpnsl(gap_scale = 0), "gap_scale")
  expect_output(print(stat_ihs()), "maf +\\(from the call\\)")
})

test_that("the scalar, SSE2 and AVX2 paths of the kernel agree", {
  # the kernel picks its vector paths at run time (AVX2 where the CPU has
  # it, else SSE2 on x86-64, else portable code), and its curve builders
  # use 16-bit indices up to 65,534 kept edges: every path must give the
  # same results, so each is forced in turn (paths the CPU lacks fall back
  # to the best it has) and compared with the default
  on.exit(ehh_simd_level_cpp(-1L, FALSE), add = TRUE)
  haps <- sim_haplotypes(120, 400, seed = 61)
  loci <- sim_loci(400, n_chrom = 1, seed = 62, big_gaps = 2)
  xg <- dplyr::group_by(
    sim_phased_gt(haps, loci, pops = rep(c("a", "b"), each = 30)),
    population
  )
  run_all <- function() {
    list(
      single = loci_ehh_stats(xg,
        ihs = stat_ihs(), nsl = stat_nsl(alt = TRUE), ihh12 = stat_ihh12()
      ),
      unphased = loci_ehh_stats(xg,
        ihs = stat_ihs(), nsl = stat_nsl(), phased = FALSE
      ),
      xp = loci_ehh_stats(xg,
        xpehh = stat_xpehh(), xpnsl = stat_xpnsl(), pop_a = "a", pop_b = "b"
      )
    )
  }
  ref <- run_all()
  for (level in 0:2) {
    for (idx32 in c(FALSE, TRUE)) {
      used <- ehh_simd_level_cpp(level, idx32)
      expect_lte(used, level)
      expect_identical(run_all(), ref, info = paste(level, idx32))
    }
  }
  # the same scans on the genotypes packed two bits per individual (the
  # kernel's packed input, which gensel uses), on every path
  old <- options(tidygensel.packed_input = TRUE)
  on.exit(options(old), add = TRUE)
  for (level in 0:2) {
    ehh_simd_level_cpp(level, FALSE)
    expect_identical(run_all(), ref, info = paste("packed", level))
  }
})
