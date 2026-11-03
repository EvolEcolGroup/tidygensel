test_that("iHH12 matches the reference implementation", {
  H <- sim_haplotypes(40, 250, seed = 71)
  loci <- sim_loci(250, big_gaps = 2, seed = 72)
  x <- sim_phased_gt(H, loci)
  grid <- list(
    list(), list(keep_low_freq = TRUE), list(trunc_ok = TRUE),
    list(maf = 0.2, cutoff = 0.2), list(gap_scale = 1000, max_gap = 50000),
    list(max_extend = 20000), list(max_extend = 0, trunc_ok = TRUE)
  )
  for (args in grid) {
    res <- do.call(loci_ihh12, c(list(x), args))
    ref <- do.call(ref_ihh12, c(list(H, loci$position, loci$genetic_dist), args))
    expect_identical(res$status, ref$status)
    ok <- res$status == "ok"
    expect_equal(res$ihh12[ok], ref$ihh12[ok], tolerance = 1e-10)
  }
  # grouped and several chromosomes
  loci3 <- sim_loci(250, n_chrom = 2, seed = 73)
  x3 <- sim_phased_gt(H, loci3, pops = rep(c("a", "b"), each = 10))
  res3 <- loci_ihh12(dplyr::group_by(x3, population), n_cores = 2)
  for (g in c("a", "b")) {
    hg <- if (g == "a") H[1:20, ] else H[21:40, ]
    rg <- res3[res3$group == g, ]
    for (chr in 1:2) {
      i <- which(loci3$chromosome == chr)
      ref <- ref_ihh12(hg[, i], loci3$position[i], loci3$genetic_dist[i])
      expect_identical(rg$status[i], ref$status)
      ok <- ref$status == "ok"
      expect_equal(rg$ihh12[i][ok], ref$ihh12[ok], tolerance = 1e-10)
    }
  }
})

test_that("iHH12 requires phased data", {
  G <- matrix(c(0, 1, 2, 1, 0, 2), nrow = 2)
  xu <- tidypopgen::gen_tibble(G,
    indiv_meta = data.frame(id = c("a", "b")),
    loci = sim_loci(3), quiet = TRUE
  )
  expect_error(loci_ihh12(xu), "phased")
})
