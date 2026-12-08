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
    expect_identical(as.character(res$status), ref$status)
    ok <- res$status == "ok"
    expect_equal(res$ihh12[ok], ref$ihh12[ok], tolerance = 1e-10)
  }
  # grouped and several chromosomes
  loci3 <- sim_loci(250, n_chrom = 2, seed = 73)
  x3 <- sim_phased_gt(H, loci3, pops = rep(c("a", "b"), each = 10))
  # two threads, also on machines with a single core (n_cores may not
  # exceed getOption("bigstatsr.ncores.max"), by default the number of
  # cores; oversubscribing threads does not change the results)
  old <- options(bigstatsr.ncores.max = 2)
  on.exit(options(old), add = TRUE)
  res3 <- loci_ihh12(dplyr::group_by(x3, population), n_cores = 2)
  for (g in c("a", "b")) {
    hg <- if (g == "a") H[1:20, ] else H[21:40, ]
    rg <- res3[res3$group == g, ]
    for (chr in 1:2) {
      i <- which(loci3$chromosome == chr)
      ref <- ref_ihh12(hg[, i], loci3$position[i], loci3$genetic_dist[i])
      expect_identical(as.character(rg$status[i]), ref$status)
      ok <- ref$status == "ok"
      expect_equal(rg$ihh12[i][ok], ref$ihh12[ok], tolerance = 1e-10)
    }
  }
})

# compare loci_ihh12() with the reference on haplotypes H of one chromosome
# with loci 1 kb apart
expect_ihh12_matches_ref <- function(H, grid) {
  n_loci <- ncol(H)
  pos <- seq(1000, by = 1000, length.out = n_loci)
  loci <- data.frame(
    name = paste0("l", seq_len(n_loci)), chromosome = 1,
    position = as.integer(pos), genetic_dist = pos / 1e6,
    allele_ref = "A", allele_alt = "T"
  )
  x <- sim_phased_gt(H, loci)
  for (args in grid) {
    res <- do.call(loci_ihh12, c(list(x), args))
    ref <- do.call(ref_ihh12, c(list(H, pos, loci$genetic_dist), args))
    expect_identical(as.character(res$status), ref$status)
    ok <- res$status == "ok"
    expect_gt(sum(ok), 20)
    expect_equal(res$ihh12[ok], ref$ihh12[ok], tolerance = 1e-10)
  }
}

# the haplotypes get distinct alleles at the first and last n loci (the
# binary digits of their index), so that EHH decays at both ends
distinct_ends <- function(H, n) {
  code <- outer(seq_len(nrow(H)) - 1L, seq_len(n) - 1L, function(h, b) {
    as.integer((h %/% 2^b) %% 2)
  })
  H[, seq_len(n)] <- code
  H[, ncol(H) + 1L - seq_len(n)] <- code
  H
}

test_that("iHH12 matches the reference with few haplotypes and long extensions", {
  # The steps of EHH12 are ordered by a counting sort of the match lengths
  # below T (the offset where the integral ends), or by a comparison sort
  # when T > 8 M + 64 (M haplotypes). Here M = 8: 4 founders, 2 copies of
  # each, so that EHH12 does not fall below 5/28 (the pairs of copies, and
  # the pair of the two pooled groups) until mutations split the pairs, and
  # some integrals extend over more than 128 of the 170 loci. EHH12 never
  # falls below 1 / C(M, 2) (the two pooled haplotypes, when all are
  # distinct), so that with cutoff = 0 every core reaches the end of the
  # chromosome: truncation is allowed, and max_extend = 140 kb ends some
  # integrals before all the pairs are split
  n_loci <- 170
  set.seed(75)
  f <- matrix(as.integer(stats::runif(4 * n_loci) < 0.5), 4, n_loci)
  # a quarter of the loci polymorphic (fewer cores, for speed)
  f[, stats::runif(n_loci) > 0.25] <- 0L
  H <- f[rep(1:4, each = 2), ]
  for (m in list(c(1, 20), c(3, 60), c(6, 110), c(8, 150))) {
    H[m[1], m[2]] <- 1L - H[m[1], m[2]]
  }
  H <- distinct_ends(H, 3)
  expect_ihh12_matches_ref(H, list(
    list(maf = 0, cutoff = 0.1, trunc_ok = TRUE),
    list(maf = 0, cutoff = 0, max_extend = 0, trunc_ok = TRUE),
    list(maf = 0, cutoff = 0, max_extend = 140000, trunc_ok = TRUE)
  ))
})

test_that("iHH12 matches the reference with blocks of more than 64 haplotypes", {
  # The two largest blocks of identical haplotypes are read from a bitset of
  # the block sizes present, one 64-bit word per 64 sizes. Here 135 of the
  # 160 haplotypes are identical (except at the 8 loci at each end): while
  # they form one block, its size is in the third word, and the search for
  # the second largest block goes down to the first word. The ends then
  # split it into blocks of 128 and 7 (a search from 127, a whole word),
  # then of 64 or fewer
  H <- sim_haplotypes(160, 100,
    n_founders = 4, switch_rate = 0.02,
    mut_rate = 0.01, seed = 77
  )
  H[2:135, ] <- matrix(H[1, ], 134, ncol(H), byrow = TRUE)
  H <- distinct_ends(H, 8)
  expect_ihh12_matches_ref(H, list(
    list(), list(cutoff = 0.2, maf = 0.02, trunc_ok = TRUE)
  ))
})

test_that("iHH12 requires phased data", {
  G <- matrix(c(0, 1, 2, 1, 0, 2), nrow = 2)
  xu <- tidypopgen::gen_tibble(G,
    indiv_meta = data.frame(id = c("a", "b")),
    loci = sim_loci(3), quiet = TRUE
  )
  expect_error(loci_ihh12(xu), "phased")
})
