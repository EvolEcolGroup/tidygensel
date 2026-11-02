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
