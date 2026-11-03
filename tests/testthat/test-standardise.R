test_that("standardise_by_freq standardises within frequency bins", {
  set.seed(1)
  freq <- rep(c(0.05, 0.15, 0.95), c(30, 40, 10))
  score <- rnorm(80, mean = rep(c(1, -1, 0), c(30, 40, 10)))
  std <- standardise_by_freq(score, freq, n_bins = 10, min_n = 20)
  b1 <- 1:30
  b2 <- 31:70
  expect_equal(std[b1], (score[b1] - mean(score[b1])) / sd(score[b1]))
  expect_equal(std[b2], (score[b2] - mean(score[b2])) / sd(score[b2]))
  # bin with fewer than min_n scores
  expect_true(all(is.na(std[71:80])))
  # NAs are kept, and do not count
  score2 <- score
  score2[1] <- NA
  std2 <- standardise_by_freq(score2, freq, n_bins = 10)
  expect_true(is.na(std2[1]))
  expect_equal(std2[2:30], (score[2:30] - mean(score[2:30])) / sd(score[2:30]))
  # genome-wide
  expect_equal(
    standardise_by_freq(score),
    (score - mean(score)) / sd(score)
  )
})

test_that("frequencies are binned as in selscan's norm", {
  # norm assigns a locus to the first bin b with freq < (b + 1) * step, where
  # step = 1 / n_bins (the binning rule of selscan's getMeanVarBins())
  selscan_bin <- function(freq, n_bins) {
    step <- (1 - 0) / n_bins
    thr <- 0 + (seq_len(n_bins)) * step
    vapply(freq, function(f) which(f < thr)[1], integer(1))
  }
  freq <- c(seq(0, 0.99, by = 0.01), (0:49) / 50, (1:24) / 25)
  set.seed(2)
  score <- rnorm(length(freq))
  for (n_bins in c(10, 20, 100)) {
    b <- selscan_bin(freq, n_bins)
    expected <- rep(NA_real_, length(score))
    for (k in unique(b)) {
      i <- which(b == k)
      if (length(i) >= 2) {
        expected[i] <- (score[i] - mean(score[i])) / sd(score[i])
      }
    }
    expect_equal(standardise_by_freq(score, freq, n_bins = n_bins, min_n = 2),
      expected)
  }
})

test_that("frequencies outside [0, 1] are an error", {
  # a negative frequency used to fall into the first bin
  expect_error(standardise_by_freq(1:3, c(-0.1, 0.2, 0.3)), "between 0 and 1")
  expect_error(standardise_by_freq(1:3, c(0.1, 1.2, 0.3)), "between 0 and 1")
  expect_error(standardise_by_freq(1:3, c("a", "b", "c")), "between 0 and 1")
  # NA and 1 are allowed (loci with frequency 1 are not standardised)
  expect_length(standardise_by_freq(1:3, c(NA, 1, 0.3)), 3)
})
