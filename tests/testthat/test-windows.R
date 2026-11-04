test_that("windows_extreme_scores counts extreme scores per window", {
  set.seed(3)
  n <- 400
  scores <- tibble::tibble(
    chromosome = rep(c("1", "2"), each = n / 2),
    position = c(sort(sample.int(1e6, n / 2)), sort(sample.int(5e5, n / 2))),
    ihs_std = rnorm(n)
  )
  scores$ihs_std[c(3, 50)] <- NA
  w <- windows_extreme_scores(scores, window_size = 1e5, min_loci = 5)
  expect_named(w, c("chromosome", "start", "end", "n_loci", "frac_extreme",
    "max_abs_score", "top"))
  # windows are on selscan's grid and cover each chromosome, including the
  # last locus
  expect_true(all((w$start - 1) %% 1e5 == 0))
  expect_true(all(w$end - w$start + 1 == 1e5))
  for (ch in c("1", "2")) {
    p <- scores$position[scores$chromosome == ch]
    wc <- w[w$chromosome == ch, ]
    expect_true(min(wc$start) <= min(p) && max(wc$end) >= max(p))
  }
  # counts and fractions
  for (i in seq_len(nrow(w))) {
    in_w <- scores$chromosome == w$chromosome[i] &
      scores$position >= w$start[i] & scores$position <= w$end[i] &
      !is.na(scores$ihs_std)
    expect_equal(w$n_loci[i], sum(in_w))
    if (sum(in_w) > 0) {
      expect_equal(w$frac_extreme[i], mean(abs(scores$ihs_std[in_w]) >= 2))
      expect_equal(w$max_abs_score[i], max(abs(scores$ihs_std[in_w])))
    }
  }
  expect_true(all(is.na(w$top[w$n_loci < 5])))
  expect_true(all(w$top[w$n_loci >= 5] %in% c(1, 5, 100)))
})

test_that("top windows are ranked within bins of number of loci", {
  # 100 windows with 10 loci and 100 with 20 loci; in each set, one window
  # has many extreme scores
  pos <- c(
    rep((0:99) * 1000, each = 10) + 1:10,
    rep((100:199) * 1000, each = 20) + 1:20
  )
  z <- rep(0, length(pos))
  z[1:8] <- 3 # window 1: 80% extreme
  z[1001:1004] <- -3 # window 101: 20% extreme
  scores <- tibble::tibble(chromosome = 1, position = pos, nsl_std = z)
  w <- windows_extreme_scores(scores, window_size = 1000, n_quantiles = 2)
  expect_equal(w$top[1], 1)
  expect_equal(w$top[101], 1)
  expect_true(all(w$top[-c(1, 101)] == 100))
  # two-sided scores
  names(scores)[3] <- "xpehh_std"
  w2 <- windows_extreme_scores(scores, window_size = 1000, n_quantiles = 2)
  expect_equal(w2$frac_high[1], 0.8)
  expect_equal(w2$frac_low[101], 0.2)
  expect_equal(w2$top_high[1], 1)
  expect_equal(w2$top_low[101], 1)
  # groups are ranked separately
  sg <- dplyr::bind_rows(
    tibble::add_column(scores, group = "a", .before = 1),
    tibble::add_column(scores, group = "b", .before = 1)
  )
  wg <- windows_extreme_scores(sg, window_size = 1000, n_quantiles = 2)
  expect_identical(unique(wg$group), c("a", "b"))
  expect_equal(wg$top_high[wg$group == "b"], w2$top_high)
})

test_that("a group whose key is NA is windowed as a group of its own", {
  set.seed(4)
  pos <- rep((0:59) * 1000, each = 10) + 1:10
  s1 <- tibble::tibble(chromosome = 1, position = pos, nsl_std = rnorm(600))
  s2 <- tibble::tibble(chromosome = 1, position = pos, nsl_std = rnorm(600))
  # as returned by the scans of a gen_tibble grouped by a column with NAs
  sg <- dplyr::bind_rows(
    tibble::add_column(s1, group = "b", .before = 1),
    tibble::add_column(s2, group = NA_character_, .before = 1)
  )
  # this used to fail for every group ("'from' must be a finite number")
  wg <- windows_extreme_scores(sg, window_size = 1000, min_loci = 5)
  expect_identical(wg$group, rep(c("b", NA), each = 60))
  w1 <- windows_extreme_scores(s1, window_size = 1000, min_loci = 5)
  w2 <- windows_extreme_scores(s2, window_size = 1000, min_loci = 5)
  expect_identical(wg[seq_len(60), -1], w1)
  expect_identical(wg[60 + seq_len(60), -1], w2)
  # and from a scan
  H <- sim_haplotypes(40, 150, seed = 27)
  x <- sim_phased_gt(H, sim_loci(150, seed = 28),
    pops = rep(c("a", NA), each = 10)
  )
  nsl <- loci_nsl(dplyr::group_by(x, population))
  w <- windows_extreme_scores(nsl, window_size = 1e5, min_loci = 2)
  for (g in list("a", NA)) {
    expect_identical(
      w[w$group %in% g, -1],
      windows_extreme_scores(nsl[nsl$group %in% g, -1],
        window_size = 1e5, min_loci = 2
      )
    )
  }
})
