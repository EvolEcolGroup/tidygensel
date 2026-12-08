# The rules shared with gensel (src/ehh_results.cpp), through their R
# wrappers, against R implementations of the same rules (the R code used
# before the rules moved to C++)

# the status label of each locus from the kernel's statuses of its two
# directions
combine_ref <- function(status, ok_values) {
  labels <- c("not_core", "ok", "edge", "gap", "hets", "too_few")
  down <- status[, 1]
  up <- status[, 2]
  out <- rep("not_core", length(down))
  core <- down != 0 | up != 0
  reason <- rep(1L, length(down))
  reason[up > 1] <- up[up > 1]
  reason[down > 1] <- down[down > 1]
  out[core] <- labels[reason[core] + 1]
  out[core & out == "ok" & !ok_values] <- "zero_ihh"
  out
}

# standardise_by_freq() as it was in R (without the checks of its
# arguments)
standardise_ref <- function(score, freq = NULL, n_bins = 100, min_n = 20) {
  if (is.null(freq)) {
    freq <- rep(0, length(score))
    n_bins <- 1
  }
  thresholds <- seq_len(n_bins) * (1 / n_bins)
  bin <- findInterval(freq, thresholds) + 1
  bin[is.na(freq) | bin > n_bins] <- NA
  valid <- !is.na(score) & is.finite(score) & !is.na(bin)
  out <- rep(NA_real_, length(score))
  if (!any(valid)) {
    return(out)
  }
  n <- tabulate(bin[valid], nbins = n_bins)
  valid <- valid & n[bin] >= min_n
  if (!any(valid)) {
    return(out)
  }
  b <- bin[valid]
  x <- score[valid]
  n <- tabulate(b, nbins = n_bins)
  used <- n > 0
  mean_b <- rep(NA_real_, n_bins)
  mean_b[used] <- rowsum(x, b)[, 1] / n[used]
  dev <- x - mean_b[b]
  var_b <- rep(NA_real_, n_bins)
  var_b[used] <- rowsum(dev^2, b)[, 1] / (n[used] - 1)
  sd_b <- sqrt(var_b)
  o <- order(b, x, method = "radix")
  last <- cumsum(n[used])
  first <- last - n[used] + 1L
  sd_b[used][x[o][first] == x[o][last]] <- NA
  out[valid] <- dev / sd_b[b]
  out
}

# the columns of the output (after the frequencies) from the kernel's values and statuses of every locus
results_ref <- function(vals, status, stat, phased, freq, n_bins,
                        detailed) {
  log_ratio <- function(a, b, keep) {
    out <- rep(NA_real_, length(a))
    out[keep] <- log10(a[keep] / b[keep])
    out
  }
  ok <- status[, 1] == 1L & status[, 2] == 1L
  n_val <- ncol(vals) / 2
  down <- vals[, seq_len(n_val), drop = FALSE]
  up <- vals[, n_val + seq_len(n_val), drop = FALSE]
  tot <- down + up
  tot[!ok, ] <- NA
  prefix <- if (stat %in% c("nsl", "xpnsl")) "sl" else "ihh"
  out <- list()
  if (stat == "ihh12") {
    out$ihh12 <- tot[, 1]
    nonzero <- rep(TRUE, nrow(vals))
    comp_names <- "ihh12"
  } else if (stat %in% c("xpehh", "xpnsl")) {
    nonzero <- ok & tot[, 1] > 0 & tot[, 2] > 0
    out[[paste0(prefix, "_a")]] <- tot[, 1]
    out[[paste0(prefix, "_b")]] <- tot[, 2]
    out[[stat]] <- log_ratio(tot[, 1], tot[, 2], nonzero)
    comp_names <- paste0(prefix, c("_a", "_b"))
  } else if (phased) {
    nonzero <- ok & tot[, 1] > 0 & tot[, 2] > 0
    out[[paste0(prefix, "1")]] <- tot[, 1]
    out[[paste0(prefix, "0")]] <- tot[, 2]
    out[[stat]] <- log_ratio(tot[, 1], tot[, 2], nonzero)
    comp_names <- paste0(prefix, c("1", "0"))
  } else {
    nonzero <- ok & tot[, 1] > 0 & tot[, 2] > 0 & tot[, 3] > 0 & tot[, 4] > 0
    lr2 <- log_ratio(tot[, 1], tot[, 3], nonzero)
    lr0 <- log_ratio(tot[, 2], tot[, 4], nonzero)
    score <- -lr0
    gt <- which(lr2 > lr0)
    score[gt] <- lr2[gt]
    out[[paste0(prefix, "2")]] <- tot[, 1]
    out[[paste0(prefix, "0")]] <- tot[, 2]
    out[[paste0(prefix, "_not2")]] <- tot[, 3]
    out[[paste0(prefix, "_not0")]] <- tot[, 4]
    out$lr2 <- lr2
    out$lr0 <- lr0
    out[[stat]] <- score
    comp_names <- paste0(prefix, c("2", "0", "_not2", "_not0"))
  }
  out[[paste0(stat, "_std")]] <- if (stat %in% c("ihs", "nsl")) {
    standardise_ref(out[[stat]], freq, n_bins = n_bins)
  } else {
    standardise_ref(out[[stat]])
  }
  out$status <- combine_ref(status, ok_values = nonzero | !ok)
  if (detailed) {
    down[!ok, ] <- NA
    up[!ok, ] <- NA
    for (j in seq_len(n_val)) {
      out[[paste0(comp_names[j], "_down")]] <- down[, j]
      out[[paste0(comp_names[j], "_up")]] <- up[, j]
    }
  }
  out
}

# random kernel results for `n` loci, split into tasks (some loci in no
# task): values only where the status of the direction is 1, as the kernel
fake_results <- function(n, n_val, seed) {
  set.seed(seed)
  in_task <- sort(sample(n, round(0.8 * n)))
  task_loci <- split(in_task, rep(1:3, length.out = length(in_task)))
  task_loci <- unname(lapply(task_loci, as.integer))
  res <- lapply(task_loci, function(li) {
    m <- length(li)
    status <- matrix(sample(0:5, 2 * m, replace = TRUE,
      prob = c(0.15, 0.55, 0.1, 0.1, 0.05, 0.05)
    ), m, 2)
    status[sample(m, m %/% 4), ] <- 1L
    storage.mode(status) <- "integer"
    values <- matrix(rexp(2 * n_val * m), m, 2 * n_val)
    # zero integrals (in one or both directions), and tiny and huge ones
    values[sample(length(values), length(values) %/% 6)] <- 0
    values[sample(length(values), 5)] <- 1e-300
    values[sample(length(values), 5)] <- 1e300
    dir <- rep(1:2, each = n_val)
    values[status[, 1] != 1, dir == 1] <- NA
    values[status[, 2] != 1, dir == 2] <- NA
    list(values = values, status = status)
  })
  # the same results, as matrices with one row per locus
  vals <- matrix(NA_real_, n, 2 * n_val)
  status <- matrix(0L, n, 2)
  for (i in seq_along(res)) {
    vals[task_loci[[i]], ] <- res[[i]]$values
    status[task_loci[[i]], ] <- res[[i]]$status
  }
  list(res = res, task_loci = task_loci, vals = vals, status = status)
}

test_that("results of the loci are computed as in selscan", {
  cases <- list(
    list("ihs", TRUE, 2), list("nsl", TRUE, 2), list("ihs", FALSE, 4),
    list("nsl", FALSE, 4), list("xpehh", TRUE, 2), list("xpnsl", FALSE, 2),
    list("ihh12", TRUE, 1)
  )
  n <- 400
  for (i in seq_along(cases)) {
    stat <- cases[[i]][[1]]
    phased <- cases[[i]][[2]]
    fk <- fake_results(n, cases[[i]][[3]], seed = i)
    freqs <- if (stat %in% c("xpehh", "xpnsl")) {
      list(freq_a = runif(n), freq_b = runif(n))
    } else {
      list(freq = runif(n))
    }
    # some frequencies on the boundaries of the bins, 0, 1 and NaN
    freqs[[1]][1:40] <- c(0:10 / 10, 0:20 / 20, 0, 0, 1, 1, NaN, NaN, NA, 1)
    n_bins <- if (i %% 2 == 0) 10 else 20
    for (detailed in c(FALSE, TRUE)) {
      cols <- ehh_results_cpp(fk$res, fk$task_loci, n, stat, phased,
        unname(freqs),
        n_bins = n_bins, min_n = 5, detailed = detailed
      )
      cols$status <- as.character(cols$status)
      expected <- c(freqs, results_ref(fk$vals, fk$status, stat, phased,
        freq = freqs[[1]], n_bins = n_bins, detailed = detailed
      ))
      # (min_n = 5 above, so that bins are standardised)
      expected[[paste0(stat, "_std")]] <- if (stat %in% c("ihs", "nsl")) {
        standardise_ref(expected[[stat]], freqs[[1]], n_bins, min_n = 5)
      } else {
        standardise_ref(expected[[stat]], min_n = 5)
      }
      expect_identical(names(cols), names(expected))
      expect_identical(cols, expected)
    }
    # all the statuses occur
    expect_true(all(c("not_core", "ok", "edge", "gap", "hets", "too_few") %in%
      cols$status))
    if (stat != "ihh12") expect_true("zero_ihh" %in% cols$status)
  }
})

test_that("statuses of the two directions are combined as in selscan", {
  expect_identical(
    ehh_status_labels_cpp(),
    c("not_core", "ok", "edge", "gap", "hets", "too_few", "zero_ihh")
  )
  # every pair of kernel statuses, with and without a zero integral
  g <- expand.grid(down = 0:5, up = 0:5, zero = c(FALSE, TRUE))
  n <- nrow(g)
  status <- cbind(g$down, g$up)
  storage.mode(status) <- "integer"
  values <- matrix(1, n, 4)
  values[g$zero, c(1, 3)] <- 0
  values[status[, 1] != 1, 1:2] <- NA
  values[status[, 2] != 1, 3:4] <- NA
  res <- list(list(values = values, status = status))
  cols <- ehh_results_cpp(res, list(seq_len(n)), n, "ihs", TRUE,
    list(rep(0.5, n)),
    n_bins = 10, min_n = 20, detailed = FALSE
  )
  ok <- g$down == 1 & g$up == 1
  expect_identical(
    as.character(cols$status),
    combine_ref(status, ok_values = !(ok & g$zero))
  )
  # the first reason to skip, downstream first
  st <- as.character(cols$status)
  expect_identical(st[g$down == 3 & g$up == 2 & !g$zero], "gap")
  expect_identical(st[g$down == 1 & g$up == 4 & !g$zero], "hets")
  expect_identical(st[g$down == 1 & g$up == 1 & g$zero], "zero_ihh")
  expect_identical(st[g$down == 0 & g$up == 0 & g$zero], "not_core")
})

test_that("standardisation gives the same results as the R code did", {
  same <- function(score, freq = NULL, n_bins = 100, min_n = 20) {
    expect_identical(
      standardise_by_freq(score, freq, n_bins = n_bins, min_n = min_n),
      standardise_ref(score, freq, n_bins = n_bins, min_n = min_n)
    )
  }
  set.seed(11)
  n <- 3000
  score <- rnorm(n, sd = 2)
  # missing, not a number, infinite
  score[sample(n, 100)] <- NA
  score[sample(n, 100)] <- NaN
  score[sample(n, 30)] <- Inf
  score[sample(n, 30)] <- -Inf
  freq <- runif(n)
  # frequencies on the boundaries of bins (for several numbers of bins), 0,
  # 1 and missing
  k <- sample(n, 1500)
  freq[k] <- sample(c(0:100 / 100, 0:49 / 49, 0:7 / 7, 0:3 / 3, 0.1, 0.3,
    0.7, 1 - 1e-17, 1e-300, 0, 1), 1500, replace = TRUE)
  freq[sample(n, 50)] <- NA
  freq[sample(n, 50)] <- NaN
  for (n_bins in c(1, 3, 7, 10, 20, 49, 100, 1000)) {
    for (min_n in c(2, 2.5, 20, 300)) same(score, freq, n_bins, min_n)
  }
  same(score)
  same(score, min_n = 2999)
  same(score, min_n = Inf)
  # empty inputs, no valid score, all in bins below min_n
  same(numeric(0), numeric(0))
  same(numeric(0))
  same(rep(NA_real_, 10), runif(10))
  same(c(NaN, Inf, -Inf, NA), rep(0.5, 4), min_n = 2)
  same(rnorm(30), runif(30), n_bins = 100)
  # constant bins, bins with -0 and 0, bins whose variance underflows
  # (sd 0: infinite and NaN results) or overflows
  f <- rep(c(0.05, 0.15, 0.25, 0.35, 0.45, 0.55), each = 25)
  x <- c(
    rep(0.7, 25), rep(c(-0, 0), length.out = 25), 1 + c(0, 1e-16, 0),
    rep(1e-170, 22), c(-1e-200, 1e-200, rep(0, 23)), rep(c(1e200, -1e200,
      1.5e200, 7e199, -3e200), 5), 1e6 + rnorm(25) * 1e-9
  )
  x <- x[seq_along(f)]
  same(x, f, n_bins = 10, min_n = 2)
  same(x, f, n_bins = 10, min_n = 25)
  same(x, f, n_bins = 10, min_n = 26)
  same(x, min_n = 2)
  # integer scores and frequencies, including sums that overflow an int
  # (which R's rowsum() turns into NA) in some bins only
  xi <- sample(-5:5, 200, replace = TRUE)
  fi <- sample(0:1, 200, replace = TRUE)
  same(xi, fi, n_bins = 2, min_n = 2)
  same(xi, fi / 4, n_bins = 2, min_n = 2)
  big <- .Machine$integer.max
  xo <- c(rep(c(big %/% 3L, 5L), 10), rep(c(-3L, big, -big), 7))
  fo <- c(rep(0.2, 20), rep(0.7, 21))
  same(xo, fo, n_bins = 2, min_n = 2)
  # (the first bin overflows, the second does not)
  so <- standardise_by_freq(xo, fo, n_bins = 2, min_n = 2)
  expect_true(all(is.na(so[1:20])) && !anyNA(so[21:41]))
  same(xo, min_n = 2)
  same(c(-big, -1L, 4L, 2L), c(0.1, 0.1, 0.1, 0.1), n_bins = 2, min_n = 2)
  same(c(-big, 0L, 1L, NA, 7L), min_n = 2)
  same(c(big, 0L, 1L, NA, -7L), min_n = 2)
  same(c(big - 1L, 1L, -3L, 6L), min_n = 2)
})

test_that("standardise_by_freq() checks its arguments as before", {
  expect_error(standardise_by_freq("a"), "`score` should be numeric")
  expect_error(standardise_by_freq(1:3, n_bins = 0), "n_bins")
  expect_error(standardise_by_freq(1:3, min_n = 1), "min_n")
  expect_error(standardise_by_freq(1:3, 1:2 / 2), "same length")
  # freq is checked only if given
  expect_identical(
    standardise_by_freq(1:3, n_bins = Inf, min_n = 2),
    c(-1, 0, 1)
  )
  # a number of bins too large for the C++ code (the R code failed too)
  expect_error(standardise_by_freq(1:3, (1:3) / 3, n_bins = 3e9), "n_bins")
})

test_that("retained loci and cores are chosen as in selscan", {
  set.seed(5)
  n <- 2000
  n_valid <- matrix(sample(c(0, 1, 2, 10, 20, 40), 3 * n, replace = TRUE), n)
  n_alt <- matrix(floor(runif(3 * n) * (n_valid + 1)), n)
  # minor allele frequencies equal to maf, monomorphic loci, missing counts
  n_valid[1:6, 1] <- 20
  n_alt[1:6, 1] <- c(1, 19, 0, 20, 2, 18)
  n_alt[7, ] <- NA
  n_valid[8, ] <- NaN
  # the R code used before
  maf_ref <- function(a, v) pmin(a, v - a) / v
  for (maf in c(0, 0.05, 0.1, 0.25)) {
    for (klf in c(FALSE, TRUE)) {
      for (k in 1:3) {
        m <- maf_ref(n_alt[, k], n_valid[, k])
        retained <- if (klf) rep(TRUE, n) else !is.na(m) & m >= maf
        is_core <- retained & !is.na(m) & m > 0 & m >= maf
        for (stat in c("ihs", "nsl", "ihh12")) {
          expect_identical(
            ehh_loci_cpp(stat, n_alt, n_valid, k, maf, klf),
            list(retained = retained, is_core = is_core)
          )
        }
      }
    }
  }
  # XP: the loci that segregate in the pooled sample are retained, and are
  # the cores (as selscan v3.1.0)
  for (ab in list(1:2, c(3L, 1L))) {
    pooled_alt <- n_alt[, ab[1]] + n_alt[, ab[2]]
    pooled_valid <- n_valid[, ab[1]] + n_valid[, ab[2]]
    is_core <- pooled_alt > 0 & pooled_alt < pooled_valid
    is_core[is.na(is_core)] <- FALSE
    for (stat in c("xpehh", "xpnsl")) {
      expect_identical(
        ehh_loci_cpp(stat, n_alt, n_valid, ab, 0.3, TRUE),
        list(retained = is_core, is_core = is_core)
      )
    }
  }
})

test_that("the kernel parameters of each statistic are set by scan_params()", {
  user <- list(
    phased = FALSE, cutoff = 0.2, max_extend = 7, gap_scale = 300,
    max_gap = 4000, trunc_ok = TRUE, alt = TRUE, maf = 0.1, min_chunk = 50L
  )
  kp <- function(stat, ...) {
    ehh_kernel_params_cpp(utils::modifyList(user, list(stat = stat, ...)))
  }
  # iHS: as given
  expect_identical(kp("ihs"), list(
    stat = 0L, phased = FALSE, cutoff = 0.2, max_extend = 7,
    gap_scale = 300, max_gap = 4000, trunc_ok = TRUE, alt = TRUE, maf = 0.1,
    xp = FALSE, min_chunk = 50L
  ))
  # nSL: no cutoff (EHH is integrated until all haplotypes are distinct)
  expect_identical(kp("nsl")[c("stat", "cutoff")], list(stat = 1L, cutoff = 0))
  # XP: no maf, and XP-nSL keeps the cutoff
  expect_identical(
    kp("xpehh")[c("stat", "xp", "maf", "cutoff")],
    list(stat = 0L, xp = TRUE, maf = 0, cutoff = 0.2)
  )
  expect_identical(
    kp("xpnsl")[c("stat", "xp", "maf", "cutoff")],
    list(stat = 1L, xp = TRUE, maf = 0, cutoff = 0.2)
  )
  # iHH12: phased data, without alt
  expect_identical(
    kp("ihh12")[c("stat", "phased", "alt", "xp")],
    list(stat = 2L, phased = TRUE, alt = FALSE, xp = FALSE)
  )
  # (alt and maf are optional)
  expect_identical(kp("ihs", alt = NULL, maf = NULL)[c("alt", "maf")],
    list(alt = FALSE, maf = 0))
  # the kernel's own codes are taken as given (for the tests of its checks)
  expect_identical(
    ehh_kernel_params_cpp(utils::modifyList(user, list(stat = 2L, xp = TRUE)))[
      c("stat", "phased", "alt", "xp")
    ],
    list(stat = 2L, phased = FALSE, alt = TRUE, xp = TRUE)
  )
  expect_error(kp("foo"), "unknown statistic")
})

test_that("the status column is a factor of the labels in code order", {
  labels <- c("not_core", "ok", "edge", "gap", "hets", "too_few", "zero_ihh")
  H <- sim_haplotypes(40, 120, seed = 95)
  loci <- sim_loci(120, n_chrom = 2, seed = 96)
  x <- sim_phased_gt(H, loci, pops = rep(c("a", "b"), each = 10))
  xg <- dplyr::group_by(x, population)
  outs <- list(
    loci_ihs(x), loci_nsl(xg, phased = FALSE, detailed = TRUE),
    loci_ihh12(xg), loci_xpehh(xg), loci_xpnsl(xg, phased = FALSE)
  )
  for (res in outs) {
    expect_s3_class(res$status, "factor")
    expect_identical(levels(res$status), labels)
    expect_false(anyNA(res$status))
  }
  # the groups are bound with the same levels, in the order of the groups
  r <- loci_ihs(xg)
  ra <- loci_ihs(dplyr::filter(x, population == "a"))
  expect_identical(r$status[r$group == "a"], ra$status)
  expect_identical(table(r$status)[["ok"]], sum(r$status == "ok"))
})
