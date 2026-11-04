# The rules shared with gensel (src/ehh_results.cpp), through their R
# wrappers, against R implementations of the same rules (the R code used
# before the rules moved to C++)

# the status label of each locus from the kernel's statuses of its two
# directions
combine_ref <- function(status, ok_values) {
  labels <- c("not_core", "ok", "edge", "gap", "hets")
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

# the columns of the output (after the frequencies, without the
# standardised score) from the kernel's values and statuses of every locus
results_ref <- function(vals, status, stat, phased, detailed) {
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
    status <- matrix(sample(0:4, 2 * m, replace = TRUE,
      prob = c(0.15, 0.6, 0.1, 0.1, 0.05)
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
    for (detailed in c(FALSE, TRUE)) {
      cols <- ehh_results_cpp(fk$res, fk$task_loci, n, stat, phased,
        unname(freqs), detailed
      )
      cols$status <- .status_label(cols$status)
      expected <- c(freqs, results_ref(fk$vals, fk$status, stat, phased,
        detailed
      ))
      expect_identical(names(cols), names(expected))
      expect_identical(cols, expected)
    }
    # all the statuses occur
    expect_true(all(c("not_core", "ok", "edge", "gap", "hets") %in%
      cols$status))
    if (stat != "ihh12") expect_true("zero_ihh" %in% cols$status)
  }
})

test_that("statuses of the two directions are combined as in selscan", {
  expect_identical(
    ehh_status_labels_cpp(),
    c("not_core", "ok", "edge", "gap", "hets", "zero_ihh")
  )
  # every pair of kernel statuses, with and without a zero integral
  g <- expand.grid(down = 0:4, up = 0:4, zero = c(FALSE, TRUE))
  n <- nrow(g)
  status <- cbind(g$down, g$up)
  storage.mode(status) <- "integer"
  values <- matrix(1, n, 4)
  values[g$zero, c(1, 3)] <- 0
  values[status[, 1] != 1, 1:2] <- NA
  values[status[, 2] != 1, 3:4] <- NA
  res <- list(list(values = values, status = status))
  cols <- ehh_results_cpp(res, list(seq_len(n)), n, "ihs", TRUE,
    list(rep(0.5, n)), FALSE
  )
  ok <- g$down == 1 & g$up == 1
  expect_identical(
    .status_label(cols$status),
    combine_ref(status, ok_values = !(ok & g$zero))
  )
  # the first reason to skip, downstream first
  st <- .status_label(cols$status)
  expect_identical(st[g$down == 3 & g$up == 2 & !g$zero], "gap")
  expect_identical(st[g$down == 1 & g$up == 4 & !g$zero], "hets")
  expect_identical(st[g$down == 1 & g$up == 1 & g$zero], "zero_ihh")
  expect_identical(st[g$down == 0 & g$up == 0 & g$zero], "not_core")
})
