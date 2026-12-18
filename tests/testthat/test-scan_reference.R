# Compare the PBWT-based scans with the slow reference implementation of the
# selscan (v2.0) loops in helper-reference.R

compare_single <- function(res, ref, phased, stat) {
  ok_res <- res$status == "ok"
  ok_ref <- ref$status == "ok"
  # loci skipped for the same reasons (the reference flags monomorphic cores,
  # which are never cores in tidygensel)
  ref_status <- ifelse(ref$status == "mono", "not_core", ref$status)
  expect_identical(as.character(res$status), ref_status)
  prefix <- if (stat == "ihs") "ihh" else "sl"
  if (phased) {
    cols <- paste0(prefix, c("1", "0"))
  } else {
    cols <- paste0(prefix, c("2", "0", "_not2", "_not0"))
  }
  for (j in seq_along(cols)) {
    expect_equal(res[[cols[j]]][ok_res], ref$vals[ok_ref, j],
      tolerance = 1e-10
    )
  }
  expect_equal(res$freq, ref$freq, tolerance = 1e-12)
}

single_grid <- list(
  list(),
  list(keep_low_freq = TRUE),
  list(trunc_ok = TRUE),
  list(alt = TRUE),
  list(maf = 0.2, cutoff = 0.2),
  list(gap_scale = 1000, max_gap = 50000),
  list(max_extend = 20000),
  list(max_extend = 0, trunc_ok = TRUE)
)

test_that("phased iHS and nSL match the reference implementation", {
  H <- sim_haplotypes(40, 250, seed = 11)
  loci <- sim_loci(250, big_gaps = 2, seed = 12)
  x <- sim_phased_gt(H, loci)
  for (stat in c("ihs", "nsl")) {
    for (args in single_grid) {
      if (stat == "nsl" && !is.null(args$max_extend) && args$max_extend > 0) {
        args$max_extend <- 15
      }
      fun <- if (stat == "ihs") loci_ihs else loci_nsl
      if (stat == "nsl") args$cutoff <- NULL
      res <- do.call(fun, c(list(x), args))
      ref <- do.call(ref_single, c(list(H, loci$position, loci$genetic_dist,
        phased = TRUE, stat = stat
      ), args))
      compare_single(res, ref, phased = TRUE, stat = stat)
    }
  }
})

test_that("unphased iHS and nSL match the reference implementation", {
  H <- sim_haplotypes(60, 200, seed = 21)
  G <- haps_to_genotypes(H)
  loci <- sim_loci(200, big_gaps = 1, seed = 22)
  # phased data analysed as unphased
  x <- sim_phased_gt(H, loci)
  # and genuinely unphased data
  indiv <- data.frame(id = paste0("i", seq_len(nrow(G))), population = "p")
  xu <- tidypopgen::gen_tibble(G, indiv_meta = indiv, loci = loci,
    quiet = TRUE
  )
  expect_false(is_phased(xu))
  for (stat in c("ihs", "nsl")) {
    for (args in single_grid[1:5]) {
      fun <- if (stat == "ihs") loci_ihs else loci_nsl
      if (stat == "nsl") args$cutoff <- NULL
      res <- do.call(fun, c(list(x, phased = FALSE), args))
      res_u <- do.call(fun, c(list(xu), args))
      expect_identical(res, res_u)
      ref <- do.call(ref_single, c(list(G, loci$position, loci$genetic_dist,
        phased = FALSE, stat = stat
      ), args))
      compare_single(res, ref, phased = FALSE, stat = stat)
    }
  }
})

test_that("XP-EHH and XP-nSL match the reference implementation", {
  H <- sim_haplotypes(80, 200, seed = 31)
  loci <- sim_loci(200, big_gaps = 1, seed = 32)
  pops <- rep(c("a", "b"), c(16, 24))
  x <- dplyr::group_by(sim_phased_gt(H, loci, pops = pops), population)
  ia <- 1:32
  ib <- 33:80
  xp_grid <- list(
    list(), list(trunc_ok = TRUE), list(alt = TRUE),
    list(cutoff = 0.2, gap_scale = 1000, max_gap = 50000),
    list(max_extend = 20000)
  )
  for (stat in c("xpehh", "xpnsl")) {
    fun <- if (stat == "xpehh") loci_xpehh else loci_xpnsl
    for (args in xp_grid) {
      if (stat == "xpnsl" && !is.null(args$max_extend)) args$max_extend <- 15
      for (phased in c(TRUE, FALSE)) {
        res <- do.call(fun, c(list(x, pop_a = "a", pop_b = "b",
          phased = phased
        ), args))
        if (phased) {
          ha <- H[ia, ]
          hb <- H[ib, ]
        } else {
          ha <- haps_to_genotypes(H[ia, ])
          hb <- haps_to_genotypes(H[ib, ])
        }
        ref <- do.call(ref_xp, c(list(ha, hb, loci$position,
          loci$genetic_dist,
          phased = phased, stat = stat
        ), args))
        expect_identical(as.character(res$status), ref$status)
        ok <- res$status == "ok"
        prefix <- if (stat == "xpehh") "ihh" else "sl"
        expect_equal(res[[paste0(prefix, "_a")]][ok], ref$vals[ok, 1],
          tolerance = 1e-10
        )
        expect_equal(res[[paste0(prefix, "_b")]][ok], ref$vals[ok, 2],
          tolerance = 1e-10
        )
      }
    }
  }
})

test_that("scans are computed separately for each chromosome and group", {
  H <- sim_haplotypes(60, 300, seed = 41)
  loci <- sim_loci(300, n_chrom = 3, seed = 42)
  pops <- rep(c("a", "b"), c(10, 20))
  x <- sim_phased_gt(H, loci, pops = pops)
  # two threads, also on machines with a single core (n_cores may not
  # exceed getOption("bigstatsr.ncores.max"), by default the number of
  # cores; oversubscribing threads does not change the results)
  old <- options(bigstatsr.ncores.max = 2)
  on.exit(options(old), add = TRUE)
  res <- loci_ihs(dplyr::group_by(x, population), n_cores = 2)
  expect_identical(unique(res$group), c("a", "b"))
  for (g in c("a", "b")) {
    haps <- if (g == "a") H[1:20, ] else H[21:60, ]
    res_g <- res[res$group == g, ]
    for (chr in 1:3) {
      i <- which(loci$chromosome == chr)
      ref <- ref_single(haps[, i], loci$position[i], loci$genetic_dist[i],
        phased = TRUE
      )
      ok <- ref$status == "ok"
      expect_identical(res_g$status[i] == "ok", ok)
      expect_equal(res_g$ihh1[i][ok], ref$vals[ok, 1], tolerance = 1e-10)
      expect_equal(res_g$ihh0[i][ok], ref$vals[ok, 2], tolerance = 1e-10)
    }
  }
})

test_that("loci in exact LD with their neighbours match the reference", {
  # runs of loci that split the haplotypes exactly as the previous
  # polymorphic locus (the same alleles, or 0 and 1 swapped), with
  # monomorphic loci between them: the PBWT order does not change across
  # such runs, so a kernel may reuse the curves of the previous core; the
  # results must still be those of the reference, also at the edges of small
  # chunks, and for the statistics that share the curves of a core
  base <- sim_haplotypes(40, 90, seed = 51)
  cols <- list()
  for (j in seq_len(ncol(base))) {
    h <- base[, j]
    cols <- c(cols, list(h))
    if (j %% 3 == 0) cols <- c(cols, list(h))
    if (j %% 4 == 0) cols <- c(cols, list(1L - h))
    if (j %% 5 == 0) cols <- c(cols, list(rep(0L, 40), h, 1L - h))
    if (j %% 7 == 0) cols <- c(cols, list(rep(1L, 40), rep(0L, 40), h))
  }
  haps <- do.call(cbind, cols)
  loci <- sim_loci(ncol(haps), big_gaps = 1, seed = 52)
  pops <- rep(c("a", "b"), each = 10)
  x <- sim_phased_gt(haps, loci, pops = pops)
  xg <- dplyr::group_by(x, population)
  old <- options(tidygensel.min_chunk = 7, bigstatsr.ncores.max = 2)
  on.exit(options(old), add = TRUE)
  ref_args <- list(haps, loci$position, loci$genetic_dist)
  for (args in list(list(), list(alt = TRUE, keep_low_freq = TRUE))) {
    for (phased in c(TRUE, FALSE)) {
      stats <- list(
        ihs = do.call(stat_ihs, args), nsl = do.call(stat_nsl, args)
      )
      if (phased && is.null(args$alt)) stats$ihh12 <- stat_ihh12()
      res <- do.call(loci_ehh_stats, c(list(x), stats,
        phased = phased, n_cores = 2
      ))
      hx <- if (phased) haps else haps_to_genotypes(haps)
      for (stat in c("ihs", "nsl")) {
        ref_in <- list(hx, loci$position, loci$genetic_dist,
          phased = phased, stat = stat
        )
        ref <- do.call(ref_single, c(ref_in, args))
        compare_single(res[[stat]], ref, phased = phased, stat = stat)
      }
      if (phased && is.null(args$alt)) {
        ref <- do.call(ref_ihh12, ref_args)
        expect_identical(as.character(res$ihh12$status), ref$status)
        ok <- res$ihh12$status == "ok"
        expect_equal(res$ihh12$ihh12[ok], ref$ihh12[ok], tolerance = 1e-10)
      }
    }
  }
  # XP-EHH and XP-nSL in one pass
  for (phased in c(TRUE, FALSE)) {
    res <- loci_ehh_stats(xg,
      xpehh = stat_xpehh(), xpnsl = stat_xpnsl(),
      pop_a = "a", pop_b = "b", phased = phased, n_cores = 2
    )
    ha <- haps[1:20, ]
    hb <- haps[21:40, ]
    if (!phased) {
      ha <- haps_to_genotypes(ha)
      hb <- haps_to_genotypes(hb)
    }
    for (stat in c("xpehh", "xpnsl")) {
      ref <- ref_xp(ha, hb, loci$position, loci$genetic_dist,
        phased = phased, stat = stat
      )
      expect_identical(as.character(res[[stat]]$status), ref$status)
      ok <- res[[stat]]$status == "ok"
      prefix <- if (stat == "xpehh") "ihh" else "sl"
      expect_equal(res[[stat]][[paste0(prefix, "_a")]][ok], ref$vals[ok, 1],
        tolerance = 1e-10
      )
      expect_equal(res[[stat]][[paste0(prefix, "_b")]][ok], ref$vals[ok, 2],
        tolerance = 1e-10
      )
    }
  }
})
