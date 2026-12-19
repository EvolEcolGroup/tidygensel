# Edge cases of the PBWT kernel (degenerate sizes and parameters), checked
# against the reference implementation in helper-reference.R

# phased gen_tibble (tidygensel refuses loci at the same position, as checked
# by tidypopgen::is_loci_table_ordered(), so the loci used here have distinct
# positions)
edge_gt <- function(H, loci, pops = NULL) {
  n_ind <- nrow(H) / 2
  indiv <- data.frame(
    id = paste0("ind", seq_len(n_ind)),
    population = if (is.null(pops)) "pop1" else pops
  )
  suppressWarnings(tidypopgen::gen_tibble(H,
    indiv_meta = indiv, loci = loci,
    quiet = TRUE, allow_duplicates = TRUE, phased = TRUE
  ))
}

edge_loci <- function(pos, chrom = 1, gpos = pos / 1e6) {
  data.frame(
    name = paste0("l", seq_along(pos)), chromosome = chrom,
    position = as.integer(pos), genetic_dist = gpos,
    allele_ref = "A", allele_alt = "T"
  )
}

# reference iHS/nSL over several chromosomes, with the status expected from
# tidygensel ("mono" cores, and monomorphic unphased cores when maf = 0, are
# not cores; cores with an integral of zero are "zero_ihh")
edge_ref_single <- function(H, loci, phased, stat, args) {
  # (with map = "physical", positions in Mb, as selscan's --pmap)
  gpos <- if (stat == "ihs" && !identical(args$map, "physical")) {
    loci$genetic_dist
  } else {
    loci$position / 1e6
  }
  args$map <- NULL
  n_val <- if (phased) 2 else 4
  out <- list(
    freq = rep(NA_real_, nrow(loci)),
    vals = matrix(NA_real_, nrow(loci), n_val),
    status = rep("not_core", nrow(loci))
  )
  for (ch in unique(loci$chromosome)) {
    i <- which(loci$chromosome == ch)
    r <- do.call(ref_single, c(list(H[, i, drop = FALSE], loci$position[i],
      gpos[i],
      phased = phased, stat = stat
    ), args))
    out$freq[i] <- r$freq
    out$vals[i, ] <- r$vals
    out$status[i] <- r$status
  }
  st <- out$status
  st[st == "mono" | out$freq %in% c(0, 1)] <- "not_core"
  st[st == "ok" & !apply(out$vals > 0, 1, all)] <- "zero_ihh"
  out$status <- st
  out
}

edge_ref_xp <- function(Ha, Hb, loci, phased, stat, args) {
  gpos <- if (stat == "xpehh" && !identical(args$map, "physical")) {
    loci$genetic_dist
  } else {
    loci$position / 1e6
  }
  args$map <- NULL
  out <- list(
    vals = matrix(NA_real_, nrow(loci), 2),
    status = rep("not_core", nrow(loci))
  )
  for (ch in unique(loci$chromosome)) {
    i <- which(loci$chromosome == ch)
    r <- do.call(ref_xp, c(list(Ha[, i, drop = FALSE], Hb[, i, drop = FALSE],
      loci$position[i], gpos[i],
      phased = phased, stat = stat
    ), args))
    out$vals[i, ] <- r$vals
    out$status[i] <- r$status
  }
  st <- out$status
  st[st == "ok" & !apply(out$vals > 0, 1, all)] <- "zero_ihh"
  out$status <- st
  out
}

# reference iHH12 over several chromosomes
edge_ref_ihh12 <- function(H, loci, args) {
  gpos <- if (identical(args$map, "physical")) {
    loci$position / 1e6
  } else {
    loci$genetic_dist
  }
  args$map <- NULL
  out <- list(
    ihh12 = rep(NA_real_, nrow(loci)),
    status = rep("not_core", nrow(loci))
  )
  for (ch in unique(loci$chromosome)) {
    i <- which(loci$chromosome == ch)
    r <- do.call(ref_ihh12, c(list(H[, i, drop = FALSE], loci$position[i],
      gpos[i]), args))
    out$ihh12[i] <- r$ihh12
    out$status[i] <- r$status
  }
  out
}

# compare loci_ihs()/loci_nsl() on haplotypes H with the reference
expect_single_matches_ref <- function(H, loci, phased, stat, args = list(),
                                      pops = NULL, group = NULL, x = NULL) {
  if (is.null(x)) x <- edge_gt(H, loci, pops = pops)
  rows <- seq_len(nrow(H))
  if (!is.null(group)) {
    x <- dplyr::group_by(x, population)
    rows <- which(rep(pops, each = 2) == group)
  }
  fun <- if (stat == "ihs") loci_ihs else loci_nsl
  res <- do.call(fun, c(list(x, phased = phased), args))
  if (!is.null(group)) res <- res[res$group == group, ]
  Hg <- H[rows, , drop = FALSE]
  if (!phased) Hg <- haps_to_genotypes(Hg)
  ref <- edge_ref_single(Hg, loci, phased, stat, args)
  expect_identical(as.character(res$status), ref$status)
  prefix <- if (stat == "ihs") "ihh" else "sl"
  cols <- if (phased) {
    paste0(prefix, c("1", "0"))
  } else {
    paste0(prefix, c("2", "0", "_not2", "_not0"))
  }
  ok <- res$status %in% c("ok", "zero_ihh") &
    ref$status %in% c("ok", "zero_ihh")
  for (j in seq_along(cols)) {
    expect_equal(res[[cols[j]]][ok], ref$vals[ok, j], tolerance = 1e-10)
  }
  invisible(res)
}

# compare loci_xpehh()/loci_xpnsl() with the reference; H holds the
# haplotypes of pop "a" (the first 2 * n_a rows) then of pop "b"
expect_xp_matches_ref <- function(H, loci, n_a, phased, stat, args = list(),
                                  x = NULL) {
  n_b <- nrow(H) / 2 - n_a
  pops <- rep(c("a", "b"), c(n_a, n_b))
  if (is.null(x)) {
    x <- dplyr::group_by(edge_gt(H, loci, pops = pops), population)
  }
  fun <- if (stat == "xpehh") loci_xpehh else loci_xpnsl
  res <- do.call(fun, c(list(x, pop_a = "a", pop_b = "b", phased = phased), args))
  ia <- seq_len(2 * n_a)
  ha <- H[ia, , drop = FALSE]
  hb <- H[-ia, , drop = FALSE]
  if (!phased) {
    ha <- haps_to_genotypes(ha)
    hb <- haps_to_genotypes(hb)
  }
  ref <- edge_ref_xp(ha, hb, loci, phased, stat, args)
  expect_identical(as.character(res$status), ref$status)
  prefix <- if (stat == "xpehh") "ihh" else "sl"
  ok <- res$status == "ok"
  expect_equal(res[[paste0(prefix, "_a")]][ok], ref$vals[ok, 1],
    tolerance = 1e-10
  )
  expect_equal(res[[paste0(prefix, "_b")]][ok], ref$vals[ok, 2],
    tolerance = 1e-10
  )
  invisible(res)
}

# compare loci_ihh12() with the reference (on the haplotypes of `group`)
expect_ihh12_matches_edge_ref <- function(H, loci, args = list(), pops = NULL,
                                          group = NULL, x = NULL) {
  if (is.null(x)) x <- edge_gt(H, loci, pops = pops)
  rows <- seq_len(nrow(H))
  if (!is.null(group)) {
    x <- dplyr::group_by(x, population)
    rows <- which(rep(pops, each = 2) == group)
  }
  res <- do.call(loci_ihh12, c(list(x), args))
  if (!is.null(group)) res <- res[res$group == group, ]
  ref <- edge_ref_ihh12(H[rows, , drop = FALSE], loci, args)
  expect_identical(as.character(res$status), ref$status)
  ok <- res$status == "ok"
  expect_equal(res$ihh12[ok], ref$ihh12[ok], tolerance = 1e-10)
  invisible(res)
}

test_that("max_extend <= 0 always allows one step from the core", {
  # selscan checks max_extend after each step, so that with max_extend <= 0
  # (the whole chromosome) and a chromosome spanning 0 bp, the extension
  # still takes one step (or reaches the edge)
  # (every core carries each allele on 2 haplotypes: a singleton would be
  # skipped, as too few haplotypes carry it)
  H <- matrix(c(
    0, 1, 1, 0, 1,
    1, 1, 0, 0, 1,
    0, 0, 0, 1, 0,
    1, 0, 1, 1, 0
  ), nrow = 4, byrow = TRUE)
  # chromosome 1: a single locus (spanning 0 bp); chromosome 2: two loci 1 bp
  # apart; chromosome 3: two loci
  loci <- edge_loci(c(100, 500, 501, 700, 900), chrom = c(1, 2, 2, 3, 3),
    gpos = c(0, 0.1, 0.2, 0.1, 0.3)
  )
  for (me in c(0, -1)) {
    args <- list(maf = 0, max_extend = me, cutoff = 0.5)
    res <- expect_single_matches_ref(H, loci, TRUE, "ihs", args)
    expect_identical(as.character(res$status[1]), "edge")
    args$trunc_ok <- TRUE
    res <- expect_single_matches_ref(H, loci, TRUE, "ihs", args)
    expect_gt(res$ihh1[3], 0)
    expect_xp_matches_ref(H, loci, 1, TRUE, "xpehh",
      list(max_extend = me, cutoff = 0)
    )
    expect_xp_matches_ref(H, loci, 1, TRUE, "xpehh",
      list(max_extend = me, cutoff = 0, trunc_ok = TRUE)
    )
  }
})

test_that("max_extend of SNP-based statistics can be any positive number", {
  # nSL and XP-nSL stop once the extension (in loci) is >= max_extend, so
  # a non-integer max_extend is rounded up, and a huge one means no limit
  H <- sim_haplotypes(24, 30, n_founders = 3, seed = 71)
  loci <- sim_loci(30, n_chrom = 2, seed = 72)
  for (me in c(0.5, 1.5, 2, 7.3, 1e10, Inf)) {
    for (trunc_ok in c(FALSE, TRUE)) {
      args <- list(max_extend = me, trunc_ok = trunc_ok)
      expect_single_matches_ref(H, loci, TRUE, "nsl", args)
      expect_single_matches_ref(H, loci, FALSE, "nsl", args)
      expect_xp_matches_ref(H, loci, 5, TRUE, "xpnsl", args)
    }
  }
})

test_that("nothing is integrated when the cutoff is at least the EHH at the core", {
  # selscan integrates while EHH > cutoff: with cutoff = 1, iHS (where EHH
  # starts at 1) never takes a step, so all integrals are 0
  H <- sim_haplotypes(24, 30, n_founders = 3, seed = 81)
  loci <- sim_loci(30, seed = 82)
  for (phased in c(TRUE, FALSE)) {
    for (trunc_ok in c(FALSE, TRUE)) {
      args <- list(cutoff = 1, trunc_ok = trunc_ok)
      res <- expect_single_matches_ref(H, loci, phased, "ihs", args)
      expect_true(all(res$status %in%
        c("not_core", "zero_ihh", "hets", "too_few")))
      expect_true(any(res$status == "zero_ihh"))
      expect_xp_matches_ref(H, loci, 5, phased, "xpehh", args)
    }
  }
})

test_that("unphased cores with too many heterozygotes are skipped", {
  # As in selscan, an unphased core is skipped (status "hets") when its
  # frequency of heterozygotes is above 1 - maf. At locus 15, 8 of the 10
  # individuals are heterozygous and the minor allele frequency is 0.5: it
  # is skipped with maf = 0.3 (0.8 > 0.7), and scored with maf = 0.1
  H <- sim_haplotypes(20, 30, n_founders = 3, seed = 83)
  H[, 15] <- c(rep(c(0L, 1L), 8), 1L, 1L, 0L, 0L)
  loci <- sim_loci(30, seed = 84)
  for (stat in c("ihs", "nsl")) {
    res <- expect_single_matches_ref(H, loci, FALSE, stat, list(maf = 0.3))
    expect_identical(as.character(res$status[15]), "hets")
    res <- expect_single_matches_ref(H, loci, FALSE, stat, list(maf = 0.1))
    expect_false(res$status[15] %in% c("hets", "not_core"))
  }
})

test_that("the kernel accepts tasks without individuals", {
  # not reachable from the exported functions (an empty sample has no core
  # loci), but the kernel must not write out of bounds (it used to write
  # through a null pointer when a core was flagged)
  H <- sim_haplotypes(4, 5, seed = 91)
  loci <- sim_loci(5, seed = 92)
  x <- edge_gt(H, loci)
  fbm <- .get_fbm(x)
  task <- list(
    rows = integer(0), pop = integer(0), cols = 1:5,
    pos = as.numeric(loci$position), gpos = loci$genetic_dist,
    is_core = rep(TRUE, 5)
  )
  for (xp in c(FALSE, TRUE)) {
    for (phased in c(TRUE, FALSE)) {
      params <- list(
        stat = 0L, phased = phased, cutoff = 0.05, max_extend = 1e6,
        gap_scale = 20000, max_gap = 2e5, trunc_ok = TRUE, alt = FALSE,
        maf = 0.05, xp = xp
      )
      res <- ehh_scan_cpp(fbm, list(task), .lut_phased(), .lut_unphased(fbm),
        params,
        n_cores = 1L
      )
      expect_true(all(res[[1]]$status == 0L))
      expect_true(all(is.na(res[[1]]$values)))
    }
  }
})

# random loci on 1-3 chromosomes, with adjacent positions, big gaps and
# flat stretches of the genetic map (but at least one genetic step per
# chromosome, as chromosomes without a map are refused)
rand_edge_loci <- function(n_loci) {
  chrom <- sort(sample(seq_len(sample(1:3, 1)), n_loci, replace = TRUE))
  chrom <- match(chrom, unique(chrom))
  pos <- gpos <- numeric(n_loci)
  for (ch in unique(chrom)) {
    i <- which(chrom == ch)
    steps <- sample(c(1, 2, 50, 1000, 5000, 30000, 250000), length(i),
      replace = TRUE, prob = c(0.1, 0.1, 0.2, 0.3, 0.2, 0.05, 0.05)
    )
    pos[i] <- cumsum(steps) + sample(1:1000, 1)
    gpos[i] <- cumsum(steps / 1e6 * sample(c(0, 0.5, 1, 2), length(i),
      replace = TRUE
    ))
    if (length(i) > 1 && max(gpos[i]) == min(gpos[i])) {
      gpos[i[length(i)]] <- gpos[i[length(i)]] + 0.001
    }
  }
  if (all(gpos == 0)) gpos[n_loci] <- 0.01 * n_loci
  edge_loci(pos, chrom = chrom, gpos = gpos)
}

# random haplotypes: independent loci, mosaics of a few founders, or a
# few distinct haplotypes (many ties)
rand_edge_haps <- function(n_hap, n_loci) {
  type <- sample(1:3, 1)
  if (type == 1 || n_loci < 2) {
    H <- matrix(as.integer(stats::runif(n_hap * n_loci) < stats::runif(1)),
      n_hap, n_loci
    )
  } else if (type == 2) {
    H <- sim_haplotypes(n_hap, n_loci,
      n_founders = sample(2:5, 1),
      switch_rate = stats::runif(1, 0, 0.3),
      mut_rate = stats::runif(1, 0, 0.05), seed = sample.int(1e6, 1)
    )
  } else {
    f <- matrix(as.integer(stats::runif(3 * n_loci) < 0.5), 3, n_loci)
    H <- f[sample(1:3, n_hap, replace = TRUE), , drop = FALSE]
    mut <- matrix(stats::runif(n_hap * n_loci) < 0.02, n_hap, n_loci)
    H[mut] <- 1L - H[mut]
  }
  H
}

rand_edge_args <- function(stat) {
  snp <- stat %in% c("nsl", "xpnsl")
  args <- list(
    gap_scale = sample(c(1, 1000, 20000), 1),
    max_gap = sample(c(1, 100, 50000, 2e5, 1e7), 1),
    trunc_ok = stats::runif(1) < 0.5,
    alt = stats::runif(1) < 0.3,
    max_extend = if (snp) {
      sample(c(-1, 0, 0.5, 1, 2, 3, 7.3, 100, 1e10), 1)
    } else {
      sample(c(-1, 0, 0.5, 1000, 1500.5, 20000, 1e6, 1e12), 1)
    }
  )
  # (alt is drawn for iHH12 too, so that the draws of the other statistics
  # do not depend on the statistics sampled before them)
  if (stat == "ihh12") args$alt <- NULL
  if (stat != "nsl") args$cutoff <- sample(c(0, 0.05, 0.2, 0.5, 0.9, 1), 1)
  if (stat %in% c("ihs", "xpehh", "ihh12")) {
    args$map <- sample(c("genetic", "physical"), 1)
  }
  if (stat %in% c("ihs", "nsl", "ihh12")) {
    args$maf <- sample(c(0, 0.05, 0.1, 0.2, 0.3, 0.45), 1)
    args$keep_low_freq <- stats::runif(1) < 0.3
  }
  args
}

test_that("random small datasets and parameters match the reference", {
  set.seed(2026)
  for (it in 1:30) {
    stat <- sample(c("ihs", "nsl", "xpehh", "xpnsl"), 1)
    phased <- stats::runif(1) < 0.5
    n_loci <- sample(c(1, 2, 3, 5, 10, 20, 30), 1)
    loci <- rand_edge_loci(n_loci)
    if (stat %in% c("ihs", "nsl")) {
      # sometimes grouped, with a second group of 1 to 3 individuals
      n_ind <- sample(c(1, 2, 3, 5, 10, 25), 1)
      n_other <- if (stats::runif(1) < 0.3) sample(1:3, 1) else 0
      H <- rand_edge_haps(2 * (n_ind + n_other), n_loci)
      pops <- rep(c("g1", "g2"), c(n_ind, n_other))
      x <- edge_gt(H, loci, pops = pops)
      group <- if (n_other > 0) "g1" else NULL
      for (k in 1:3) {
        expect_single_matches_ref(H, loci, phased, stat, rand_edge_args(stat),
          pops = pops, group = group, x = x
        )
      }
    } else {
      n_a <- sample(c(1, 2, 3, 6), 1)
      n_b <- sample(c(1, 2, 3, 6), 1)
      H <- rand_edge_haps(2 * (n_a + n_b), n_loci)
      pops <- rep(c("a", "b"), c(n_a, n_b))
      x <- dplyr::group_by(edge_gt(H, loci, pops = pops), population)
      for (k in 1:3) {
        expect_xp_matches_ref(H, loci, n_a, phased, stat,
          rand_edge_args(stat),
          x = x
        )
      }
    }
  }
})

test_that("random small datasets and parameters match the reference for iHH12", {
  # (a separate stream of random numbers, so that adding iHH12 does not
  # change the datasets of the test above; fewer datasets, each with more
  # parameter sets, as building the gen_tibbles takes most of the time)
  set.seed(2027)
  for (it in 1:10) {
    n_loci <- sample(c(1, 2, 3, 5, 10, 20, 30), 1)
    loci <- rand_edge_loci(n_loci)
    # sometimes grouped, with a second group of 1 to 3 individuals
    n_ind <- sample(c(1, 2, 3, 5, 10, 25), 1)
    n_other <- if (stats::runif(1) < 0.3) sample(1:3, 1) else 0
    H <- rand_edge_haps(2 * (n_ind + n_other), n_loci)
    pops <- rep(c("g1", "g2"), c(n_ind, n_other))
    x <- edge_gt(H, loci, pops = pops)
    group <- if (n_other > 0) "g1" else NULL
    for (k in 1:6) {
      expect_ihh12_matches_edge_ref(H, loci, rand_edge_args("ihh12"),
        pops = pops, group = group, x = x
      )
    }
  }
})

test_that("the kernel refuses invalid tasks with a clean error", {
  # the R code always builds valid tasks; the kernel validates them anyway
  # (the standalone program gensel shares the same code), rather than
  # reading out of bounds
  H <- sim_haplotypes(4, 5, seed = 93)
  loci <- sim_loci(5, seed = 94)
  x <- edge_gt(H, loci)
  fbm <- .get_fbm(x)
  good <- list(
    rows = 1:2, pop = c(0L, 1L), cols = 1:5,
    pos = as.numeric(loci$position), gpos = loci$genetic_dist,
    is_core = rep(TRUE, 5)
  )
  params <- list(
    stat = 0L, phased = TRUE, cutoff = 0.05, max_extend = 1e6,
    gap_scale = 20000, max_gap = 2e5, trunc_ok = TRUE, alt = FALSE,
    maf = 0.05, xp = FALSE
  )
  params_xp <- params
  params_xp$xp <- TRUE
  run <- function(tasks, params) {
    ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm), params,
      n_cores = 1L
    )
  }
  with_field <- function(name, value) {
    task <- good
    task[[name]] <- value
    list(task)
  }
  expect_type(run(list(good), params), "list")
  expect_type(run(list(good), params_xp), "list")
  expect_error(
    run(with_field("pos", good$pos[1:4]), params),
    "inconsistent lengths in task 1"
  )
  expect_error(
    run(c(list(good), with_field("gpos", good$gpos[1:4])), params),
    "inconsistent lengths in task 2"
  )
  expect_error(
    run(with_field("is_core", rep(TRUE, 6)), params),
    "inconsistent lengths in task 1"
  )
  for (rows in list(c(1L, 99L), c(1L, 0L), c(1L, NA_integer_))) {
    expect_error(run(with_field("rows", rows), params),
      "row index out of bounds"
    )
  }
  for (cols in list(c(1:4, 99L), c(1:4, NA_integer_), c(1:4, 0L))) {
    expect_error(run(with_field("cols", cols), params),
      "column index out of bounds"
    )
  }
  # XP statistics need one population (0 or 1) per row
  for (pop in list(0L, c(0L, 1L, 1L), c(0L, 2L), c(0L, -1L))) {
    expect_error(run(with_field("pop", pop), params_xp), "pop")
  }
  # iHH12 is only defined for phased data and a single population (unphased
  # dosages in its two-allele PBWT would write out of bounds)
  params_ihh12 <- params
  params_ihh12$stat <- 2L
  expect_type(run(list(good), params_ihh12), "list")
  params_ihh12$phased <- FALSE
  expect_error(run(list(good), params_ihh12), "only defined for phased data")
  params_ihh12$phased <- TRUE
  params_ihh12$xp <- TRUE
  expect_error(run(list(good), params_ihh12), "single population")
  params_bad <- params
  params_bad$stat <- 3L
  expect_error(run(list(good), params_bad), "stat should be 0")
})

test_that("a missing genotype is reported for the right task", {
  # the error flag of a task is set by both of its sweeps and by the
  # parallel chunks of each sweep, so it must not be a plain shared int
  n_loci <- 60
  set.seed(97)
  H <- matrix(0L, 8, n_loci)
  # individuals 1 and 2 are never homozygous for the alternate allele
  # (byte 2), individuals 3 and 4 are
  H[1, ] <- sample(0:1, n_loci, replace = TRUE)
  H[3, ] <- sample(0:1, n_loci, replace = TRUE)
  H[5, ] <- H[6, ] <- sample(0:1, n_loci, replace = TRUE)
  H[7, ] <- H[8, ] <- sample(0:1, n_loci, replace = TRUE)
  loci <- sim_loci(n_loci, seed = 98)
  x <- edge_gt(H, loci)
  fbm <- .get_fbm(x)
  task_of <- function(rows) {
    list(
      rows = rows, pop = rep(0:1, length.out = length(rows)),
      cols = seq_len(n_loci), pos = as.numeric(loci$position),
      gpos = loci$genetic_dist, is_core = rep(TRUE, n_loci)
    )
  }
  params <- list(
    stat = 0L, phased = TRUE, cutoff = 0.05, max_extend = 1e6,
    gap_scale = 20000, max_gap = 2e5, trunc_ok = TRUE, alt = FALSE,
    maf = 0.05, xp = FALSE, min_chunk = 3L
  )
  tasks <- list(task_of(1:2), task_of(3:4))
  lut <- .lut_phased()
  # (also with the packed input, where the missing genotypes are a mask of
  # the columns that have any: task 1 alone reads none of them)
  for (packed in c(FALSE, TRUE)) {
    for (n_cores in c(1L, 4L)) {
      run <- function(tasks, lut) {
        ehh_scan_cpp(fbm, tasks, lut, .lut_unphased(fbm), params, n_cores,
          packed = packed
        )
      }
      expect_type(run(tasks, lut), "list")
      # byte 2 (1|1) now decodes to a missing genotype: only task 2 reads it
      bad_lut <- lut
      bad_lut[3, ] <- NA_integer_
      expect_error(run(tasks, bad_lut), "missing genotypes found in task 2")
      expect_identical(run(tasks[1], bad_lut), run(tasks[1], lut))
    }
  }
})

test_that("a missing genotype is reported by every kind of sweep", {
  # The R functions refuse loci with missing genotypes before calling the
  # kernel, but the kernel checks every column it decodes (as gensel relies
  # on): in the single-population (phased and unphased), XP (phased and
  # unphased) and iHH12 sweeps, and in the pass that brings the PBWT to the
  # first locus of each chunk of a sweep split between threads. With 4
  # threads, 2 tasks (4 sweeps) and min_chunk = 3, each sweep of the 60
  # loci is split into 4 chunks: a missing genotype at locus 2, 30 or 59 is
  # read in the first, a middle or the last chunk of one sweep (for the
  # last chunk, only by the chunk itself), and in the opposite chunk of the
  # other sweep
  n_loci <- 60
  H <- sim_haplotypes(8, n_loci, seed = 99)
  loci <- sim_loci(n_loci, seed = 100)
  task_of <- function(rows) {
    list(
      rows = rows, pop = c(0L, 1L), cols = seq_len(n_loci),
      pos = as.numeric(loci$position), gpos = loci$genetic_dist,
      is_core = rep(TRUE, n_loci)
    )
  }
  tasks <- list(task_of(1:2), task_of(3:4))
  configs <- list(
    list(stat = 0L, phased = TRUE, xp = FALSE),
    list(stat = 0L, phased = FALSE, xp = FALSE),
    list(stat = 0L, phased = TRUE, xp = TRUE),
    list(stat = 1L, phased = FALSE, xp = TRUE),
    list(stat = 2L, phased = TRUE, xp = FALSE)
  )
  run <- function(x, config, n_cores) {
    fbm <- .get_fbm(x)
    params <- c(config, list(
      cutoff = 0.05, max_extend = 1e6, gap_scale = 20000, max_gap = 2e5,
      trunc_ok = TRUE, alt = FALSE, maf = 0.05, min_chunk = 3L
    ))
    ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm), params,
      n_cores = n_cores, packed = packed
    )
  }
  x <- edge_gt(H, loci)
  # the first haplotype of individual 3 (in task 2) is missing (byte 3)
  x_na <- lapply(c(2, 30, 59), function(locus) {
    H[5, locus] <- NA
    edge_gt(H, loci)
  })
  # (with the bytes, and with the packed input)
  for (packed in c(FALSE, TRUE)) {
    for (config in configs) {
      for (n_cores in c(1L, 4L)) {
        expect_type(run(x, config, n_cores), "list")
        for (xi in x_na) {
          expect_error(run(xi, config, n_cores),
            "missing genotypes found in task 2; EHH-based statistics require",
            fixed = TRUE
          )
        }
      }
    }
  }
})

test_that("the PBWT update gives the same results from packed alleles", {
  # With very many haplotypes (ScanParams::pack_min, 32,768 by default) the
  # update of phased data reads the alleles from one bit each instead of
  # one byte. pack_min = 0 takes that path with any number of haplotypes:
  # every phased statistic then gives the same values and statuses as with
  # the bytes (pack_min above the number of haplotypes), on one thread and
  # in chunks. 150 haplotypes: more than two 64-bit words, the last partial
  n_loci <- 120
  H <- sim_haplotypes(150, n_loci, seed = 201)
  loci <- sim_loci(n_loci, seed = 202)
  x <- edge_gt(H, loci)
  fbm <- .get_fbm(x)
  tasks <- list(list(
    rows = 1:75, pop = rep(0:1, length.out = 75), cols = seq_len(n_loci),
    pos = as.numeric(loci$position), gpos = loci$genetic_dist,
    is_core = rep(TRUE, n_loci)
  ))
  configs <- list(
    list(stat = 0L, xp = FALSE), list(stat = 1L, xp = FALSE),
    list(stat = 2L, xp = FALSE), list(stat = 0L, xp = TRUE)
  )
  for (config in configs) {
    for (n_cores in c(1L, 4L)) {
      run <- function(pack_min) {
        params <- c(config, list(
          phased = TRUE, cutoff = 0.05, max_extend = 1e6, gap_scale = 20000,
          max_gap = 2e5, trunc_ok = TRUE, alt = FALSE, maf = 0.05,
          min_chunk = 10L, pack_min = pack_min
        ))
        ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm), params,
          n_cores = n_cores
        )
      }
      expect_identical(run(0L), run(1000L))
    }
  }
})

test_that("the packed input gives the results of the bytes, on every path", {
  # The genotypes packed two bits per individual (ehh::PackedGenotypeMatrix,
  # the input of gensel; ehh_scan_cpp(packed = TRUE) packs the FBM) must
  # give exactly the values and statuses of the bytes: for every kind of
  # sweep, phased and unphased; for tasks whose rows are one run starting at
  # a word (rows 1-75: bits 0-149), one run starting inside a word (rows
  # 6-70), and scattered rows in any order (copied run by run); with the
  # PBWT update reading the bits (pack_min = 0) or bytes expanded from them
  # (pack_min above the number of haplotypes); on one thread and in chunks;
  # and on every vector path of the expansion (scalar, SSE2, AVX2). Some
  # neighbouring loci are identical, or complementary, so that the reuse of
  # neighbouring cores compares the packed alleles; the XP populations
  # alternate with period 3, so that a wrong order of the haplotypes within
  # a word of bits is not the same relabelling in every population
  on.exit(ehh_simd_level_cpp(-1L, FALSE), add = TRUE)
  n_loci <- 120
  H <- sim_haplotypes(150, n_loci, seed = 211)
  for (j in c(20, 50, 90)) {
    H[, j + 1] <- H[, j]
    H[, j + 2] <- 1L - H[, j]
    H[, j + 3] <- H[, j]
    H[, j + 4] <- 1L - H[, j]
  }
  # and near-repeats: the complement of a locus j0, then a copy of that,
  # except for two haplotypes of the last word of bits of the first task
  # (haplotypes 129-150), swapped so that the allele counts still match
  # (the comparison must read that word too); j0 is the first locus from
  # 95 on with both alleles among those haplotypes
  near <- function(v) {
    i <- 128 + which(v[129:150] == 1L)[1]
    k <- 128 + which(v[129:150] == 0L)[1]
    v[c(i, k)] <- v[c(k, i)]
    v
  }
  j0 <- 94 + which(apply(H[129:150, 95:115], 2, function(v) {
    length(unique(v)) == 2
  }))[1]
  H[, j0 + 1] <- near(1L - H[, j0])
  H[, j0 + 2] <- near(H[, j0 + 1])
  # loci where most individuals are homozygous for the reference allele,
  # eight (spread out) for the alternative and two heterozygous: the update
  # of unphased genotypes moves the blocks of individuals of the common
  # genotype whole, and must carry the divergences across them to the next
  # individual of each other genotype
  for (j in seq(60, 84, by = 4)) {
    hom <- (j + 9 * seq_len(8)) %% 75 + 1
    het <- setdiff(seq_len(75), hom)[c(3, 40)]
    H[, j] <- 0L
    H[c(2 * hom - 1, 2 * hom), j] <- 1L
    H[2 * het, j] <- 1L
  }
  loci <- sim_loci(n_loci, seed = 212)
  x <- edge_gt(H, loci)
  fbm <- .get_fbm(x)
  task_of <- function(rows) {
    list(
      rows = rows, pop = as.integer(seq_along(rows) %% 3 == 0),
      cols = seq_len(n_loci), pos = as.numeric(loci$position),
      gpos = loci$genetic_dist, is_core = rep(TRUE, n_loci)
    )
  }
  scattered <- c(40:75, 1:20, seq(21, 39, by = 2), c(38, 36, 34))
  tasks <- list(task_of(1:75), task_of(6:70), task_of(scattered))
  configs <- list(
    list(stat = 0L, phased = TRUE, xp = FALSE),
    list(stat = 1L, phased = TRUE, xp = FALSE),
    list(stat = 2L, phased = TRUE, xp = FALSE),
    list(stat = 0L, phased = TRUE, xp = TRUE),
    list(stat = 0L, phased = FALSE, xp = FALSE),
    list(stat = 1L, phased = FALSE, xp = TRUE)
  )
  run <- function(config, pack_min, n_cores, packed) {
    params <- c(config, list(
      cutoff = 0.05, max_extend = 1e6, gap_scale = 20000, max_gap = 2e5,
      trunc_ok = TRUE, alt = FALSE, maf = 0.05, min_chunk = 10L,
      pack_min = pack_min
    ))
    ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm), params,
      n_cores = n_cores, packed = packed
    )
  }
  for (config in configs) {
    for (n_cores in c(1L, 4L)) {
      ehh_simd_level_cpp(-1L, FALSE)
      ref <- run(config, 1000L, n_cores, FALSE)
      for (level in 0:2) {
        ehh_simd_level_cpp(level, FALSE)
        for (pack_min in c(0L, 1000L)) {
          expect_identical(run(config, pack_min, n_cores, TRUE), ref,
            info = paste(config$stat, config$phased, config$xp, n_cores,
              level, pack_min)
          )
        }
      }
    }
  }
  # Missing genotypes whose bits of the missing mask (one per row) are
  # copied across a word: individual 66 (row 65) in tasks whose runs cross
  # bit 64 from bits 5 and 39, and individual 65 (row 64) in a task of rows
  # 60-64, whose 5 bits end exactly one bit into the next word. Each task
  # alone must stop with the error, with both inputs
  H_na <- H
  H_na[2 * 65 - 1, 50] <- NA
  H_na[2 * 66, 51] <- NA
  fbm_na <- .get_fbm(edge_gt(H_na, loci))
  params <- list(
    stat = 0L, phased = TRUE, xp = FALSE, cutoff = 0.05, max_extend = 1e6,
    gap_scale = 20000, max_gap = 2e5, trunc_ok = TRUE, alt = FALSE,
    maf = 0.05, min_chunk = 10L
  )
  for (rows in list(6:70, scattered, 61:65)) {
    for (packed in c(FALSE, TRUE)) {
      expect_error(
        ehh_scan_cpp(fbm_na, list(task_of(rows)), .lut_phased(),
          .lut_unphased(fbm_na), params,
          n_cores = 1L, packed = packed
        ),
        "missing genotypes found in task 1"
      )
    }
  }
})
