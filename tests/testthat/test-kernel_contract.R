# The contract of the C++ kernel (src/ehh_core.h), checked by calling the R
# wrapper ehh_scan_cpp() directly, as the standalone program gensel calls
# the kernel. The exported functions never reach these cases (they check
# their arguments and choose the core loci themselves), but the kernel must
# still behave as its header says.

# a phased gen_tibble of one chromosome, with loci 1 kb apart
contract_gt <- function(H) {
  n_loci <- ncol(H)
  loci <- data.frame(
    name = paste0("l", seq_len(n_loci)), chromosome = 1,
    position = as.integer(1000 * seq_len(n_loci)),
    genetic_dist = seq_len(n_loci) / 1000,
    allele_ref = "A", allele_alt = "T"
  )
  indiv <- data.frame(
    id = paste0("ind", seq_len(nrow(H) / 2)), population = "pop1"
  )
  tidypopgen::gen_tibble(H,
    indiv_meta = indiv, loci = loci, phased = TRUE, quiet = TRUE
  )
}

# the parameters of ehh_scan_cpp() (trunc_ok, so that every core is scored)
contract_params <- function(stat = 0L, phased = TRUE, xp = FALSE, ...) {
  p <- list(
    stat = stat, phased = phased,
    cutoff = if (stat == 1L && !xp) 0 else 0.05,
    max_extend = if (stat == 1L) 100 else 1e6, gap_scale = 20000,
    max_gap = 2e5, trunc_ok = TRUE, alt = FALSE, maf = 0.05, xp = xp
  )
  utils::modifyList(p, list(...))
}

# one task with all the individuals and all the loci of x (fields can be
# replaced through ...)
contract_task <- function(x, is_core = TRUE, pop = integer(0), ...) {
  loci <- tidypopgen::show_loci(x)
  n_loci <- nrow(loci)
  task <- list(
    rows = vctrs::vec_data(x$genotypes), pop = as.integer(pop),
    cols = seq_len(n_loci), pos = as.numeric(loci$position),
    gpos = as.numeric(loci$genetic_dist),
    is_core = rep_len(as.logical(is_core), n_loci)
  )
  utils::modifyList(task, list(...))
}

contract_run <- function(x, tasks, params, n_cores = 1L) {
  fbm <- .get_fbm(x)
  ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm), params,
    n_cores = n_cores
  )
}

test_that("cores that do not segregate are skipped, with status 0", {
  # the kernel used to score a single-population core where one allele is
  # absent (status ok, with meaningless values), while XP skipped it
  n_loci <- 30
  H <- sim_haplotypes(20, n_loci, n_founders = 10, seed = 31)
  H[, 8] <- 0L
  H[, 15] <- 1L
  # every individual heterozygous: haplotypes 2i - 1 and 2i differ
  H[, 22] <- rep(0:1, 10)
  x <- contract_gt(H)
  poly <- which(colSums(H) > 0 & colSums(H) < nrow(H))
  mono <- setdiff(seq_len(n_loci), poly)
  het <- which(colSums(haps_to_genotypes(H) == 1L) == nrow(H) / 2)
  expect_equal(c(mono[mono %in% c(8, 15)], het), c(8, 15, 22))
  cases <- list(
    list(stat = 0L, phased = TRUE), list(stat = 1L, phased = TRUE),
    list(stat = 2L, phased = TRUE), list(stat = 0L, phased = FALSE),
    list(stat = 1L, phased = FALSE),
    list(stat = 0L, phased = TRUE, xp = TRUE),
    list(stat = 1L, phased = FALSE, xp = TRUE)
  )
  for (case in cases) {
    params <- do.call(contract_params, case)
    pop <- if (isTRUE(case$xp)) rep(0:1, each = 5) else integer(0)
    all_cores <- contract_run(x, list(contract_task(x, TRUE, pop)), params)
    poly_cores <- contract_run(
      x, list(contract_task(x, seq_len(n_loci) %in% poly, pop)), params
    )
    label <- paste(names(case), unlist(case), collapse = " ")
    st <- all_cores[[1]]$status
    expect_true(all(st[mono, ] == 0L), label = label)
    expect_true(all(is.na(all_cores[[1]]$values[mono, ])), label = label)
    # the other loci do not depend on them
    expect_identical(all_cores, poly_cores, label = label)
    # (and are scored, have too many hets, or have too few haplotypes or
    # homozygous individuals of an allele, i.e. fewer than 2, for
    # single-population iHS and nSL: the test is not vacuous)
    few <- integer(0)
    if (!isTRUE(case$xp) && case$stat != 2L) {
      G <- haps_to_genotypes(H)
      few <- if (case$phased) {
        which(colSums(H == 1L) < 2 | colSums(H == 0L) < 2)
      } else {
        which(colSums(G == 2L) < 2 | colSums(G == 0L) < 2)
      }
      few <- setdiff(intersect(few, poly), if (!case$phased) het)
      expect_gt(length(few), 0)
      expect_true(all(st[few, ] == 5L), label = label)
    }
    scored <- setdiff(poly, c(if (!case$phased) het, few))
    expect_true(all(st[scored, ] == 1L), label = label)
  }
})

test_that("all-heterozygous unphased cores follow the rule of hets", {
  # both alleles are present: a single-population core with too many hets
  # when maf > 0 (as in selscan 2.0) and, without homozygous individuals,
  # too few of them when maf = 0, even with alt (selscan 2.0 scores it); for
  # XP, the pooled sample does not segregate (one genotype), so it is not a
  # core
  n_loci <- 30
  H <- sim_haplotypes(20, n_loci, seed = 32)
  het <- 12
  H[, het] <- rep(0:1, 10)
  x <- contract_gt(H)
  task <- list(contract_task(x, TRUE))
  for (stat in 0:1) {
    res <- contract_run(x, task, contract_params(stat, phased = FALSE))
    expect_identical(res[[1]]$status[het, ], c(4L, 4L))
    for (alt in c(FALSE, TRUE)) {
      res <- contract_run(x, task, contract_params(stat,
        phased = FALSE,
        maf = 0, alt = alt
      ))
      expect_identical(res[[1]]$status[het, ], c(5L, 5L))
      expect_true(all(is.na(res[[1]]$values[het, ])))
    }
    task_xp <- list(contract_task(x, TRUE, pop = rep(0:1, each = 5)))
    res <- contract_run(x, task_xp, contract_params(stat,
      phased = FALSE,
      xp = TRUE
    ))
    expect_identical(res[[1]]$status[het, ], c(0L, 0L))
  }
})

test_that("the kernel refuses parameters that are not numbers in range", {
  # the R wrappers and gensel check them first, with their own (stricter)
  # rules; the kernel used to run with them (a NaN max_extend for nSL was
  # undefined behaviour, a NaN cutoff never stopped the extension)
  H <- sim_haplotypes(8, 10, seed = 33)
  x <- contract_gt(H)
  task <- list(contract_task(x, TRUE))
  task_xp <- list(contract_task(x, TRUE, pop = rep(0:1, each = 2)))
  run <- function(...) {
    params <- contract_params(...)
    contract_run(x, if (params$xp) task_xp else task, params)
  }
  cases <- list(
    list(stat = 0L), list(stat = 1L), list(stat = 2L),
    list(stat = 0L, phased = FALSE), list(stat = 1L, xp = TRUE)
  )
  for (case in cases) {
    r <- function(...) do.call(run, c(case, list(...)))
    expect_type(r(), "list")
    expect_error(r(max_extend = NaN), "max_extend should be")
    for (v in c(0, -1, NaN)) {
      expect_error(r(gap_scale = v), "gap_scale should be")
    }
    for (v in c(NaN, -0.1, 1.5)) {
      expect_error(r(cutoff = v), "cutoff should be")
    }
    expect_error(r(max_gap = NaN), "max_gap should be")
    # the limits, and infinite values, are accepted
    for (v in list(
      list(cutoff = 0), list(cutoff = 1), list(max_extend = Inf),
      list(max_extend = -Inf), list(max_extend = 0), list(gap_scale = Inf),
      list(max_gap = Inf), list(max_gap = -1)
    )) {
      expect_type(do.call(r, v), "list")
    }
  }
  # maf is used (and checked) only for unphased iHS and nSL
  for (v in c(NaN, -0.1, 0.6)) {
    expect_error(run(phased = FALSE, maf = v), "maf should be")
    expect_error(run(stat = 1L, phased = FALSE, maf = v), "maf should be")
    expect_type(run(maf = v), "list")
    expect_type(run(stat = 2L, maf = v), "list")
    expect_type(run(phased = FALSE, xp = TRUE, maf = v), "list")
  }
  for (v in c(0, 0.5)) expect_type(run(phased = FALSE, maf = v), "list")
})

test_that("the kernel refuses positions that are not finite or decrease", {
  H <- sim_haplotypes(8, 10, seed = 34)
  x <- contract_gt(H)
  pos <- 1000 * (1:10)
  gpos <- (1:10) / 1000
  run <- function(params, ..., pop = if (params$xp) rep(0:1, each = 2)) {
    contract_run(x, list(contract_task(x, TRUE, pop = pop, ...)), params)
  }
  bad_pos <- list(
    replace(pos, 3, NaN), replace(pos, 3, Inf), replace(pos, 10, -Inf),
    replace(pos, 5, 500), rev(pos)
  )
  bad_gpos <- list(replace(gpos, 3, NA), replace(gpos, 1, -Inf),
    replace(gpos, 5, 0))
  for (params in list(
    contract_params(0L), contract_params(1L), contract_params(2L),
    contract_params(0L, phased = FALSE), contract_params(0L, xp = TRUE),
    contract_params(1L, xp = TRUE)
  )) {
    for (b in bad_pos) {
      expect_error(run(params, pos = b), "^pos should be")
    }
    # duplicated positions are allowed
    expect_type(run(params, pos = replace(pos, 4, pos[3])), "list")
    expect_type(run(params, gpos = replace(gpos, 4, gpos[3])), "list")
    # genetic positions are ignored by nSL and XP-nSL (stat 1)
    for (b in bad_gpos) {
      if (params$stat == 1L) {
        expect_type(run(params, gpos = b), "list")
      } else {
        expect_error(run(params, gpos = b), "^gpos should be")
      }
    }
  }
  # the message names the task
  tasks <- list(contract_task(x, TRUE), contract_task(x, TRUE, pos = rev(pos)))
  expect_error(
    contract_run(x, tasks, contract_params(0L)),
    "pos should be finite and non-decreasing in task 2"
  )
})
