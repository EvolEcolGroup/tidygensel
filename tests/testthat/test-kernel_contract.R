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
  gen_tibble_phased(H, indiv_meta = indiv, loci = loci, quiet = TRUE)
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
    # (and are scored, or have too many hets: the test is not vacuous)
    scored <- setdiff(poly, if (!case$phased) het)
    expect_true(all(st[scored, ] == 1L), label = label)
  }
})

test_that("all-heterozygous unphased cores follow the rule of hets", {
  # both alleles are present: a single-population core with too many hets
  # when maf > 0 (as in selscan 2.0) and scored when maf = 0; for XP, the
  # pooled sample does not segregate (one genotype), so it is not a core
  n_loci <- 30
  H <- sim_haplotypes(20, n_loci, seed = 32)
  het <- 12
  H[, het] <- rep(0:1, 10)
  x <- contract_gt(H)
  task <- list(contract_task(x, TRUE))
  for (stat in 0:1) {
    res <- contract_run(x, task, contract_params(stat, phased = FALSE))
    expect_identical(res[[1]]$status[het, ], c(4L, 4L))
    res <- contract_run(x, task, contract_params(stat,
      phased = FALSE,
      maf = 0
    ))
    expect_identical(res[[1]]$status[het, ], c(1L, 1L))
    expect_true(all(is.finite(res[[1]]$values[het, ])))
    task_xp <- list(contract_task(x, TRUE, pop = rep(0:1, each = 5)))
    res <- contract_run(x, task_xp, contract_params(stat,
      phased = FALSE,
      xp = TRUE
    ))
    expect_identical(res[[1]]$status[het, ], c(0L, 0L))
  }
})
