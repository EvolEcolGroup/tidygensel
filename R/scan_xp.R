#' Cross-population EHH (XP-EHH) and XP-nSL
#'
#' `loci_xpehh()` computes the cross-population extended haplotype
#' homozygosity (XP-EHH, Sabeti et al. 2007) and `loci_xpnsl()` its
#' SNP-based equivalent (XP-nSL, Szpiech et al. 2021) at each locus,
#' comparing population `pop_a` to the reference population `pop_b`, for
#' phased haplotypes or, as in selscan 2.0 (Szpiech 2024), unphased multilocus
#' genotypes. The definitions follow selscan (Rahman et al. 2026).
#'
#' @details
#' For each core, EHH of all haplotypes of each population is integrated
#' outwards (from the homozygosity at the core itself) until the EHH of the
#' two populations pooled together decays to `cutoff`, giving `ihh_a` and
#' `ihh_b` (`sl_a` and `sl_b` for XP-nSL). The unstandardised score is
#' `log10(ihh_a / ihh_b)`, so that positive values suggest selection in
#' `pop_a`. Scores are standardised genome-wide, with the mean and standard
#' deviation of the unstandardised scores of all loci with a score (Rahman
#' et al. 2026, Eq. 15), in the `xpehh_std` (or `xpnsl_std`) column. This
#' includes the loci where `pop_a` carries only the derived allele
#' (`freq_a = 1`), which selscan's `norm --xpehh` and `--xpnsl` leave out,
#' as a side effect of using a single frequency bin `[0, 1)`: the standardised
#' scores can therefore differ slightly from selscan's (by up to 0.008 on
#' selscan's example data). Distances, gaps and truncation are handled as for [loci_ihs()]
#' (iHS for XP-EHH, nSL for XP-nSL, where each locus counts as a distance of
#' 1). All loci are used to build haplotypes (there is no filter on allele
#' frequency, as in selscan), and all loci that segregate in the two
#' populations pooled together are used as cores. Loci can not have missing
#' genotypes.
#'
#' @param .x a [`tidypopgen::gen_tibble`] grouped by population.
#' @param pop_a the name of the group of interest: its value in the grouping
#'   column, compared as a character string, as in the `group` column of
#'   [loci_ihs()]. `NA` is the group of the individuals whose value is `NA`
#'   (which `dplyr::group_by()` keeps as a group of its own).
#' @param pop_b the name of the reference group (as for `pop_a`). If `pop_a`
#'   and `pop_b` are both `NULL` and `.x` has exactly two groups, the first
#'   is used as `pop_a` and the second as `pop_b`.
#' @param cutoff value of the EHH of the two populations pooled together at
#'   which the extension stops (for both XP-EHH and XP-nSL).
#' @param max_extend maximum extension from the core, in bp for XP-EHH
#'   (default 1 Mb) and in loci for XP-nSL (default 100). Set to 0 or a
#'   negative value for no limit.
#' @param map for XP-EHH, either "genetic" (the default, using the
#'   `genetic_dist` column of the loci table) or "physical" (using the
#'   physical position in Mb, as selscan's `--pmap`).
#' @inheritParams loci_ihs
#' @returns A tibble with one row per locus, with columns `name`,
#'   `chromosome`, `position`, `freq_a` and `freq_b` (frequency of the
#'   alternate allele in each population), `ihh_a` and `ihh_b` (`sl_a` and
#'   `sl_b` for XP-nSL), the unstandardised (`xpehh`, `xpnsl`) and
#'   standardised (`xpehh_std`, `xpnsl_std`) scores, and `status` (see
#'   [loci_ihs()]).
#' @references
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#'
#' Sabeti PC, Varilly P, Fry B, et al. (2007) Genome-wide detection and
#' characterization of positive selection in human populations. Nature 449:
#' 913-918.
#'
#' Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a novel
#' haplotype-based scan for local adaptation to study high-altitude
#' adaptation in rhesus macaques. Evolution Letters 5: 408-421.
#'
#' Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
#' Bioinformatics 40: btae006.
#' @export
#' @examples
#' x <- example_phased_gt()
#' x <- dplyr::group_by(x, population)
#' xp <- loci_xpehh(x, pop_a = "pop1", pop_b = "pop2")
#' xp[xp$status == "ok", ]
loci_xpehh <- function(.x, pop_a = NULL, pop_b = NULL, cutoff = 0.05,
                       max_extend = 1e6, gap_scale = 20000, max_gap = 2e5,
                       trunc_ok = FALSE, alt = FALSE,
                       map = c("genetic", "physical"), phased = NULL,
                       n_cores = 1) {
  map <- match.arg(map)
  .scan_xp(.x,
    stat = "xpehh", pop_a = pop_a, pop_b = pop_b, cutoff = cutoff,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = alt, map = map, phased = phased,
    n_cores = n_cores
  )
}

#' @rdname loci_xpehh
#' @export
loci_xpnsl <- function(.x, pop_a = NULL, pop_b = NULL, cutoff = 0.05,
                       max_extend = 100, gap_scale = 20000, max_gap = 2e5,
                       trunc_ok = FALSE, alt = FALSE, phased = NULL,
                       n_cores = 1) {
  .scan_xp(.x,
    stat = "xpnsl", pop_a = pop_a, pop_b = pop_b, cutoff = cutoff,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = alt, map = "physical", phased = phased,
    n_cores = n_cores
  )
}

.scan_xp <- function(.x, stat, pop_a, pop_b, cutoff, max_extend, gap_scale,
                     max_gap, trunc_ok, alt, map, phased, n_cores) {
  .check_gen_tibble(.x)
  .check_number(cutoff, "cutoff", 0, 1)
  .check_number(max_extend, "max_extend")
  .check_number(gap_scale, "gap_scale", 1)
  .check_number(max_gap, "max_gap", 1)
  .check_flag(trunc_ok, "trunc_ok")
  .check_flag(alt, "alt")
  .check_n_cores(n_cores)
  if (!dplyr::is_grouped_df(.x)) {
    stop("`.x` should be grouped by population (see dplyr::group_by())",
      call. = FALSE
    )
  }
  phased <- .resolve_phased(.x, phased)
  rows_all <- .group_rows(.x)
  if (is.null(pop_a) && is.null(pop_b)) {
    if (length(rows_all) != 2) {
      stop("`.x` has ", length(rows_all), " groups: set `pop_a` and `pop_b`",
        call. = FALSE
      )
    }
    pop_a <- names(rows_all)[1]
    pop_b <- names(rows_all)[2]
  }
  if (is.null(pop_a) || is.null(pop_b) || length(pop_a) != 1 ||
    length(pop_b) != 1) {
    stop("`pop_a` and `pop_b` should each be the name of one group",
      call. = FALSE
    )
  }
  pop_a <- as.character(pop_a)
  pop_b <- as.character(pop_b)
  # groups are found with match(), as their keys can be NA (a grouping
  # column with NAs) or "", which can not be used to index by name
  ab <- match(c(pop_a, pop_b), names(rows_all))
  if (anyNA(ab)) {
    stop("`pop_a` and `pop_b` should be groups of `.x` (",
      paste(names(rows_all), collapse = ", "), ")",
      call. = FALSE
    )
  }
  if (ab[1] == ab[2]) {
    stop("`pop_a` and `pop_b` should be different groups", call. = FALSE)
  }
  rows_list <- rows_all[ab]
  # (empty groups exist with group_by(.drop = FALSE) and unused levels)
  empty <- lengths(rows_list) == 0
  if (any(empty)) {
    stop("group ", paste(c(pop_a, pop_b)[empty], collapse = " and "),
      " has no individuals",
      call. = FALSE
    )
  }
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x, genetic_dist = stat == "xpehh" && map == "genetic")
  gpos <- if (stat == "xpehh") .map_positions(loci, map) else loci$position

  if (length(rows_all) > 2) {
    # only count the alleles of the two populations (the counts of all the
    # groups take 16 bytes per locus and group), in the gen_tibble of their
    # individuals grouped as pop_a then pop_b
    idx <- dplyr::group_rows(.x)[ab]
    two <- dplyr::ungroup(.x)[c(idx[[1]], idx[[2]]), ]
    two <- dplyr::group_by(two, .tidygensel_pop = rep(1:2, lengths(idx)))
    counts <- .allele_counts(two, n_cores)
    rm(two)
    count_cols <- 1:2
  } else {
    counts <- .allele_counts(.x, n_cores)
    count_cols <- ab
  }
  n_alt <- counts$n_alt[, count_cols, drop = FALSE]
  n_valid <- counts$n_valid[, count_cols, drop = FALSE]
  rm(counts)
  freq <- list(n_alt[, 1] / n_valid[, 1], n_alt[, 2] / n_valid[, 2])
  # as in selscan, all loci are used to build haplotypes (loci that are
  # monomorphic in the pooled sample do not split haplotypes, but they
  # change the trapezoids of the integral), but only loci that segregate in
  # the pooled sample are cores
  pooled_alt <- n_alt[, 1] + n_alt[, 2]
  pooled_valid <- n_valid[, 1] + n_valid[, 2]
  is_core <- pooled_alt > 0 & pooled_alt < pooled_valid
  retained <- rep(TRUE, nrow(loci))
  n_missing <- 2 * sum(lengths(rows_list)) - pooled_valid
  if (any(n_missing > 0)) {
    stop(sum(n_missing > 0), " loci have missing ",
      "genotypes; EHH-based statistics require complete data (remove loci ",
      "with missing data, e.g. with ",
      "select_loci_if(loci_missingness(genotypes) == 0), or impute them)",
      call. = FALSE
    )
  }
  rm(n_alt, n_valid, pooled_alt, pooled_valid, n_missing)
  rows <- c(rows_list[[1]], rows_list[[2]])
  pop <- rep(c(0L, 1L), lengths(rows_list))
  tasks <- .chromosome_tasks(loci, retained,
    is_core = is_core, gpos = gpos,
    rows = rows, pop = pop
  )
  params <- list(
    stat = if (stat == "xpehh") 0L else 1L, phased = phased,
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok, alt = alt, maf = 0, xp = TRUE,
    min_chunk = .min_chunk()
  )
  res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
    params,
    n_cores = n_cores
  )
  task_loci <- lapply(tasks, `[[`, "loci_index")
  rm(tasks)
  vals <- matrix(NA_real_, nrow(loci), 4)
  status <- matrix(0L, nrow(loci), 2)
  for (i in seq_along(task_loci)) {
    li <- task_loci[[i]]
    vals[li, ] <- res[[i]]$values
    status[li, ] <- res[[i]]$status
    res[i] <- list(NULL)
  }
  ok <- status[, 1] == 1L & status[, 2] == 1L
  ihh_a <- vals[, 1] + vals[, 3]
  ihh_b <- vals[, 2] + vals[, 4]
  ihh_a[!ok] <- NA_real_
  ihh_b[!ok] <- NA_real_
  nonzero <- ok & ihh_a > 0 & ihh_b > 0
  score <- .log_ratio(ihh_a, ihh_b, nonzero)
  prefix <- if (stat == "xpehh") "ihh" else "sl"
  out <- tibble::tibble(
    name = loci$name,
    chromosome = loci$chromosome,
    position = loci$position,
    freq_a = freq[[1]],
    freq_b = freq[[2]]
  )
  out[[paste0(prefix, "_a")]] <- ihh_a
  out[[paste0(prefix, "_b")]] <- ihh_b
  out[[stat]] <- score
  out[[paste0(stat, "_std")]] <- standardise_by_freq(score, n_bins = 1)
  out$status <- .combine_status(status, ok_values = nonzero | !ok)
  attr(out, "pop_a") <- pop_a
  attr(out, "pop_b") <- pop_b
  out
}
