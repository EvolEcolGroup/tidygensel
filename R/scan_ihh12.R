#' Integrated haplotype homozygosity pooled (iHH12)
#'
#' `loci_ihh12()` computes iHH12 (Torres et al. 2018) at each locus: the
#' integral of EHH12, the homozygosity of all haplotypes in which the two most
#' frequent haplotypes are pooled into one (as in Garud's H12 statistic,
#' Garud et al. 2015), which is sensitive to soft as well as hard sweeps. The
#' definition follows selscan (`--ihh12`, Rahman et al. 2026).
#'
#' @details
#' From each core, EHH12 is integrated (trapezoid rule, genetic distance) in
#' each direction for as long as the homozygosity of all haplotypes (EHH1) is
#' above `cutoff`, starting from its value at the core itself. Loci, cores,
#' gaps, `max_extend` and truncation are handled as for [loci_ihs()]. As in
#' selscan, iHH12 is only defined for phased data, and its scores are
#' standardised genome-wide (column `ihh12_std`).
#'
#' @inheritParams loci_ihs
#' @returns A tibble with one row per locus (and group, if `.x` is grouped),
#'   with columns `group` (only if `.x` is grouped), `name`, `chromosome`,
#'   `position`, `freq` (frequency of the alternate allele), `ihh12`,
#'   `ihh12_std` (standardised genome-wide) and `status` (see [loci_ihs()]).
#' @references
#' Torres R, Szpiech ZA, Hernandez RD (2018) Human demographic history has
#' amplified the effects of background selection across the genome. PLoS
#' Genetics 14: e1007387.
#'
#' Garud NR, Messer PW, Buzbas EO, Petrov DA (2015) Recent selective sweeps in
#' North American Drosophila melanogaster show signatures of soft sweeps. PLoS
#' Genetics 11: e1005004.
#'
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#' @export
#' @examples
#' x <- example_phased_gt()
#' ihh12 <- loci_ihh12(dplyr::group_by(x, population))
#' ihh12[ihh12$status == "ok", ]
loci_ihh12 <- function(.x, maf = 0.05, cutoff = 0.05, max_extend = 1e6,
                       gap_scale = 20000, max_gap = 2e5,
                       keep_low_freq = FALSE, trunc_ok = FALSE,
                       map = c("genetic", "physical"), n_cores = 1) {
  map <- match.arg(map)
  .check_gen_tibble(.x)
  .check_maf(maf)
  .check_number(cutoff, "cutoff", 0, 1)
  .check_number(max_extend, "max_extend")
  .check_number(gap_scale, "gap_scale", 1)
  .check_number(max_gap, "max_gap", 1)
  .check_flag(keep_low_freq, "keep_low_freq")
  .check_flag(trunc_ok, "trunc_ok")
  .check_n_cores(n_cores)
  if (!is_phased(.x)) {
    stop("iHH12 is only defined for phased data", call. = FALSE)
  }
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x, genetic_dist = map == "genetic")
  gpos <- .map_positions(loci, map)
  rows_list <- .group_rows(.x)
  counts <- .allele_counts(.x, n_cores)
  params <- list(
    stat = 2L, phased = TRUE, cutoff = cutoff, max_extend = max_extend,
    gap_scale = gap_scale, max_gap = max_gap, trunc_ok = trunc_ok,
    alt = FALSE, maf = maf, xp = FALSE, min_chunk = .min_chunk()
  )
  tasks <- list()
  task_group <- integer(0)
  freqs <- list()
  for (k in seq_along(rows_list)) {
    n_valid <- counts$n_valid[, k]
    freq <- counts$n_alt[, k] / n_valid
    n_missing <- 2 * length(rows_list[[k]]) - n_valid
    freqs[[k]] <- freq
    maf_obs <- .minor_allele_freq(counts$n_alt[, k], n_valid)
    retained <- if (keep_low_freq) {
      rep(TRUE, nrow(loci))
    } else {
      !is.na(maf_obs) & maf_obs >= maf
    }
    if (any(n_missing[retained] > 0)) {
      stop(sum(n_missing[retained] > 0), " of the loci used have missing ",
        "genotypes; EHH-based statistics require complete data",
        call. = FALSE
      )
    }
    is_core <- retained & !is.na(maf_obs) & maf_obs > 0 & maf_obs >= maf
    grp_tasks <- .chromosome_tasks(loci, retained, is_core, gpos,
      rows = rows_list[[k]]
    )
    tasks <- c(tasks, grp_tasks)
    task_group <- c(task_group, rep(k, length(grp_tasks)))
  }
  rm(counts)
  res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
    params,
    n_cores = n_cores
  )
  # (as in .scan_single(), only the loci of the tasks are needed from now
  # on, and group_output() frees the results of the tasks of each group, and
  # its frequencies, once they are copied)
  task_loci <- lapply(tasks, `[[`, "loci_index")
  rm(tasks)
  group_output <- function(k) {
    vals <- matrix(NA_real_, nrow(loci), 2)
    status <- matrix(0L, nrow(loci), 2)
    for (i in which(task_group == k)) {
      li <- task_loci[[i]]
      vals[li, ] <- res[[i]]$values
      status[li, ] <- res[[i]]$status
      res[i] <<- list(NULL)
    }
    freq <- freqs[[k]]
    freqs[k] <<- list(NULL)
    ok <- status[, 1] == 1L & status[, 2] == 1L
    ihh12 <- vals[, 1] + vals[, 2]
    ihh12[!ok] <- NA_real_
    tibble::tibble(
      name = loci$name,
      chromosome = loci$chromosome,
      position = loci$position,
      freq = freq,
      ihh12 = ihh12,
      ihh12_std = standardise_by_freq(ihh12, n_bins = 1),
      status = .combine_status(status, ok_values = rep(TRUE, nrow(loci)))
    )
  }
  .collect_groups(group_output, names(rows_list), dplyr::is_grouped_df(.x),
    loci
  )
}
