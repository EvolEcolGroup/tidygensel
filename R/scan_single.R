#' Integrated haplotype score (iHS) and number of segregating sites by length
#' (nSL)
#'
#' `loci_ihs()` computes the integrated haplotype score (iHS, Voight et al.
#' 2006) and `loci_nsl()` the number of segregating sites by length (nSL,
#' Ferrer-Admetlla et al. 2014) at each locus, for phased haplotypes or, as in
#' selscan 2.0 (Szpiech 2024), for unphased multilocus genotypes. The
#' definitions, defaults and filters follow selscan (Szpiech & Hernandez
#' 2014; Rahman et al. 2026); see Details.
#'
#' @details
#' The alternate allele is treated as the derived allele (as selscan treats
#' the allele coded as 1). Unstandardised scores are `log10(iHH1 / iHH0)` for
#' phased data, where `iHH1` and `iHH0` are the integrals of the EHH decay of
#' haplotypes carrying the alternate (1) and reference (0) allele at the core
#' locus. They should be standardised in bins of allele frequency
#' (see [standardise_by_freq()]); this is done genome-wide (i.e. across all
#' chromosomes in `.x`, within each group) and returned in the `ihs_std` (or
#' `nsl_std`) column.
#'
#' **Loci and cores.** Unless `keep_low_freq = TRUE`, loci with a minor allele
#' frequency (in the population being analysed) below `maf` are removed
#' before building haplotypes, as done by default in selscan. Core loci are
#' those with a minor allele frequency of at least `maf`. Loci have to be
#' sorted by position within each chromosome, and the retained loci can not
#' have missing genotypes (EHH-based statistics require complete data).
#'
#' **EHH decay.** From each core, EHH is computed for increasing distances in
#' each direction, and integrated with the trapezoid rule. For iHS, the
#' distance is the genetic distance (from `genetic_dist`, or the physical
#' distance if `map = "physical"`), and integration stops, separately for
#' each allele, at the first locus where EHH is at or below `cutoff`; the
#' extension stops when both alleles have decayed, or when it reaches
#' `max_extend` bp from the core. For nSL, each locus counts as a distance of
#' 1, there is no cutoff (EHH is integrated until all haplotypes are
#' distinct), and the extension stops after `max_extend` loci. In both cases,
#' an interval longer than `gap_scale` bp has its distance scaled by
#' `gap_scale / gap`, and a core is skipped if the extension reaches an
#' interval longer than `max_gap` bp, or the end of the chromosome (unless
#' `trunc_ok = TRUE`), before stopping.
#'
#' **Unphased data.** For unphased data (Szpiech 2024), each individual's
#' multilocus genotype plays the role of a haplotype. `ihh2` and `ihh0` are the
#' integrated EHH of individuals homozygous for the alternate and reference
#' allele at the core, and `ihh_not2` and `ihh_not0` those of the individuals
#' that are not homozygous for the alternate and reference allele
#' respectively; `lr2 = log10(ihh2 / ihh_not2)`, `lr0 = log10(ihh0 /
#' ihh_not0)`, and the score is `lr2` if `lr2 > lr0`, and `-lr0` otherwise.
#' Cores where the frequency of heterozygotes is above `1 - maf` are skipped.
#'
#' @param .x a [`tidypopgen::gen_tibble`], possibly grouped by population (in
#'   which case statistics are computed separately for each group).
#' @param maf minimum minor allele frequency of core loci (and, unless
#'   `keep_low_freq = TRUE`, of loci used to build haplotypes).
#' @param cutoff EHH value at which integration stops (iHS only).
#' @param max_extend maximum extension from the core, in bp for iHS (default
#'   1 Mb) and in loci for nSL (default 100). Set to 0 or a negative value for
#'   no limit.
#' @param gap_scale gaps between loci longer than this (in bp) have their
#'   distance scaled by `gap_scale / gap`.
#' @param max_gap a core is skipped if its extension reaches a gap between loci
#'   longer than this (in bp).
#' @param keep_low_freq if `TRUE`, loci with a minor allele frequency below
#'   `maf` are used to build haplotypes (but are still not used as cores).
#' @param trunc_ok if `TRUE`, cores whose extension reaches the end of the
#'   chromosome before stopping are integrated up to the end, rather than
#'   skipped.
#' @param alt if `TRUE`, homozygosity is computed as the sum of squared
#'   haplotype frequencies, rather than from pairs of haplotypes (selscan's
#'   `--alt`).
#' @param map for iHS, either "genetic" (the default, using the `genetic_dist`
#'   column of the loci table) or "physical" (using the physical position in
#'   Mb, as selscan's `--pmap`).
#' @param phased `NULL` (the default) to use the phased statistics if the data
#'   are phased (see [is_phased()]) and the unphased ones otherwise; `FALSE`
#'   to use the unphased statistics on phased data.
#' @param n_bins number of allele frequency bins used to standardise the
#'   scores (see [standardise_by_freq()]).
#' @param detailed if `TRUE`, also return the integrals for each direction
#'   from the core (`_down` towards lower positions and `_up` towards higher
#'   positions).
#' @param n_cores number of threads.
#' @returns A tibble with one row per locus (and group, if `.x` is grouped),
#'   with columns `group` (only if `.x` is grouped), `name`, `chromosome`,
#'   `position`, `freq` (frequency of the alternate allele), the integrated
#'   EHH (`ihh1` and `ihh0` for iHS on phased data, `sl1` and `sl0` for nSL;
#'   see Details for unphased data), the unstandardised (`ihs`, `nsl`) and
#'   standardised (`ihs_std`, `nsl_std`) scores, and `status`, which is "ok"
#'   for loci with a score, and otherwise gives the reason why there is none:
#'   "not_core" (not a core locus), "edge" (end of chromosome reached),
#'   "gap" (gap larger than `max_gap`), "hets" (unphased data, too many
#'   heterozygotes) or "zero_ihh" (an integral is zero).
#' @references
#' Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
#' positive selection in the human genome. PLoS Biology 4: e72.
#'
#' Ferrer-Admetlla A, Liang M, Korneliussen T, Nielsen R (2014) On detecting
#' incomplete soft or hard selective sweeps using haplotype structure.
#' Molecular Biology and Evolution 31: 1275-1291.
#'
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#'
#' Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
#' program to perform EHH-based scans for positive selection. Molecular
#' Biology and Evolution 31: 2824-2827.
#'
#' Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
#' Bioinformatics 40: btae006.
#' @export
#' @examples
#' x <- example_phased_gt()
#' ihs <- loci_ihs(dplyr::group_by(x, population))
#' ihs[ihs$status == "ok", ]
loci_ihs <- function(.x, maf = 0.05, cutoff = 0.05, max_extend = 1e6,
                     gap_scale = 20000, max_gap = 2e5, keep_low_freq = FALSE,
                     trunc_ok = FALSE, alt = FALSE,
                     map = c("genetic", "physical"), phased = NULL,
                     n_bins = 100, detailed = FALSE, n_cores = 1) {
  map <- match.arg(map)
  .scan_single(.x,
    stat = "ihs", maf = maf, cutoff = cutoff, max_extend = max_extend,
    gap_scale = gap_scale, max_gap = max_gap, keep_low_freq = keep_low_freq,
    trunc_ok = trunc_ok, alt = alt, map = map, phased = phased,
    n_bins = n_bins, detailed = detailed, n_cores = n_cores
  )
}

#' @rdname loci_ihs
#' @export
loci_nsl <- function(.x, maf = 0.05, max_extend = 100, gap_scale = 20000,
                     max_gap = 2e5, keep_low_freq = FALSE, trunc_ok = FALSE,
                     alt = FALSE, phased = NULL, n_bins = 100,
                     detailed = FALSE, n_cores = 1) {
  .scan_single(.x,
    stat = "nsl", maf = maf, cutoff = 0, max_extend = max_extend,
    gap_scale = gap_scale, max_gap = max_gap, keep_low_freq = keep_low_freq,
    trunc_ok = trunc_ok, alt = alt, map = "physical", phased = phased,
    n_bins = n_bins, detailed = detailed, n_cores = n_cores
  )
}

.scan_single <- function(.x, stat, maf, cutoff, max_extend, gap_scale,
                         max_gap, keep_low_freq, trunc_ok, alt, map, phased,
                         n_bins, detailed, n_cores) {
  .check_gen_tibble(.x)
  .check_maf(maf)
  .check_number(cutoff, "cutoff", 0, 1)
  .check_number(max_extend, "max_extend")
  .check_number(gap_scale, "gap_scale", 1)
  .check_number(max_gap, "max_gap", 1)
  .check_flag(keep_low_freq, "keep_low_freq")
  .check_flag(trunc_ok, "trunc_ok")
  .check_flag(alt, "alt")
  .check_flag(detailed, "detailed")
  .check_number(n_bins, "n_bins", 1, whole = TRUE)
  .check_n_cores(n_cores)
  phased <- .resolve_phased(.x, phased)
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x, genetic_dist = stat == "ihs" && map == "genetic")
  gpos <- if (stat == "ihs") .map_positions(loci, map) else loci$position

  rows_list <- .group_rows(.x)
  counts <- .allele_counts(.x, n_cores)

  params <- list(
    stat = if (stat == "ihs") 0L else 1L, phased = phased,
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok, alt = alt, maf = maf, xp = FALSE,
    min_chunk = .min_chunk()
  )

  # build the tasks (one per group and chromosome)
  tasks <- list()
  task_group <- integer(0)
  freqs <- list()
  for (k in seq_along(rows_list)) {
    n_valid <- counts$n_valid[, k]
    freq <- counts$n_alt[, k] / n_valid
    n_missing <- 2 * length(rows_list[[k]]) - n_valid
    freqs[[k]] <- freq
    maf_obs <- .minor_allele_freq(counts$n_alt[, k], n_valid)
    if (keep_low_freq) {
      retained <- rep(TRUE, nrow(loci))
    } else {
      # as selscan (v3, and its manual), remove loci with MAF below maf
      retained <- !is.na(maf_obs) & maf_obs >= maf
    }
    if (any(n_missing[retained] > 0)) {
      grp <- names(rows_list)[k]
      stop(sum(n_missing[retained] > 0), " of the loci used ",
        if (dplyr::is_grouped_df(.x)) paste0("in group ", grp, " "),
        "have missing genotypes; EHH-based statistics require complete ",
        "data (remove loci with missing data, e.g. with ",
        "select_loci_if(loci_missingness(genotypes) == 0), or impute them)",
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
  # (objects that are no longer needed are removed as soon as possible, to
  # limit the peak memory with many groups: see .collect_groups())
  rm(counts)

  res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
    params,
    n_cores = n_cores
  )
  # (only the loci of the tasks are needed from now on)
  task_loci <- lapply(tasks, `[[`, "loci_index")
  rm(tasks)

  # the output of each group, which frees (in this frame, with <<-) the
  # results of its tasks and its frequencies once they are copied
  n_val <- if (phased) 2L else 4L
  group_output <- function(k) {
    vals <- matrix(NA_real_, nrow(loci), 2 * n_val)
    status <- matrix(0L, nrow(loci), 2)
    for (i in which(task_group == k)) {
      li <- task_loci[[i]]
      vals[li, ] <- res[[i]]$values
      status[li, ] <- res[[i]]$status
      res[i] <<- list(NULL)
    }
    freq <- freqs[[k]]
    freqs[k] <<- list(NULL)
    .single_output(loci, freq, vals, status,
      stat = stat,
      phased = phased, n_bins = n_bins, detailed = detailed
    )
  }
  .collect_groups(group_output, names(rows_list), dplyr::is_grouped_df(.x),
    loci
  )
}

# build the output tibble of a single population scan
.single_output <- function(loci, freq, vals, status, stat, phased, n_bins,
                           detailed) {
  ok <- status[, 1] == 1L & status[, 2] == 1L
  n_val <- ncol(vals) / 2
  down <- vals[, seq_len(n_val), drop = FALSE]
  up <- vals[, n_val + seq_len(n_val), drop = FALSE]
  tot <- down + up
  tot[!ok, ] <- NA
  prefix <- if (stat == "ihs") "ihh" else "sl"
  out <- tibble::tibble(
    name = loci$name,
    chromosome = loci$chromosome,
    position = loci$position,
    freq = freq
  )
  if (phased) {
    nonzero <- ok & tot[, 1] > 0 & tot[, 2] > 0
    score <- .log_ratio(tot[, 1], tot[, 2], nonzero)
    out[[paste0(prefix, "1")]] <- tot[, 1]
    out[[paste0(prefix, "0")]] <- tot[, 2]
    comp_names <- paste0(prefix, c("1", "0"))
  } else {
    nonzero <- ok & tot[, 1] > 0 & tot[, 2] > 0 & tot[, 3] > 0 & tot[, 4] > 0
    lr2 <- .log_ratio(tot[, 1], tot[, 3], nonzero)
    lr0 <- .log_ratio(tot[, 2], tot[, 4], nonzero)
    # lr2 if lr2 > lr0, -lr0 otherwise (NA if either is NA)
    score <- -lr0
    gt <- which(lr2 > lr0)
    score[gt] <- lr2[gt]
    out[[paste0(prefix, "2")]] <- tot[, 1]
    out[[paste0(prefix, "0")]] <- tot[, 2]
    out[[paste0(prefix, "_not2")]] <- tot[, 3]
    out[[paste0(prefix, "_not0")]] <- tot[, 4]
    out$lr2 <- lr2
    out$lr0 <- lr0
    comp_names <- paste0(prefix, c("2", "0", "_not2", "_not0"))
  }
  out[[stat]] <- score
  out[[paste0(stat, "_std")]] <- standardise_by_freq(score, freq,
    n_bins = n_bins
  )
  out$status <- .combine_status(status, ok_values = nonzero | !ok)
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

# bind the results of each group (adding a group column if grouped; see
# also .collect_groups() for outputs with one row per locus)
.bind_groups <- function(out, groups, grouped) {
  if (!grouped) {
    return(out[[1]])
  }
  for (k in seq_along(out)) {
    out[[k]] <- tibble::add_column(out[[k]], group = groups[k], .before = 1)
  }
  dplyr::bind_rows(out)
}
