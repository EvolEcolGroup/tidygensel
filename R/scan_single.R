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
#' For iHS, the curves of the two homozygous classes stop at their own decay,
#' and the two complementary curves are integrated until both have decayed.
#' For nSL, which has no cutoff, each curve is integrated until all its
#' individuals are distinct, and the extension stops when all individuals
#' are distinct, or after `max_extend` loci (as in selscan v3).
#'
#' **Too few haplotypes.** EHH is the fraction of the pairs of haplotypes
#' (of a class: those carrying an allele at the core, or a genotype for
#' unphased data) that are identical, which is undefined for a class with
#' fewer than 2 members (Rahman et al. 2026, Eq. 1, 3 and 9). Unlike
#' selscan, which sets EHH to 1 at the core and scores them, cores where
#' fewer than 2 haplotypes carry the alternate or the reference allele
#' (phased data), or where fewer than 2 individuals are homozygous for the
#' alternate or the reference allele (unphased data, including cores where
#' all individuals are heterozygous), are skipped with status "too_few".
#' With `alt = TRUE`, where homozygosity is the sum of squared haplotype
#' frequencies, a single member is enough. In small samples this can skip
#' many unphased cores.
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
#'   `--alt`). This never falls below 1 / m in a class of m haplotypes, so
#'   iHS and nSL then also stop extending once all haplotypes (individuals,
#'   for unphased data) are distinct, as selscan v3.1.0 does.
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
#' @param n_cores number of threads. With very large samples (more than
#'   about 300,000 haplotypes) the scan is limited by the memory of the
#'   machine rather than by its processor, and can be faster with fewer
#'   threads (e.g. 4 instead of 8): it is worth timing a few values.
#' @returns A tibble with one row per locus (and group, if `.x` is grouped),
#'   with columns `group` (only if `.x` is grouped), `name`, `chromosome`,
#'   `position`, `freq` (frequency of the alternate allele), the integrated
#'   EHH (`ihh1` and `ihh0` for iHS on phased data, `sl1` and `sl0` for nSL;
#'   see Details for unphased data), the unstandardised (`ihs`, `nsl`) and
#'   standardised (`ihs_std`, `nsl_std`) scores, and `status`, a factor
#'   (with the levels "not_core", "ok", "edge", "gap", "hets", "too_few" and
#'   "zero_ihh", in this order, for every statistic), which is "ok"
#'   for loci with a score, and otherwise gives the reason why there is none:
#'   "not_core" (not a core locus), "edge" (end of chromosome reached),
#'   "gap" (gap larger than `max_gap`), "hets" (unphased data, too many
#'   heterozygotes), "too_few" (too few haplotypes, or homozygous
#'   individuals, carry one of the alleles; see Details; for XP statistics,
#'   a population of a single individual with unphased data) or "zero_ihh"
#'   (an integral is zero).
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
  # the loci of each group, from one pass over the genotypes (in C++: R
  # vectors of one value per locus made the scans of large data sets spend
  # much time in garbage collection): the frequency of the alternate
  # allele, the number of loci used with missing genotypes, and the tasks
  # (one per chromosome) of the loci used to build haplotypes (as selscan
  # v3, and its manual: not those with a minor allele frequency below maf,
  # unless keep_low_freq) and the cores (ehh::locus_role(), in the file
  # src/ehh_results.cpp)
  sets <- ehh_scan_loci_cpp(fbm, rows_list, loci$big_index, loci$chromosome,
    stat,
    maf = maf, keep_low_freq = keep_low_freq, n_cores = n_cores
  )

  # (the fixed settings of each statistic, e.g. the cutoff of 0 of nSL, are
  # applied by ehh::scan_params(), in src/ehh_results.cpp)
  params <- list(
    stat = stat, phased = phased,
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok, alt = alt, maf = maf,
    min_chunk = .min_chunk()
  )

  # build the tasks (one per group and chromosome)
  tasks <- list()
  task_group <- integer(0)
  freqs <- list()
  for (k in seq_along(rows_list)) {
    freqs[[k]] <- sets[[k]]$freq[[1]]
    if (sets[[k]]$n_missing_retained > 0) {
      grp <- names(rows_list)[k]
      stop(sets[[k]]$n_missing_retained, " of the loci used ",
        if (dplyr::is_grouped_df(.x)) paste0("in group ", grp, " "),
        "have missing genotypes; EHH-based statistics require complete ",
        "data (remove loci with missing data, e.g. with ",
        "select_loci_if(loci_missingness(genotypes) == 0), or impute them)",
        call. = FALSE
      )
    }
    grp_tasks <- .chromosome_tasks(loci, sets[[k]], rows = rows_list[[k]])
    sets[k] <- list(NULL)
    tasks <- c(tasks, grp_tasks)
    task_group <- c(task_group, rep(k, length(grp_tasks)))
  }
  # (objects that are no longer needed are removed as soon as possible, to
  # limit the peak memory with many groups: see .collect_groups())
  rm(sets)

  res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
    params,
    n_cores = n_cores, loci = .scan_loci(loci, gpos), external = TRUE
  )
  # (only the loci of the tasks are needed from now on)
  task_loci <- lapply(tasks, `[[`, "loci_index")
  rm(tasks)

  # the output of each group (scores, statuses and standardisation:
  # .scan_output()), which then frees (in this frame, with <<-) the results
  # of its tasks and its frequencies
  group_output <- function(k) {
    idx <- which(task_group == k)
    freq <- freqs[[k]]
    freqs[k] <<- list(NULL)
    out <- .scan_output(loci, res[idx], task_loci[idx],
      stat = stat,
      phased = phased, freqs = list(freq), n_bins = n_bins,
      detailed = detailed
    )
    res[idx] <<- list(NULL)
    out
  }
  .collect_groups(group_output, names(rows_list), dplyr::is_grouped_df(.x),
    loci
  )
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
