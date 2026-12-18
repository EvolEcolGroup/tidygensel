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
#' each direction until it decays to `cutoff`, starting from its value at
#' the core itself (1), as in selscan v3.1.0 and Torres et al. (2018)
#' (selscan v2.0 to v3.0.1 stopped when the homozygosity of all haplotypes,
#' which decays earlier, reached `cutoff`). Loci, cores, gaps, `max_extend`
#' and truncation are handled as for [loci_ihs()] (but no core is
#' "too_few": EHH12 uses all the haplotypes). As in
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
#' @seealso [loci_ehh_stats()] computes iHH12 with iHS and nSL in one
#'   faster pass.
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
  # (one statistic: see .scan_multi(), in R/scan_multi.R)
  .scan_multi(.x, list(ihh12 = stat_ihh12(
    maf = maf, cutoff = cutoff, max_extend = max_extend,
    gap_scale = gap_scale, max_gap = max_gap, keep_low_freq = keep_low_freq,
    trunc_ok = trunc_ok, map = map
  )), n_cores = n_cores)[[1]]
}
