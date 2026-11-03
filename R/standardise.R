#' Standardise scores within allele frequency bins
#'
#' Haplotype-based scores such as iHS and nSL depend on the frequency of the
#' core allele, and are standardised by subtracting the mean and dividing by
#' the standard deviation of the scores of loci with a similar frequency
#' (Voight et al. 2006). As in selscan's `norm` (Rahman et al. 2026), the
#' frequency range \[0, 1) is divided into `n_bins`
#' bins of equal width, the mean and (sample) standard deviation are computed
#' within each bin, and loci in bins with fewer than `min_n` scores (or whose
#' scores are all equal) are given `NA`. With `freq = NULL` (or `n_bins = 1`),
#' the scores are standardised genome-wide, as done for XP-EHH and XP-nSL.
#'
#' The standardisation should use all the loci of the genome: the scores
#' returned by [loci_ihs()], [loci_nsl()], [loci_xpehh()] and [loci_xpnsl()]
#' are already standardised across all the chromosomes of their input. Use
#' this function to standardise scores computed in separate runs (e.g. after
#' binding the results of several chromosomes).
#'
#' @param score a numeric vector of unstandardised scores (`NA` for loci
#'   without a score; infinite scores are also ignored).
#' @param freq the frequency of the alternate allele at each locus, or `NULL`
#'   to standardise genome-wide.
#' @param n_bins the number of frequency bins.
#' @param min_n the minimum number of scores in a bin for its loci to be
#'   standardised.
#' @returns a numeric vector of standardised scores.
#' @references
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#'
#' Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
#' positive selection in the human genome. PLoS Biology 4: e72.
#' @export
#' @examples
#' score <- c(rnorm(50, 1), rnorm(50, -1))
#' freq <- rep(c(0.2, 0.8), each = 50)
#' standardise_by_freq(score, freq, n_bins = 10)
standardise_by_freq <- function(score, freq = NULL, n_bins = 100, min_n = 20) {
  if (!is.numeric(score)) stop("`score` should be numeric", call. = FALSE)
  .check_number(n_bins, "n_bins", 1, whole = TRUE)
  .check_number(min_n, "min_n", 2)
  if (is.null(freq)) {
    freq <- rep(0, length(score))
    n_bins <- 1
  }
  if (length(freq) != length(score)) {
    stop("`score` and `freq` should have the same length", call. = FALSE)
  }
  if (!is.numeric(freq) || any(freq < 0 | freq > 1, na.rm = TRUE)) {
    stop("`freq` should contain frequencies between 0 and 1", call. = FALSE)
  }
  # bin b (1-based) is the first with freq < b * (1 / n_bins), computed as in
  # selscan to place frequencies on the boundaries in the same bins
  thresholds <- seq_len(n_bins) * (1 / n_bins)
  bin <- findInterval(freq, thresholds) + 1
  bin[is.na(freq) | bin > n_bins] <- NA
  valid <- !is.na(score) & is.finite(score) & !is.na(bin)
  out <- rep(NA_real_, length(score))
  if (!any(valid)) {
    return(out)
  }
  # only bins with at least min_n scores are standardised
  n <- tabulate(bin[valid], nbins = n_bins)
  valid <- valid & n[bin] >= min_n
  if (!any(valid)) {
    return(out)
  }
  b <- bin[valid]
  x <- score[valid]
  n <- tabulate(b, nbins = n_bins)
  used <- n > 0
  # two-pass mean and sample variance, which are accurate (and never
  # negative) even when the scores of a bin are (nearly) equal
  mean_b <- rep(NA_real_, n_bins)
  mean_b[used] <- rowsum(x, b)[, 1] / n[used]
  dev <- x - mean_b[b]
  var_b <- rep(NA_real_, n_bins)
  var_b[used] <- rowsum(dev^2, b)[, 1] / (n[used] - 1)
  # bins whose scores are all equal can not be standardised (their computed
  # variance need not be exactly 0): compare the smallest and largest score
  # of each bin, the first and last after ordering by bin and score
  sd_b <- sqrt(var_b)
  o <- order(b, x, method = "radix")
  last <- cumsum(n[used])
  first <- last - n[used] + 1L
  sd_b[used][x[o][first] == x[o][last]] <- NA
  out[valid] <- dev / sd_b[b]
  out
}
