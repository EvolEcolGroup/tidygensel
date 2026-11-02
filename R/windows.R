#' Windows enriched for extreme scores
#'
#' Clusters of extreme scores are stronger evidence of a sweep than isolated
#' extreme loci (Voight et al. 2006). Following selscan's `norm --bp-win`,
#' each chromosome is divided into non-overlapping windows of `window_size`
#' bp (starting at position 1), and for each window the fraction of loci with
#' an extreme standardised score is computed. Windows are then grouped into
#' `n_quantiles` bins according to their number of scored loci (as the
#' fraction of extreme scores depends on it), and windows whose fraction is at
#' or above the 99th (95th) percentile of their bin are flagged as being in
#' the top 1% (5%).
#'
#' For single-population scores (iHS, nSL), a score is extreme if its absolute
#' value is at least `crit`. For cross-population scores (XP-EHH, XP-nSL),
#' high (>= `crit`) and low (<= `-crit`) scores are counted separately, as
#' they indicate selection in different populations, and windows are ranked
#' separately for each.
#'
#' Differences from selscan's `norm`: the last window of each chromosome is
#' included (selscan omits it), every window in a bin of the number of
#' loci is used to compute the percentiles of that bin (selscan's loop leaves
#' out the first window of each bin but the first), and windows without any
#' extreme score are never flagged (with selscan's rule, if most windows of a
#' bin have no extreme scores, all of them are flagged as top 1%).
#'
#' @param scores the output of [loci_ihs()], [loci_nsl()], [loci_xpehh()] or
#'   [loci_xpnsl()] (or any data frame with columns `chromosome`, `position`
#'   and the score, plus `group` if computed for several groups).
#' @param score the name of the column with the standardised scores. If
#'   `NULL`, the single column whose name ends in `_std` is used.
#' @param two_sided if `TRUE`, high and low scores are counted separately (the
#'   default for XP-EHH and XP-nSL scores); if `FALSE`, absolute scores are
#'   used. If `NULL`, it is `TRUE` if the score column starts with "xp".
#' @param window_size the size of the windows, in bp.
#' @param crit the threshold for a score to be extreme.
#' @param n_quantiles the number of bins of windows by number of loci.
#' @param min_loci windows with fewer scored loci are not ranked.
#' @returns A tibble with one row per window (and group), with columns `group`
#'   (if present in `scores`), `chromosome`, `start`, `end`, `n_loci` (number
#'   of loci with a score), and either `frac_extreme`, `max_abs_score` and
#'   `top` (for absolute scores) or `frac_high`, `frac_low`, `max_score`,
#'   `min_score`, `top_high` and `top_low` (for two-sided scores). `top` is 1
#'   for windows in the top 1% of their bin, 5 for the top 5% (but not 1%),
#'   100 for other ranked windows, and `NA` for windows with fewer than
#'   `min_loci` scored loci.
#' @references Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of
#'   recent positive selection in the human genome. PLoS Biology 4: e72.
#' @export
#' @examples
#' x <- example_phased_gt()
#' nsl <- loci_nsl(dplyr::group_by(x, population))
#' windows_extreme_scores(nsl, window_size = 50000, min_loci = 5)
windows_extreme_scores <- function(scores, score = NULL, two_sided = NULL,
                                   window_size = 1e5, crit = 2,
                                   n_quantiles = 10, min_loci = 10) {
  if (!is.data.frame(scores)) {
    stop("`scores` should be a data frame", call. = FALSE)
  }
  if (is.null(score)) {
    score <- grep("_std$", names(scores), value = TRUE)
    if (length(score) != 1) {
      stop("could not find a single column ending in `_std`; set `score`",
        call. = FALSE
      )
    }
  }
  if (!all(c("chromosome", "position", score) %in% names(scores))) {
    stop("`scores` should have columns `chromosome`, `position` and `",
      score, "`",
      call. = FALSE
    )
  }
  if (is.null(two_sided)) two_sided <- grepl("^xp", score)
  .check_flag(two_sided, "two_sided")
  .check_number(window_size, "window_size", 1)
  .check_number(crit, "crit", 0)
  .check_number(n_quantiles, "n_quantiles", 1)
  .check_number(min_loci, "min_loci", 1)
  if ("group" %in% names(scores)) {
    groups <- unique(scores$group)
    out <- lapply(groups, function(g) {
      w <- .score_windows(scores[scores$group == g, ], score, two_sided,
        window_size, crit, n_quantiles, min_loci
      )
      tibble::add_column(w, group = g, .before = 1)
    })
    return(dplyr::bind_rows(out))
  }
  .score_windows(scores, score, two_sided, window_size, crit, n_quantiles,
    min_loci
  )
}

.score_windows <- function(scores, score, two_sided, window_size, crit,
                           n_quantiles, min_loci) {
  z <- scores[[score]]
  chrom <- as.character(scores$chromosome)
  chrom_levels <- unique(chrom)
  pos <- scores$position
  # windows of each chromosome, from 1 to the last locus
  wins <- lapply(chrom_levels, function(ch) {
    last <- max(pos[chrom == ch])
    n_win <- floor((last - 1) / window_size) + 1
    start <- (seq_len(n_win) - 1) * window_size + 1
    tibble::tibble(chromosome = ch, start = start, end = start + window_size - 1)
  })
  wins <- dplyr::bind_rows(wins)
  ok <- !is.na(z) & is.finite(z)
  win_id <- match(
    paste(chrom[ok], floor((pos[ok] - 1) / window_size)),
    paste(wins$chromosome, (wins$start - 1) / window_size)
  )
  n_win <- nrow(wins)
  wins$n_loci <- tabulate(win_id, nbins = n_win)
  zz <- z[ok]
  sum_by <- function(v) {
    out <- tabulate(win_id[v], nbins = n_win)
    out
  }
  max_by <- function(v, f) {
    res <- rep(NA_real_, n_win)
    agg <- tapply(v, win_id, f)
    res[as.integer(names(agg))] <- agg
    res
  }
  ranked <- wins$n_loci >= min_loci
  if (two_sided) {
    wins$frac_high <- ifelse(wins$n_loci > 0, sum_by(zz >= crit) / wins$n_loci, NA)
    wins$frac_low <- ifelse(wins$n_loci > 0, sum_by(zz <= -crit) / wins$n_loci, NA)
    wins$max_score <- max_by(zz, max)
    wins$min_score <- max_by(zz, min)
    wins$top_high <- .top_windows(wins$frac_high, wins$n_loci, ranked, n_quantiles)
    wins$top_low <- .top_windows(wins$frac_low, wins$n_loci, ranked, n_quantiles)
  } else {
    wins$frac_extreme <- ifelse(wins$n_loci > 0,
      sum_by(abs(zz) >= crit) / wins$n_loci, NA
    )
    wins$max_abs_score <- max_by(abs(zz), max)
    wins$top <- .top_windows(wins$frac_extreme, wins$n_loci, ranked, n_quantiles)
  }
  wins
}

# rank windows within bins of their number of loci: 1 (top 1%), 5 (top 5%),
# 100 (others), NA (not ranked)
.top_windows <- function(frac, n_loci, ranked, n_quantiles) {
  out <- rep(NA_real_, length(frac))
  if (!any(ranked)) {
    return(out)
  }
  n <- n_loci[ranked]
  f <- frac[ranked]
  bounds <- stats::quantile(n, probs = seq_len(n_quantiles) / n_quantiles,
    names = FALSE, type = 7
  )
  bin <- findInterval(n, bounds, left.open = TRUE) + 1
  bin[bin > n_quantiles] <- n_quantiles
  top <- rep(100, length(f))
  for (b in unique(bin)) {
    i <- which(bin == b)
    q <- stats::quantile(f[i], probs = c(0.99, 0.95), names = FALSE, type = 7)
    # windows without extreme scores are never top windows (with selscan's
    # rule, all windows of a bin without extreme scores would be in the top
    # 1%)
    top[i][f[i] >= q[2] & f[i] > 0] <- 5
    top[i][f[i] >= q[1] & f[i] > 0] <- 1
  }
  out[ranked] <- top
  out
}
