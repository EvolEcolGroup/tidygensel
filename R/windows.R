#' Windows enriched for extreme scores
#'
#' Clusters of extreme scores are stronger evidence of a sweep than isolated
#' extreme loci (Voight et al. 2006; Szpiech et al. 2021). Following
#' selscan's `norm --bp-win` (as described by Rahman, Smith & Szpiech 2026),
#' each chromosome is divided into non-overlapping windows of `window_size`
#' bp (from `(k - 1) * window_size + 1` to `k * window_size`, computed with
#' [tidypopgen::windows_stats_generic()]), and for each window the fraction of
#' loci with an extreme standardised score is computed. Windows are then grouped into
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
#' @references
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#'
#' Szpiech ZA, Novak TE, Bailey NP, Stevison LS (2021) Application of a novel
#' haplotype-based scan for local adaptation to study high-altitude
#' adaptation in rhesus macaques. Evolution Letters 5: 408-421.
#'
#' Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of
#' recent positive selection in the human genome. PLoS Biology 4: e72.
#' @export
#' @examples
#' x <- example_phased_gt()
#' nsl <- loci_nsl(dplyr::group_by(x, population))
#' # 40 windows of 100 kb per population: a single bin of windows
#' windows_extreme_scores(nsl, n_quantiles = 1)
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
    # rows of each group, found with match() so that a group whose key is NA
    # (as in the scans of a gen_tibble grouped by a column with NAs) is a
    # group of its own (`scores$group == g` selected rows of NAs)
    groups <- unique(scores$group)
    group_id <- match(scores$group, groups)
    rows <- unname(split(seq_along(group_id), group_id))
    out <- lapply(seq_along(groups), function(k) {
      w <- .score_windows(scores[rows[[k]], ], score, two_sided,
        window_size, crit, n_quantiles, min_loci
      )
      tibble::add_column(w, group = groups[k], .before = 1)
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
  z[!is.finite(z)] <- NA
  loci_table <- tibble::tibble(
    chromosome = scores$chromosome,
    position = scores$position
  )
  # windows of tidypopgen, with step equal to their size: [(k - 1) w + 1, k w]
  # as in selscan
  win_stat <- function(v, operator = "mean", f = NULL) {
    tidypopgen::windows_stats_generic(as.numeric(v),
      loci_table = loci_table, operator = operator, f = f,
      window_size = window_size, step_size = window_size,
      size_unit = "bp", min_loci = 1
    )
  }
  max_or_na <- function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
  min_or_na <- function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
  if (two_sided) {
    high <- win_stat(z >= crit)
    wins <- high[, c("chromosome", "start", "end")]
    wins$n_loci <- high$n_loci
    wins$frac_high <- high$stat
    wins$frac_low <- win_stat(z <= -crit)$stat
    wins$max_score <- win_stat(z, "custom", max_or_na)$stat
    wins$min_score <- win_stat(z, "custom", min_or_na)$stat
  } else {
    extreme <- win_stat(abs(z) >= crit)
    wins <- extreme[, c("chromosome", "start", "end")]
    wins$n_loci <- extreme$n_loci
    wins$frac_extreme <- extreme$stat
    wins$max_abs_score <- win_stat(abs(z), "custom", max_or_na)$stat
  }
  # windows without loci have NA loci in tidypopgen
  wins$n_loci[is.na(wins$n_loci)] <- 0L
  ranked <- wins$n_loci >= min_loci
  if (two_sided) {
    wins$top_high <- .top_windows(wins$frac_high, wins$n_loci, ranked, n_quantiles)
    wins$top_low <- .top_windows(wins$frac_low, wins$n_loci, ranked, n_quantiles)
  } else {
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
