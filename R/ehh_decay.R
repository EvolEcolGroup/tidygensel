#' Decay of extended haplotype homozygosity around a locus
#'
#' Computes extended haplotype homozygosity (EHH, Sabeti et al. 2002) at each
#' locus within `window` bp of a focal locus, for the haplotypes carrying the
#' alternate and the reference allele at the focal locus, and for all
#' haplotypes (selscan's `--ehh`). For unphased data, EHH is computed for the
#' multilocus genotypes of individuals homozygous for the alternate
#' (`ehh2`) and reference (`ehh0`) allele at the focal locus (Szpiech 2024).
#'
#' As in [loci_ihs()], loci with a minor allele frequency below `maf`
#' are not used to build haplotypes, unless `keep_low_freq = TRUE`; the focal
#' locus is always used.
#'
#' With `alt = TRUE`, EHH is the sum of squared haplotype frequencies, as in
#' [loci_ihs()]. This differs from selscan's `--ehh --alt` (v2.1.0 and
#' v3.0.1), where each group of `g` identical haplotypes contributes
#' `choose(g, 2) + g` (0 if `g = 1`), divided by `choose(n, 2) + n` for `n`
#' haplotypes. For example, at a focal locus where 7 and 43 of 50 haplotypes
#' carry the two alleles, the EHH of all haplotypes is
#' `(7^2 + 43^2) / 50^2 = 0.7592` here, and `(28 + 946) / 1275 = 0.7639` in
#' selscan. With `alt = FALSE`, phased data give the values of selscan's
#' `--ehh` (v2.1.0).
#'
#' @param .x a [`tidypopgen::gen_tibble`], possibly grouped by population (in
#'   which case EHH is computed separately for each group).
#' @param locus the name of the focal locus (as in `show_loci(.x)$name`) or
#'   its index in the loci table. If the names of the loci are integers (a
#'   `gen_tibble` read with `names_as_int = TRUE`), a number is taken as a
#'   name, not as an index.
#' @param window the distance (in bp) from the focal locus, in each direction,
#'   over which to compute EHH.
#' @inheritParams loci_ihs
#' @returns a tibble with one row per locus used within the window (loci
#'   removed by the `maf` filter, which is applied separately in each group,
#'   are omitted), for each group if `.x` is grouped, with columns `group`
#'   (only if grouped), `name`, `chromosome` and `position` (as in the loci
#'   table, and in the results of [loci_ihs()], so that, e.g.,
#'   [tidypopgen::gt_lookup_loci()] finds the original names of loci read
#'   with `names_as_int = TRUE`), `distance` (in bp, negative before the
#'   focal locus),
#'   `genetic_distance` (from `genetic_dist`), and the EHH of each category of
#'   haplotypes: `ehh1`, `ehh0` and `ehh` for phased data, `ehh2`, `ehh0` and
#'   `ehh` for unphased data.
#' @references
#' Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
#' analysis with selscan. Human Population Genetics and Genomics 6(2): 0005.
#' \doi{10.47248/hpgg2606020005}
#'
#' Sabeti PC, Reich DE, Higgins JM, et al. (2002) Detecting recent
#'   positive selection in the human genome from haplotype structure. Nature
#'   419: 832-837.
#' @export
#' @examples
#' x <- example_phased_gt()
#' # a locus close to the sweep of pop1 in the example data
#' decay <- ehh_decay(dplyr::group_by(x, population),
#'   locus = "1_1970366", window = 3e5
#' )
#' head(decay)
ehh_decay <- function(.x, locus, window = 1e5, maf = 0.05,
                      keep_low_freq = FALSE, alt = FALSE, phased = NULL) {
  .check_gen_tibble(.x)
  .check_number(window, "window", 0)
  .check_maf(maf)
  .check_flag(keep_low_freq, "keep_low_freq")
  .check_flag(alt, "alt")
  phased <- .resolve_phased(.x, phased)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x)
  if (length(locus) != 1) stop("`locus` should be a single locus", call. = FALSE)
  if (is.factor(locus)) locus <- as.character(locus)
  focal <- NA_integer_
  if (is.character(locus)) {
    focal <- match(locus, loci$name)
  } else if (is.numeric(locus) && is.numeric(loci$name)) {
    # integer names (names_as_int = TRUE) are not row numbers once loci have
    # been removed or reordered: a number is a name
    focal <- match(locus, loci$name)
  } else if (is.numeric(locus) && !is.na(locus) && locus == round(locus) &&
    locus >= 1 && locus <= nrow(loci)) {
    focal <- as.integer(locus)
  }
  if (is.na(focal)) {
    if (is.character(locus) && is.numeric(loci$name)) {
      stop(
        "`locus` not found in the loci of `.x`, whose names are integers ",
        "(names_as_int = TRUE): give the integer name of the locus",
        call. = FALSE
      )
    }
    stop("`locus` not found in the loci of `.x`", call. = FALSE)
  }
  chrom <- as.character(loci$chromosome)
  in_window <- which(chrom == chrom[focal] &
    abs(loci$position - loci$position[focal]) <= window)
  rows_list <- .group_rows(.x)
  # rows of the tibble in each group
  row_idx <- if (dplyr::is_grouped_df(.x)) {
    dplyr::group_rows(.x)
  } else {
    list(seq_len(nrow(.x)))
  }
  out <- vector("list", length(rows_list))
  for (k in seq_along(rows_list)) {
    if (length(row_idx[[k]]) == 0) {
      alleles <- matrix(integer(0), 0, length(in_window))
    } else if (phased) {
      # two rows (haplotypes) per individual
      alleles <- unname(show_haplotypes(.x,
        indiv_indices = row_idx[[k]], loci_indices = in_window
      ))
    } else {
      alleles <- unname(tidypopgen::show_genotypes(.x,
        indiv_indices = row_idx[[k]], loci_indices = in_window
      ))
    }
    i_focal <- match(focal, in_window)
    # as in loci_ihs(), the frequencies ignore missing genotypes, and only
    # the loci used to build haplotypes need complete data
    n_valid <- colSums(!is.na(alleles)) * if (phased) 1 else 2
    # the loci used to build haplotypes, as in loci_ihs() (ehh::locus_role(),
    # in src/ehh_results.cpp; none in a group without individuals, unless
    # keep_low_freq), and the focal locus
    keep <- ehh_loci_cpp("ihs", as.matrix(colSums(alleles, na.rm = TRUE)),
      as.matrix(n_valid),
      cols = 1L, maf = maf, keep_low_freq = keep_low_freq
    )$retained
    keep[i_focal] <- TRUE
    used <- which(keep)
    if (anyNA(alleles[, used])) {
      stop("missing genotypes in the window around the focal locus; ",
        "EHH requires complete data",
        call. = FALSE
      )
    }
    a <- alleles[, i_focal]
    if (phased) {
      sets <- list(ehh1 = a == 1, ehh0 = a == 0)
    } else {
      sets <- list(ehh2 = a == 2, ehh0 = a == 0)
    }
    sets$ehh <- rep(TRUE, length(a))
    ehh <- matrix(NA_real_, length(in_window), length(sets),
      dimnames = list(NULL, names(sets))
    )
    for (dir in c(-1, 1)) {
      grp <- a + 1L
      steps <- if (dir < 0) rev(used[used < i_focal]) else used[used > i_focal]
      ehh[i_focal, ] <- vapply(sets, function(s) .homozygosity(grp, s, alt), 0)
      for (j in steps) {
        key <- grp * 3L + alleles[, j]
        grp <- match(key, unique(key))
        ehh[j, ] <- vapply(sets, function(s) .homozygosity(grp, s, alt), 0)
      }
    }
    if (length(a) == 0) {
      # a group without individuals (e.g. an unused factor level kept by
      # group_by(.drop = FALSE)): EHH is undefined
      ehh[] <- NA_real_
    }
    res <- tibble::tibble(
      name = loci$name[in_window],
      chromosome = loci$chromosome[in_window],
      position = loci$position[in_window],
      distance = loci$position[in_window] - loci$position[focal],
      genetic_distance = loci$genetic_dist[in_window] -
        loci$genetic_dist[focal]
    )
    res <- dplyr::bind_cols(res, tibble::as_tibble(ehh))
    out[[k]] <- res[keep, ]
  }
  .bind_groups(out, names(rows_list), dplyr::is_grouped_df(.x))
}

# homozygosity of the haplotypes in `members` given their group labels
.homozygosity <- function(groups, members, alt) {
  m <- sum(members)
  if (m == 0) {
    return(0)
  }
  tab <- tabulate(groups[members])
  if (alt) {
    sum(tab^2) / m^2
  } else {
    if (m < 2) 0 else sum(tab * (tab - 1) / 2) / (m * (m - 1) / 2)
  }
}
