#' Several EHH-based statistics in one pass over the genotypes
#'
#' `loci_ehh_stats()` computes several statistics (or one statistic with
#' several sets of parameters) on the same data in one call. Statistics that
#' use the same loci decode the genotypes and update the positional
#' Burrows-Wheeler transform of each chromosome once for all of them (the
#' larger part of the work of a scan); each statistic then scores the cores
#' itself. Each element of the result is identical to what the
#' corresponding function ([loci_ihs()], [loci_nsl()], [loci_ihh12()],
#' [loci_xpehh()], [loci_xpnsl()]) returns with the same arguments.
#'
#' Each statistic is given as an argument made by `stat_ihs()`, `stat_nsl()`,
#' `stat_ihh12()`, `stat_xpehh()` or `stat_xpnsl()`, whose arguments (and
#' their defaults) are those of the corresponding function. The name of the
#' argument is the name of its element in the result, so the same statistic
#' can be given several times, e.g. `ihs = stat_ihs(), ihs_10 =
#' stat_ihs(cutoff = 0.1)`.
#'
#' @details
#' The statistics share a pass over the genotypes when they use the same
#' haplotypes and the same loci: the same groups (or pair of populations),
#' the same `phased`, and, for single-population statistics, the same `maf`
#' and `keep_low_freq` (which decide the loci used to build haplotypes and
#' the cores) and, if they use genetic distances, the same `map` (nSL and
#' XP-nSL use none). The statistics are split into such sets, and each set
#' is computed in one pass; the allele frequencies are counted once for
#' all. The statistics of a call are either all single-population
#' statistics (iHS, nSL, iHH12) or all cross-population statistics (XP-EHH,
#' XP-nSL): make two calls for both.
#'
#' Within a pass, iHS and nSL also share the EHH curves of each core (as do
#' XP-EHH and XP-nSL): the curves do not depend on the statistic, so each is
#' built once, as far as the statistic that needs it furthest. Such a pair
#' then takes little more time than its slower statistic alone. For example,
#' with 8000 haplotypes and 100,000 loci, iHS and nSL took 1.6 s in one call
#' and 3.1 s in two, and XP-EHH and XP-nSL 4.5 s in one call and 8.7 s in
#' two (laptop, one thread). iHH12 shares only the pass, which saves from a
#' fifth of the time of its scan to most of it with many haplotypes.
#'
#' @param .x a [`tidypopgen::gen_tibble`], possibly grouped by population (as
#'   for [loci_ihs()]); for cross-population statistics, grouped by
#'   population (as for [loci_xpehh()]).
#' @param ... the statistics, each made by `stat_ihs()`, `stat_nsl()`,
#'   `stat_ihh12()`, `stat_xpehh()` or `stat_xpnsl()`, with a unique name.
#' @param maf,keep_low_freq the values used by the single-population
#'   statistics that do not set their own (see [loci_ihs()]).
#' @param phased `NULL` (the default) to use the phased statistics if the
#'   data are phased, as for [loci_ihs()]. iHH12 needs phased data.
#' @param pop_a,pop_b for cross-population statistics, the group of interest
#'   and the reference group (see [loci_xpehh()]).
#' @param n_cores number of threads.
#' @returns a named list, with one element per statistic (in the order of the
#'   arguments): the tibble that the corresponding function returns.
#' @seealso [loci_ihs()], [loci_nsl()], [loci_ihh12()], [loci_xpehh()],
#'   [loci_xpnsl()]
#' @export
#' @examples
#' x <- example_phased_gt()
#' res <- loci_ehh_stats(x,
#'   ihs = stat_ihs(), nsl = stat_nsl(), ihh12 = stat_ihh12(),
#'   ihs_10 = stat_ihs(cutoff = 0.1)
#' )
#' names(res)
#' identical(res$ihs, loci_ihs(x))
#'
#' xg <- dplyr::group_by(x, population)
#' xp <- loci_ehh_stats(xg,
#'   xpehh = stat_xpehh(), xpnsl = stat_xpnsl(),
#'   pop_a = "pop1", pop_b = "pop2"
#' )
loci_ehh_stats <- function(.x, ..., maf = 0.05, keep_low_freq = FALSE,
                           phased = NULL, pop_a = NULL, pop_b = NULL,
                           n_cores = 1) {
  specs <- list(...)
  if (length(specs) == 0) {
    stop("give at least one statistic, e.g. `ihs = stat_ihs()`",
      call. = FALSE
    )
  }
  nms <- names(specs)
  if (is.null(nms) || any(is.na(nms) | nms == "") || anyDuplicated(nms)) {
    stop("each statistic should have a unique name, e.g. `ihs = stat_ihs()`",
      call. = FALSE
    )
  }
  is_spec <- vapply(specs, inherits, logical(1), what = "tidygensel_stat")
  if (!all(is_spec)) {
    stop("`", nms[!is_spec][1], "` is not a statistic: give each one with ",
      "stat_ihs(), stat_nsl(), stat_ihh12(), stat_xpehh() or stat_xpnsl()",
      call. = FALSE
    )
  }
  xp <- vapply(specs, function(s) .is_xp_stat(s$stat), logical(1))
  if (!any(xp) && (!is.null(pop_a) || !is.null(pop_b))) {
    stop("`pop_a` and `pop_b` are only used by XP-EHH and XP-nSL",
      call. = FALSE
    )
  }
  .scan_multi(.x, specs,
    maf = maf, keep_low_freq = keep_low_freq, phased = phased,
    pop_a = pop_a, pop_b = pop_b, n_cores = n_cores
  )
}

#' @rdname loci_ehh_stats
#' @param cutoff,max_extend,gap_scale,max_gap,trunc_ok,alt,map,n_bins,detailed
#'   the parameters of the statistic, as for the corresponding function
#'   ([loci_ihs()], [loci_nsl()], [loci_ihh12()], [loci_xpehh()] or
#'   [loci_xpnsl()]), with the same defaults. For single-population
#'   statistics, `maf` and `keep_low_freq` (by default those of the call of
#'   `loci_ehh_stats()`) too.
#' @returns `stat_ihs()` and the other `stat_*()` functions return a
#'   statistic and its parameters, for `loci_ehh_stats()`.
#' @export
stat_ihs <- function(maf = NULL, cutoff = 0.05, max_extend = 1e6,
                     gap_scale = 20000, max_gap = 2e5, keep_low_freq = NULL,
                     trunc_ok = FALSE, alt = FALSE,
                     map = c("genetic", "physical"), n_bins = 100,
                     detailed = FALSE) {
  map <- match.arg(map)
  .new_stat("ihs", list(
    maf = maf, keep_low_freq = keep_low_freq, cutoff = cutoff,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = alt, map = map, n_bins = n_bins,
    detailed = detailed
  ))
}

#' @rdname loci_ehh_stats
#' @export
stat_nsl <- function(maf = NULL, max_extend = 100, gap_scale = 20000,
                     max_gap = 2e5, keep_low_freq = NULL, trunc_ok = FALSE,
                     alt = FALSE, n_bins = 100, detailed = FALSE) {
  # (nSL has no cutoff: selscan's cutoff of 0, applied by
  # ehh::scan_params(); and no genetic map)
  .new_stat("nsl", list(
    maf = maf, keep_low_freq = keep_low_freq, cutoff = 0,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = alt, map = "physical", n_bins = n_bins,
    detailed = detailed
  ))
}

#' @rdname loci_ehh_stats
#' @export
stat_ihh12 <- function(maf = NULL, cutoff = 0.05, max_extend = 1e6,
                       gap_scale = 20000, max_gap = 2e5,
                       keep_low_freq = NULL, trunc_ok = FALSE,
                       map = c("genetic", "physical")) {
  map <- match.arg(map)
  # (iHH12 is phased, without alt, and standardised genome-wide)
  .new_stat("ihh12", list(
    maf = maf, keep_low_freq = keep_low_freq, cutoff = cutoff,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = FALSE, map = map, n_bins = 1,
    detailed = FALSE
  ))
}

#' @rdname loci_ehh_stats
#' @export
stat_xpehh <- function(cutoff = 0.05, max_extend = 1e6, gap_scale = 20000,
                       max_gap = 2e5, trunc_ok = FALSE, alt = FALSE,
                       map = c("genetic", "physical")) {
  map <- match.arg(map)
  .new_stat("xpehh", list(
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok, alt = alt, map = map
  ))
}

#' @rdname loci_ehh_stats
#' @export
stat_xpnsl <- function(cutoff = 0.05, max_extend = 100, gap_scale = 20000,
                       max_gap = 2e5, trunc_ok = FALSE, alt = FALSE) {
  .new_stat("xpnsl", list(
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok, alt = alt, map = "physical"
  ))
}

#' @export
print.tidygensel_stat <- function(x, ...) {
  a <- x$args
  shown <- vapply(a, function(v) {
    if (is.null(v)) "(from the call)" else format(v)
  }, character(1))
  cat("<tidygensel statistic: ", x$stat, ">\n", sep = "")
  cat(paste0("  ", format(names(a)), " ", shown, collapse = "\n"), "\n",
    sep = ""
  )
  invisible(x)
}

# a statistic and its parameters, checked as the scans check them (maf and
# keep_low_freq may be NULL: then those of the call of .scan_multi())
.new_stat <- function(stat, args) {
  if (!is.null(args$maf)) .check_maf(args$maf)
  if (!is.null(args$keep_low_freq)) {
    .check_flag(args$keep_low_freq, "keep_low_freq")
  }
  .check_number(args$cutoff, "cutoff", 0, 1)
  .check_number(args$max_extend, "max_extend")
  .check_number(args$gap_scale, "gap_scale", 1)
  .check_number(args$max_gap, "max_gap", 1)
  .check_flag(args$trunc_ok, "trunc_ok")
  .check_flag(args$alt, "alt")
  if (!is.null(args$detailed)) .check_flag(args$detailed, "detailed")
  if (!is.null(args$n_bins)) {
    .check_number(args$n_bins, "n_bins", 1, whole = TRUE)
  }
  structure(list(stat = stat, args = args), class = "tidygensel_stat")
}

.is_xp_stat <- function(stat) stat %in% c("xpehh", "xpnsl")

# whether a statistic uses the distances of a map (nSL and XP-nSL count
# loci)
.uses_map <- function(stat) stat %in% c("ihs", "ihh12", "xpehh")

# The scan of several statistics (`specs`, a named list of statistics made
# by stat_*()), all single-population or all cross-population, returning
# the list of their outputs. The functions loci_ihs(), loci_nsl(),
# loci_ihh12(), loci_xpehh() and loci_xpnsl() call it with one statistic.
# The statistics are split into sets that share a pass over the genotypes
# (.sweep_sets()), and each set is one call of the kernel with several
# ScanParams (ehh_scan_cpp() with a list of parameters).
.scan_multi <- function(.x, specs, maf = 0.05, keep_low_freq = FALSE,
                        phased = NULL, pop_a = NULL, pop_b = NULL,
                        n_cores = 1) {
  .check_gen_tibble(.x)
  .check_n_cores(n_cores)
  stats <- vapply(specs, `[[`, character(1), "stat")
  xp <- .is_xp_stat(stats)
  if (any(xp) && !all(xp)) {
    stop("single-population statistics (iHS, nSL, iHH12) and ",
      "cross-population statistics (XP-EHH, XP-nSL) can not be computed in ",
      "the same call: make one call for each",
      call. = FALSE
    )
  }
  if (all(xp)) {
    return(.scan_multi_xp(.x, specs, pop_a, pop_b, phased, n_cores))
  }
  # the maf and keep_low_freq of the call, for the statistics without their
  # own
  for (k in seq_along(specs)) {
    if (is.null(specs[[k]]$args$maf)) {
      .check_maf(maf)
      specs[[k]]$args$maf <- maf
    }
    if (is.null(specs[[k]]$args$keep_low_freq)) {
      .check_flag(keep_low_freq, "keep_low_freq")
      specs[[k]]$args$keep_low_freq <- keep_low_freq
    }
  }
  .scan_multi_single(.x, specs, phased, n_cores)
}

# The sets of statistics that share a pass over the genotypes: the same
# `key` (what decides the loci and the cores) and, among the statistics
# that use a map, the same map; a statistic without a map joins the first
# set with its key. Returns the set of each statistic and, for each set,
# its first statistic and its map (NA if none of its statistics uses one).
.sweep_sets <- function(specs, key) {
  stats <- vapply(specs, `[[`, character(1), "stat")
  map <- vapply(specs, function(s) s$args$map, character(1))
  map[!.uses_map(stats)] <- NA_character_
  set_key <- character(0)
  set_map <- character(0)
  set <- integer(length(specs))
  # the statistics with a map first, then those without
  for (k in c(which(!is.na(map)), which(is.na(map)))) {
    j <- which(set_key == key[k] & (is.na(map[k]) | set_map %in% map[k]))
    if (!is.na(map[k])) j <- j[!is.na(set_map[j])]
    if (length(j) == 0) {
      set_key <- c(set_key, key[k])
      set_map <- c(set_map, map[k])
      j <- length(set_key)
    }
    set[k] <- j[1]
  }
  first <- match(seq_along(set_key), set)
  list(set = set, first = first, map = set_map)
}

# the parameters of the kernel for a statistic (ehh_scan_cpp(); the fixed
# settings of each statistic, e.g. the cutoff of 0 of nSL, are applied by
# ehh::scan_params(), in src/ehh_results.cpp)
.kernel_params <- function(spec, phased) {
  a <- spec$args
  p <- list(
    stat = spec$stat, phased = phased, cutoff = a$cutoff,
    max_extend = a$max_extend, gap_scale = a$gap_scale,
    max_gap = a$max_gap, trunc_ok = a$trunc_ok, alt = a$alt
  )
  # (XP statistics have no maf)
  if (!.is_xp_stat(spec$stat)) p$maf <- a$maf
  p$min_chunk <- .min_chunk()
  p
}

# the positions used for the distances of a set of statistics (`map`: NA if
# none of them uses a map; nSL and XP-nSL ignore them)
.set_positions <- function(loci, map) {
  if (is.na(map)) loci$position else .map_positions(loci, map)
}

.scan_multi_single <- function(.x, specs, phased, n_cores) {
  stats <- vapply(specs, `[[`, character(1), "stat")
  if (any(stats == "ihh12")) {
    if (!is_phased(.x)) {
      stop("iHH12 is only defined for phased data", call. = FALSE)
    }
  }
  phased <- .resolve_phased(.x, phased)
  if (any(stats == "ihh12") && !phased) {
    stop("iHH12 is only defined for phased data: it can not be computed ",
      "with `phased = FALSE`",
      call. = FALSE
    )
  }
  maf <- vapply(specs, function(s) s$args$maf, numeric(1))
  keep_low_freq <- vapply(specs, function(s) s$args$keep_low_freq, logical(1))
  sets <- .sweep_sets(specs, key = paste(maf, keep_low_freq))
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x, genetic_dist = any(sets$map %in% "genetic"))

  rows_list <- .group_rows(.x)
  grouped <- dplyr::is_grouped_df(.x)
  # the loci of each group, from one pass over the genotypes (in C++: R
  # vectors of one value per locus made the scans of large data sets spend
  # much time in garbage collection): the frequency of the alternate
  # allele, and, for the maf and keep_low_freq of each set, the number of
  # loci used with missing genotypes and the tasks (one per chromosome) of
  # the loci used to build haplotypes (as selscan v3, and its manual: not
  # those with a minor allele frequency below maf, unless keep_low_freq)
  # and of the cores (ehh::locus_role(), in the file src/ehh_results.cpp,
  # the same for iHS, nSL and iHH12)
  loci_sets <- ehh_scan_loci_cpp(fbm, rows_list, loci$big_index,
    loci$chromosome, stats[1],
    maf = maf[sets$first], keep_low_freq = keep_low_freq[sets$first],
    n_cores = n_cores
  )
  freqs <- lapply(loci_sets, function(s) s$freq[[1]])
  for (g in seq_along(sets$first)) {
    for (k in seq_along(rows_list)) {
      n_miss <- loci_sets[[k]]$roles[[g]]$n_missing_retained
      if (n_miss > 0) {
        stop(n_miss, " of the loci used ",
          if (grouped) paste0("in group ", names(rows_list)[k], " "),
          "have missing genotypes; EHH-based statistics require complete ",
          "data (remove loci with missing data, e.g. with ",
          "select_loci_if(loci_missingness(genotypes) == 0), or impute them)",
          call. = FALSE
        )
      }
    }
  }

  out <- vector("list", length(specs))
  names(out) <- names(specs)
  for (g in seq_along(sets$first)) {
    # the tasks of the set (one per group and chromosome)
    tasks <- list()
    task_group <- integer(0)
    for (k in seq_along(rows_list)) {
      grp_tasks <- .chromosome_tasks(loci, loci_sets[[k]]$roles[[g]],
        rows = rows_list[[k]]
      )
      loci_sets[[k]]$roles[g] <- list(NULL)
      tasks <- c(tasks, grp_tasks)
      task_group <- c(task_group, rep(k, length(grp_tasks)))
    }
    in_set <- which(sets$set == g)
    params <- lapply(specs[in_set], .kernel_params, phased = phased)
    res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
      unname(params),
      n_cores = n_cores,
      loci = .scan_loci(loci, .set_positions(loci, sets$map[g])),
      external = TRUE,
      packed = .packed_input()
    )
    # (only the loci of the tasks are needed from now on)
    task_loci <- lapply(tasks, `[[`, "loci_index")
    rm(tasks)
    # the output of each statistic (scores, statuses and standardisation),
    # built in one step for all the groups (.collect_groups())
    for (j in seq_along(in_set)) {
      spec <- specs[[in_set[j]]]
      out[[in_set[j]]] <- .collect_groups(loci, res[[j]], task_loci,
        task_group, freqs,
        groups = names(rows_list), grouped = grouped, stat = spec$stat,
        phased = phased, n_bins = spec$args$n_bins,
        detailed = spec$args$detailed, n_cores = n_cores
      )
      res[j] <- list(NULL)
    }
  }
  out
}

.scan_multi_xp <- function(.x, specs, pop_a, pop_b, phased, n_cores) {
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
  if (is.null(pop_a) || is.null(pop_b) ||
        length(pop_a) != 1 || length(pop_b) != 1) {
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
  # (XP statistics use all the loci that segregate: one key for all)
  sets <- .sweep_sets(specs, key = rep("xp", length(specs)))
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  .check_loci_order(.x, genetic_dist = any(sets$map %in% "genetic"))

  # as in selscan v3.1.0, the loci that segregate in the pooled sample build
  # haplotypes and are the cores (monomorphic loci split no haplotypes, but
  # would count in XP-nSL's distance and change the gap scaling):
  # ehh::locus_role(), in src/ehh_results.cpp; with the frequency of the
  # alternate allele in each population and the number of loci with missing
  # genotypes, from one pass over the genotypes (in C++: R vectors of one
  # value per locus made the scans of large data sets spend much time in
  # garbage collection)
  set <- ehh_scan_loci_cpp(fbm, rows_list, loci$big_index, loci$chromosome,
    specs[[1]]$stat,
    maf = 0, keep_low_freq = FALSE, n_cores = n_cores
  )[[1]]
  freq <- set$freq
  if (set$n_missing > 0) {
    stop(set$n_missing, " loci have missing ",
      "genotypes; EHH-based statistics require complete data (remove loci ",
      "with missing data, e.g. with ",
      "select_loci_if(loci_missingness(genotypes) == 0), or impute them)",
      call. = FALSE
    )
  }
  rows <- c(rows_list[[1]], rows_list[[2]])
  pop <- rep(c(0L, 1L), lengths(rows_list))
  tasks <- .chromosome_tasks(loci, set$roles[[1]], rows = rows, pop = pop)
  rm(set)
  task_loci <- lapply(tasks, `[[`, "loci_index")

  out <- vector("list", length(specs))
  names(out) <- names(specs)
  for (g in seq_along(sets$first)) {
    in_set <- which(sets$set == g)
    params <- lapply(specs[in_set], .kernel_params, phased = phased)
    res <- ehh_scan_cpp(fbm, tasks, .lut_phased(), .lut_unphased(fbm),
      unname(params),
      n_cores = n_cores,
      loci = .scan_loci(loci, .set_positions(loci, sets$map[g])),
      external = TRUE,
      packed = .packed_input()
    )
    # scores, statuses and standardisation (genome-wide)
    for (j in seq_along(in_set)) {
      o <- .scan_output(loci, res[[j]], task_loci,
        stat = specs[[in_set[j]]]$stat, phased = phased, freqs = freq
      )
      res[j] <- list(NULL)
      attr(o, "pop_a") <- pop_a
      attr(o, "pop_b") <- pop_b
      out[[in_set[j]]] <- o
    }
  }
  out
}
