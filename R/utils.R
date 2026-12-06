# Internal helpers shared by the scans

# check that .x is a gen_tibble with diploid individuals only
.check_gen_tibble <- function(.x) {
  if (!inherits(.x, "gen_tbl")) {
    stop("`.x` should be a gen_tibble", call. = FALSE)
  }
  ploidy <- attr(.x$genotypes, "ploidy")
  if (is.null(ploidy) || ploidy != 2) {
    stop("EHH-based statistics are only implemented for diploid data",
      call. = FALSE
    )
  }
  invisible(.x)
}

# decide whether to use the phased or unphased statistics
.resolve_phased <- function(.x, phased) {
  data_phased <- is_phased(.x)
  if (is.null(phased)) {
    return(data_phased)
  }
  if (!is.logical(phased) || length(phased) != 1 || is.na(phased)) {
    stop("`phased` should be NULL, TRUE or FALSE", call. = FALSE)
  }
  if (phased && !data_phased) {
    stop("`phased = TRUE`, but the genotypes are not phased", call. = FALSE)
  }
  phased
}

# integer look up tables used by the C++ code
.lut_phased <- function() {
  m <- phased_bytes
  storage.mode(m) <- "integer"
  m
}

# dosage for each byte (NA for missing and for non-integer dosages)
.lut_unphased <- function(fbm) {
  code <- fbm$code256
  ok <- !is.na(code) & code == round(code) & code >= 0 & code <= 2
  lut <- rep(NA_integer_, 256)
  lut[ok] <- as.integer(code[ok])
  lut
}

# FBM rows of each group (a named list, one element if not grouped)
.group_rows <- function(.x) {
  fbm_rows <- vctrs::vec_data(.x$genotypes)
  if (dplyr::is_grouped_df(.x)) {
    if (length(dplyr::group_vars(.x)) > 1) {
      stop("only one grouping variable is allowed", call. = FALSE)
    }
    idx <- dplyr::group_rows(.x)
    keys <- as.character(dplyr::group_keys(.x)[[1]])
    out <- lapply(idx, function(i) fbm_rows[i])
    names(out) <- keys
  } else {
    out <- list(fbm_rows)
    names(out) <- NA_character_
  }
  out
}

# check, with tidypopgen::is_loci_table_ordered(), that loci are sorted by
# position within contiguous chromosomes, without duplicated positions, and
# (if `genetic_dist = TRUE`) that genetic distances do not decrease
.check_loci_order <- function(.x, genetic_dist = FALSE) {
  tryCatch(
    tidypopgen::is_loci_table_ordered(.x,
      error_on_false = TRUE,
      ignore_genetic_dist = !genetic_dist
    ),
    error = function(e) {
      stop(conditionMessage(e), " (see tidypopgen::gt_order_loci() and ",
        "tidypopgen::find_duplicated_loci())",
        call. = FALSE
      )
    }
  )
  invisible(.x)
}

# positions used to compute the (genetic) distance between loci
.map_positions <- function(loci, map) {
  if (map == "physical") {
    # as selscan's --pmap, physical positions in Mb (so that integrals are
    # on the same scale as selscan's)
    return(as.numeric(loci$position) / 1e6)
  }
  gpos <- as.numeric(loci$genetic_dist)
  if (any(is.na(gpos))) {
    stop("`genetic_dist` contains NAs; use `map = \"physical\"` to use ",
      "physical distances instead",
      call. = FALSE
    )
  }
  if (all(gpos == 0)) {
    stop("all `genetic_dist` values are 0 (no genetic map); use ",
      "`map = \"physical\"` to use physical distances instead",
      call. = FALSE
    )
  }
  # a chromosome without a map (all its loci at the same genetic position)
  # would silently give zero integrals at every core
  chrom <- as.character(loci$chromosome)
  flat <- vapply(split(gpos, factor(chrom, levels = unique(chrom))),
    function(g) length(g) > 1 && max(g) == min(g), logical(1)
  )
  if (any(flat)) {
    stop("chromosome(s) ", paste(names(flat)[flat], collapse = ", "),
      " have no genetic map (all `genetic_dist` values are equal); use ",
      "`map = \"physical\"`, or remove them",
      call. = FALSE
    )
  }
  # (that genetic distances do not decrease is checked by .check_loci_order())
  gpos
}

.check_number <- function(x, name, lower = -Inf, upper = Inf, whole = FALSE) {
  if (!is.numeric(x) || length(x) != 1 || is.na(x) || x < lower ||
    x > upper || (whole && x != round(x))) {
    stop("`", name, "` should be a single ", if (whole) "whole ",
      "number between ", lower, " and ", upper,
      call. = FALSE
    )
  }
  invisible(x)
}

# number of threads: a whole number, at most the number of cores that
# bigstatsr allows (asking OpenMP for a huge number of threads aborts R)
# (bigparallelr sets the option to parallel::detectCores(), which is NA
# when the cores cannot be counted, e.g. in some containers: no bound then)
.check_n_cores <- function(n_cores) {
  max_cores <- getOption("bigstatsr.ncores.max")
  if (length(max_cores) != 1 || is.na(max_cores)) {
    max_cores <- .Machine$integer.max
  }
  .check_number(n_cores, "n_cores", 1, max_cores, whole = TRUE)
}

# maf must leave some loci: loci are kept when their minor allele frequency
# is at least maf, so that with maf = 0.5 only loci with a minor allele
# frequency of exactly 0.5 would be kept (almost all loci would silently be
# dropped)
.check_maf <- function(maf) {
  if (!is.numeric(maf) || length(maf) != 1 || is.na(maf) || maf < 0 ||
    maf >= 0.5) {
    stop("`maf` should be a single number >= 0 and < 0.5", call. = FALSE)
  }
  invisible(maf)
}

.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` should be TRUE or FALSE", call. = FALSE)
  }
  invisible(x)
}

# The output tibble of a scan, for one group (or for the pair of groups of
# an XP scan): the kernel's results of its tasks (`res`, elements of the
# value of ehh_scan_cpp(), with the indices of the loci of each task in
# `task_loci`) become the scores and statuses of every locus of `loci`
# (ehh_results_cpp(), i.e. ehh::locus_result() in src/ehh_results.cpp,
# which also gives the names and order of the columns) and the scores are
# standardised (ehh::standardise_by_freq(): within the `n_bins` frequency
# bins of the first frequency column for iHS and nSL, genome-wide
# otherwise); `freqs` is the list of the frequency columns (freq, or freq_a
# and freq_b)
.scan_output <- function(loci, res, task_loci, stat, phased, freqs,
                         n_bins = 1, detailed = FALSE) {
  # (min_n = 20: the default of standardise_by_freq())
  # (the status is a factor, whose levels are the labels of the locus
  # statuses, ehh::LocusStatus, in code order)
  cols <- ehh_results_cpp(res, task_loci, nrow(loci), stat, phased, freqs,
    n_bins = n_bins, min_n = 20, detailed = detailed
  )
  tibble::new_tibble(
    c(
      list(
        name = loci$name, chromosome = loci$chromosome,
        position = loci$position
      ),
      cols
    ),
    nrow = nrow(loci)
  )
}

# split the retained loci by chromosome into tasks for the C++ code
.chromosome_tasks <- function(loci, retained, is_core, gpos, rows, pop = NULL) {
  chrom <- as.character(loci$chromosome)
  idx <- which(retained)
  by_chrom <- split(idx, factor(chrom[idx], levels = unique(chrom)))
  by_chrom <- by_chrom[lengths(by_chrom) > 0]
  lapply(by_chrom, function(i) {
    list(
      loci_index = i,
      rows = as.integer(rows),
      pop = if (is.null(pop)) integer(0) else as.integer(pop),
      cols = as.integer(loci$big_index[i]),
      pos = as.numeric(loci$position[i]),
      gpos = as.numeric(gpos[i]),
      is_core = as.logical(is_core[i])
    )
  })
}

# counts of alternate and valid (non-missing) alleles at each locus for each
# group, from tidypopgen::loci_alt_freq(): matrices with one row per locus and
# one column per group, in the order of .group_rows() (loci_alt_freq() drops
# dimensions with a single locus or group, so the matrices are rebuilt from
# the known numbers of loci and groups)
.allele_counts <- function(.x, n_cores) {
  n_loci <- tidypopgen::count_loci(.x)
  n_groups <- if (dplyr::is_grouped_df(.x)) dplyr::n_groups(.x) else 1L
  if (dplyr::is_grouped_df(.x)) {
    # type = "matrix": a list of two matrices, n_alt and n_valid (the default
    # for grouped data is a tidy tibble, with one row per locus and group)
    cnt <- tidypopgen::loci_alt_freq(.x,
      as_counts = TRUE, n_cores = n_cores,
      type = "matrix"
    )
  } else {
    cnt <- tidypopgen::loci_alt_freq(.x, as_counts = TRUE, n_cores = n_cores)
  }
  if (!is.list(cnt)) {
    # ungrouped: n_alt and n_valid side by side
    cnt <- matrix(as.numeric(cnt), nrow = n_loci, ncol = 2)
    cnt <- list(n_alt = cnt[, 1], n_valid = cnt[, 2])
  }
  # (as.numeric() and matrix() both copy the counts, so they are only used
  # if loci_alt_freq() did not return a plain matrix of the right shape)
  as_matrix <- function(m) {
    if (is.double(m) && identical(names(attributes(m)), "dim") &&
      all(dim(m) == c(n_loci, n_groups))) {
      return(m)
    }
    matrix(as.numeric(m), nrow = n_loci, ncol = n_groups)
  }
  list(n_alt = as_matrix(cnt$n_alt), n_valid = as_matrix(cnt$n_valid))
}

# Bind the output tibbles of the groups of a scan into one tibble with a
# `group` column, as .bind_groups() does, for outputs with one row per locus
# in every group: `group_output(k)` returns the tibble of group k, whose
# first columns are `name`, `chromosome` and `position` of `loci` (and frees
# what is only needed to compute it, i.e. the results of its tasks). With
# many groups, keeping the tibbles of all the groups and then binding them
# about doubled the peak memory. Instead, only the other columns of each
# group are kept; they are then bound one column at a time, freeing the
# columns of the groups as they are bound, and the columns shared by all
# the groups are repeated at the end.
.collect_groups <- function(group_output, groups, grouped, loci) {
  if (!grouped) {
    return(group_output(1L))
  }
  n_loci <- nrow(loci)
  n_groups <- length(groups)
  shared <- c("name", "chromosome", "position")
  pieces <- vector("list", n_groups)
  for (k in seq_len(n_groups)) {
    out <- group_output(k)
    pieces[[k]] <- as.list(out)[setdiff(names(out), shared)]
    rm(out)
  }
  cols <- list()
  for (j in names(pieces[[1]])) {
    cols[[j]] <- vctrs::list_unchop(lapply(pieces, `[[`, j))
    for (k in seq_len(n_groups)) pieces[[k]][j] <- list(NULL)
  }
  rm(pieces)
  tibble::new_tibble(
    c(
      list(group = rep(groups, each = n_loci)),
      lapply(loci[shared], vctrs::vec_rep, times = n_groups),
      cols
    ),
    nrow = n_loci * n_groups
  )
}

# minimum number of loci in each chunk when the sweeps of a chromosome are
# split between threads (an option, so that the tests can split small
# chromosomes)
.min_chunk <- function() {
  as.integer(getOption("tidygensel.min_chunk", 2000L))
}
