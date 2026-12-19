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
# whether the scans use the packed input of the kernel (the genotypes packed
# two bits per individual, as gensel stores them; ehh_scan_cpp(packed =
# TRUE)) rather than the bytes of the FBM: the internal option
# tidygensel.packed_input, set only by the tests that compare the two
.packed_input <- function() {
  isTRUE(getOption("tidygensel.packed_input", FALSE))
}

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
  if (anyNA(gpos)) {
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
  # would silently give zero integrals at every core; chromosomes are contiguous
  # and genetic_dist is non-decreasing (checked by .check_loci_order())
  flat_chr <- ehh_flat_chroms_cpp(loci$chromosome, gpos)
  if (length(flat_chr) > 0L) {
    stop("chromosome(s) ",
      paste(flat_chr, collapse = ", "),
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

# the tasks for the C++ code (one per chromosome) of a set of the loci of a
# scan (an element of the value of ehh_scan_loci_cpp(): the indices of the
# retained loci of each chromosome, in `loci`, and whether each is a core),
# with the FBM rows of the individuals (and, for XP statistics, their
# populations). The FBM columns and the positions of the loci of each task
# are taken by ehh_scan_cpp() from the vectors of all the loci
# (.scan_loci()), rather than copied for each task (vectors of one value
# per locus made the scans of large data sets spend much time in garbage
# collection)
.chromosome_tasks <- function(loci, set, rows, pop = NULL) {
  out <- set$tasks
  if (length(out) == 0L) {
    return(list())
  }
  rows_int <- as.integer(rows)
  pop_int <- if (is.null(pop)) integer(0) else as.integer(pop)
  names(out) <- as.character(loci$chromosome[set$first])
  for (k in seq_along(out)) {
    out[[k]] <- list(
      loci_index = out[[k]]$loci_index,
      rows = rows_int,
      pop = pop_int,
      is_core = out[[k]]$is_core
    )
  }
  out
}

# the FBM columns and the positions (physical, and those used for the
# distances: `gpos`) of all the loci, from which ehh_scan_cpp() takes those
# of the loci of each task (see .chromosome_tasks())
.scan_loci <- function(loci, gpos) {
  list(cols = loci$big_index, pos = loci$position, gpos = gpos)
}

# The output tibble of a scan with one row per locus in every group, with a
# `group` column when the gen_tibble is grouped (as .bind_groups() gives):
# the rows of the groups one after the other, each as .scan_output() gives
# for one group. `res` and `task_loci` are the results and the loci of
# every task, `task_group` the group of each task, and `freqs` the
# frequencies of each group. The long columns are allocated once and filled
# by the groups in parallel (ehh_results_groups_cpp()), and the columns
# shared by all the groups are repeated. Building a tibble per group and
# binding them copied every column twice in serial R code: with the 26
# populations of a human chromosome 19 this took a third of the time of a
# scan on 4 threads, and doubled its peak memory.
.collect_groups <- function(loci, res, task_loci, task_group, freqs, groups,
                            grouped, stat, phased, n_bins = 1,
                            detailed = FALSE, n_cores = 1) {
  if (!grouped) {
    return(.scan_output(loci, res, task_loci,
      stat = stat, phased = phased, freqs = freqs[1], n_bins = n_bins,
      detailed = detailed
    ))
  }
  n_loci <- nrow(loci)
  n_groups <- length(groups)
  # (min_n = 20: the default of standardise_by_freq())
  cols <- ehh_results_groups_cpp(res, task_loci, as.integer(task_group),
    n_loci, stat, phased, freqs,
    n_bins = n_bins, min_n = 20, detailed = detailed, n_cores = n_cores
  )
  tibble::new_tibble(
    c(
      list(group = rep(groups, each = n_loci)),
      lapply(loci[c("name", "chromosome", "position")], .rep_times,
        times = n_groups, n_cores = n_cores
      ),
      cols
    ),
    nrow = n_loci * n_groups
  )
}

# x repeated `times` times (as vctrs::vec_rep()), in C++ for the usual types
# of the columns of a loci table
.rep_times <- function(x, times, n_cores = 1) {
  plain <- is.null(attributes(x)) &&
    (is.integer(x) || is.double(x) || is.character(x))
  if (plain || (is.factor(x) && !is.ordered(x) &&
    identical(names(attributes(x)), c("levels", "class")))) {
    ehh_rep_times_cpp(x, times, n_cores)
  } else {
    vctrs::vec_rep(x, times = times)
  }
}

# minimum number of loci in each chunk when the sweeps of a chromosome are
# split between threads (an option, so that the tests can split small
# chromosomes)
.min_chunk <- function() {
  as.integer(getOption("tidygensel.min_chunk", 2000L))
}
