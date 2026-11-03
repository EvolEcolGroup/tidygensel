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

# check that loci are sorted by position within contiguous chromosomes
.check_loci_order <- function(loci) {
  chrom <- as.character(loci$chromosome)
  runs <- rle(chrom)
  if (anyDuplicated(runs$values)) {
    stop("the loci of each chromosome should be contiguous; ",
      "reorder them with tidypopgen::gt_order_loci()",
      call. = FALSE
    )
  }
  pos <- loci$position
  same_chrom <- chrom[-1] == chrom[-length(chrom)]
  if (any(is.na(pos))) {
    stop("loci positions can not be NA", call. = FALSE)
  }
  if (any(diff(pos)[same_chrom] < 0)) {
    stop("loci should be sorted by position within each chromosome; ",
      "reorder them with tidypopgen::gt_order_loci()",
      call. = FALSE
    )
  }
  invisible(loci)
}

# positions used to compute the (genetic) distance between loci
.map_positions <- function(loci, map) {
  if (map == "physical") {
    return(as.numeric(loci$position))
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
  chrom <- as.character(loci$chromosome)
  same_chrom <- chrom[-1] == chrom[-length(chrom)]
  if (any(diff(gpos)[same_chrom] < 0)) {
    stop("`genetic_dist` should not decrease along each chromosome",
      call. = FALSE
    )
  }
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
.check_n_cores <- function(n_cores) {
  .check_number(n_cores, "n_cores", 1,
    getOption("bigstatsr.ncores.max", .Machine$integer.max),
    whole = TRUE
  )
}

.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1 || is.na(x)) {
    stop("`", name, "` should be TRUE or FALSE", call. = FALSE)
  }
  invisible(x)
}

# labels of the status codes returned by the C++ code
.status_labels <- c("not_core", "ok", "edge", "gap", "hets")

# combine the status of the two directions into a single label
.combine_status <- function(status, ok_values) {
  down <- status[, 1]
  up <- status[, 2]
  out <- rep("not_core", length(down))
  core <- down != 0 | up != 0
  # report the first reason to skip (downstream first, as in selscan)
  reason <- ifelse(down > 1, down, ifelse(up > 1, up, 1L))
  out[core] <- .status_labels[reason[core] + 1]
  out[core & out == "ok" & !ok_values] <- "zero_ihh"
  out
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

# genotype counts (n0, n1, n2, n_missing) per locus, for each group
.genotype_counts <- function(.x, rows_list, n_cores) {
  fbm <- .get_fbm(.x)
  loci <- tidypopgen::show_loci(.x)
  genotype_counts_cpp(fbm, rows_list, as.integer(loci$big_index),
    .lut_unphased(fbm),
    n_cores = n_cores
  )
}
