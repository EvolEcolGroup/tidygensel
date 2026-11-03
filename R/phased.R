#' Encoding of phased genotypes in a `gen_tibble`
#'
#' Phased diploid genotypes are stored in the same file backed matrix
#' (a [bigstatsr::FBM.code256]) as unphased ones, using one byte per genotype:
#'
#' | byte | genotype | dosage (`code256`) |
#' |------|----------|--------------------|
#' | 0    | `0|0`    | 0                  |
#' | 1    | `0|1`    | 1                  |
#' | 2    | `1|1`    | 2                  |
#' | 3    | missing  | `NA`               |
#' | 4    | `1|0`    | 1                  |
#'
#' Bytes 0 to 3 have the same meaning as in unphased data (where byte 3 is
#' the missing value written by `tidypopgen`), so that code that writes or
#' reads the raw bytes keeps working; only the second orientation of a
#' heterozygote (`1|0`) uses a new byte. The `code256` of the matrix,
#' `code_phased`, translates each byte into a dosage, so that all `tidypopgen`
#' functions (which decode genotypes through `code256`) see phased data as
#' ordinary unphased dosages. `code_phased` is also how phased data are
#' recognised: it differs from the codes used by `bigsnpr` and `tidypopgen`
#' for unphased (`CODE_012`), imputed (`CODE_IMPUTE_PRED`) and dosage
#' (`CODE_DOSAGE`) data, as it is the only one that decodes byte 4 as 1.
#'
#' `phased_bytes` gives, for each byte, the alleles carried by the first and
#' second haplotype of an individual (`NA` for missing, and for bytes that are
#' not used).
#'
#' @format `code_phased` is a numeric vector of length 256. `phased_bytes` is
#'   an integer matrix with 256 rows (bytes 0 to 255) and two columns (`hap1`
#'   and `hap2`).
#' @seealso [is_phased()], [gen_tibble_phased()]
#' @name phased_encoding
#' @examples
#' code_phased[1:6]
#' phased_bytes[1:6, ]
NULL

#' @rdname phased_encoding
#' @export
code_phased <- c(0, 1, 2, NA, 1, rep(NA_real_, 251))

#' @rdname phased_encoding
#' @export
phased_bytes <- local({
  m <- matrix(NA_integer_,
    nrow = 256, ncol = 2,
    dimnames = list(NULL, c("hap1", "hap2"))
  )
  m[1, ] <- c(0L, 0L) # byte 0: 0|0
  m[2, ] <- c(0L, 1L) # byte 1: 0|1
  m[3, ] <- c(1L, 1L) # byte 2: 1|1
  # byte 3: missing (NA, NA)
  m[5, ] <- c(1L, 0L) # byte 4: 1|0
  m
})

# the byte that encodes each phased genotype, indexed by 1 + 2 * hap1 + hap2
# (i.e. 0|0, 0|1, 1|0, 1|1)
.phased_genotype_byte <- c(0L, 1L, 4L, 2L)
.phased_missing_byte <- 3L

#' Test whether a `gen_tibble` contains phased genotypes
#'
#' Phased genotypes are recognised by the `code256` of their file backed
#' matrix, which has to be identical to [code_phased].
#'
#' @param .x a [`tidypopgen::gen_tibble`], or its `genotypes` column.
#' @returns `TRUE` if the genotypes are phased, `FALSE` otherwise.
#' @export
#' @examples
#' haps <- matrix(c(
#'   0, 1, 1,
#'   1, 1, 0,
#'   0, 0, 1,
#'   0, 1, 1
#' ), nrow = 4, byrow = TRUE)
#' loci <- data.frame(
#'   name = paste0("rs", 1:3), chromosome = 1, position = c(10, 20, 30),
#'   genetic_dist = 0, allele_ref = "A", allele_alt = "T"
#' )
#' indiv <- data.frame(id = c("a", "b"), population = "pop1")
#' x <- gen_tibble_phased(haps, indiv_meta = indiv, loci = loci, quiet = TRUE)
#' is_phased(x)
is_phased <- function(.x) {
  fbm <- .get_fbm(.x)
  identical(fbm$code256, code_phased)
}

# stop if the genotypes are not phased
stopifnot_phased <- function(.x) {
  if (!is_phased(.x)) {
    stop(
      "the genotypes are not phased (their code256 is not `code_phased`)",
      call. = FALSE
    )
  }
  invisible(.x)
}

# the FBM of a gen_tibble or of its genotypes column
.get_fbm <- function(.x) {
  if (inherits(.x, "data.frame")) {
    if (!"genotypes" %in% names(.x)) {
      stop(".x should be a gen_tibble", call. = FALSE)
    }
    .x <- .x$genotypes
  }
  fbm <- attr(.x, "fbm")
  if (is.null(fbm)) {
    stop("`.x` has no file backed matrix of genotypes", call. = FALSE)
  }
  fbm
}

#' Create a `gen_tibble` of phased genotypes from a matrix of haplotypes
#'
#' This is a simple constructor of phased `gen_tibble` objects, mostly meant
#' for testing and for small datasets (the haplotypes are held in memory).
#' Reading phased data from VCF files is left to `tidypopgen`.
#'
#' @param haplotypes a matrix with two rows per individual (the first and
#'   second haplotype of individual `i` are rows `2 * i - 1` and `2 * i`) and
#'   one column per locus, containing 0 (reference allele), 1 (alternate
#'   allele) or `NA` (missing). If either haplotype of an individual is
#'   missing at a locus, the whole genotype is set to missing.
#' @param indiv_meta a data frame with information on each individual (one row
#'   per individual), including an `id` column, as for
#'   [tidypopgen::gen_tibble()].
#' @param loci a data frame with information on each locus, as for
#'   [tidypopgen::gen_tibble()] (columns `name`, `chromosome`, `position`,
#'   `genetic_dist`, `allele_ref` and `allele_alt`).
#' @param backingfile the path, without extension, of the backing files to
#'   create. If `NULL` (the default), a temporary file is used.
#' @param quiet if `TRUE`, the messages from [tidypopgen::gen_tibble()] are not
#'   shown.
#' @param ... further arguments passed to [tidypopgen::gen_tibble()] (except
#'   `ploidy`: phased `gen_tibble`s are diploid).
#' @returns a phased [`tidypopgen::gen_tibble`] (see [phased_encoding]).
#' @export
#' @inherit is_phased examples
gen_tibble_phased <- function(haplotypes, indiv_meta, loci,
                              backingfile = NULL, quiet = FALSE, ...) {
  if (inherits(haplotypes, "data.frame")) {
    haplotypes <- as.matrix(haplotypes)
  }
  if (!is.matrix(haplotypes) || !is.numeric(haplotypes)) {
    stop("'haplotypes' should be a numeric matrix", call. = FALSE)
  }
  if (any(!haplotypes %in% c(0, 1, NA))) {
    stop("'haplotypes' should only contain 0, 1 or NA", call. = FALSE)
  }
  if ("ploidy" %in% names(list(...))) {
    stop("phased gen_tibbles are diploid: 'ploidy' can not be set",
      call. = FALSE
    )
  }
  if (nrow(haplotypes) %% 2 != 0) {
    stop("'haplotypes' should have two rows per individual", call. = FALSE)
  }
  n_ind <- nrow(haplotypes) / 2
  h1 <- haplotypes[seq(1, by = 2, length.out = n_ind), , drop = FALSE]
  h2 <- haplotypes[seq(2, by = 2, length.out = n_ind), , drop = FALSE]
  # build an ordinary (unphased) gen_tibble, so that tidypopgen validates the
  # metadata and creates the backing files
  x <- tidypopgen::gen_tibble(h1 + h2,
    indiv_meta = indiv_meta, loci = loci,
    backingfile = backingfile, quiet = TRUE, ...
  )
  # then overwrite the bytes with the phased ones and set the code
  bytes <- .phased_genotype_byte[1 + 2 * h1 + h2]
  bytes[is.na(bytes)] <- .phased_missing_byte
  fbm <- .get_fbm(x)
  fbm[] <- as.raw(bytes)
  fbm$code256 <- code_phased
  fbm$save()
  attr(x$genotypes, "fbm_md5sum") <- tools::md5sum(fbm$rds)
  tidypopgen::gt_save(x, quiet = quiet)
  x
}

#' Show the haplotypes of a phased `gen_tibble`
#'
#' @param .x a phased [`tidypopgen::gen_tibble`].
#' @param indiv_indices the indices of the individuals (rows of `.x`) to show.
#' @param loci_indices the indices of the loci to show.
#' @returns an integer matrix with two rows per individual (its first and
#'   second haplotype) and one column per locus, with 0 for the reference
#'   allele, 1 for the alternate allele and `NA` for missing genotypes.
#' @export
#' @inherit is_phased examples
show_haplotypes <- function(.x, indiv_indices = NULL, loci_indices = NULL) {
  stopifnot_phased(.x)
  fbm <- .get_fbm(.x)
  rows <- vctrs::vec_data(.x$genotypes)
  cols <- tidypopgen::show_loci(.x)$big_index
  if (!is.null(indiv_indices)) rows <- rows[indiv_indices]
  if (!is.null(loci_indices)) cols <- cols[loci_indices]
  # read the raw bytes (code256 = 0:255 returns the bytes themselves)
  raw_fbm <- fbm$copy(code = as.numeric(0:255))
  bytes <- raw_fbm[rows, cols, drop = FALSE]
  haps <- matrix(NA_integer_, nrow = 2 * length(rows), ncol = length(cols))
  haps[seq(1, by = 2, length.out = length(rows)), ] <- phased_bytes[bytes + 1, 1]
  haps[seq(2, by = 2, length.out = length(rows)), ] <- phased_bytes[bytes + 1, 2]
  ids <- .x$id
  if (!is.null(indiv_indices)) ids <- ids[indiv_indices]
  rownames(haps) <- paste0(
    rep(ids, each = 2),
    rep(c("_1", "_2"), times = length(ids))
  )
  colnames(haps) <- tidypopgen::show_loci(.x)$name[
    if (is.null(loci_indices)) seq_along(cols) else loci_indices
  ]
  haps
}
