# Phased `gen_tibble`s live in tidypopgen.
#
# The encoding (`code_phased`, `phased_bytes`), the constructor (now
# `gen_tibble(phased = TRUE)`), the test (`is_phased()`) and the accessor
# (`show_haplotypes()`) were first written here, and have since moved to
# tidypopgen, which is where they belong: they describe how a `gen_tibble`
# stores genotypes, not how a selection statistic is computed. tidypopgen
# also reads a phased VCF straight into a phased `gen_tibble`, which this
# package never could.
#
# They are re-exported so that `library(tidygensel)` alone is still enough to
# test whether a `gen_tibble` is phased and look at its haplotypes; phased
# `gen_tibble`s are built with tidypopgen's `gen_tibble(phased = TRUE)`.

#' Phased `gen_tibble`s
#'
#' These are re-exported from tidypopgen, where phased `gen_tibble`s are
#' defined:
#'
#' * [tidypopgen::gen_tibble()], with `phased = TRUE`, builds one, from a
#'   phased VCF file or from a matrix of haplotypes;
#' * [tidypopgen::is_phased()] tests whether a `gen_tibble` holds phased
#'   genotypes;
#' * [tidypopgen::show_haplotypes()] returns the haplotypes as a matrix;
#' * [tidypopgen::code_phased] and [tidypopgen::phased_bytes] describe the
#'   one byte per genotype encoding they are stored in.
#'
#' Every statistic in this package works on phased and on unphased
#' `gen_tibble`s; see [loci_ihs()] for how the choice is made.
#'
#' @name phased
#' @keywords internal
NULL

#' @importFrom tidypopgen is_phased
#' @export
tidypopgen::is_phased

#' @importFrom tidypopgen show_haplotypes
#' @export
tidypopgen::show_haplotypes

#' @importFrom tidypopgen code_phased
#' @export
tidypopgen::code_phased

#' @importFrom tidypopgen phased_bytes
#' @export
tidypopgen::phased_bytes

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
