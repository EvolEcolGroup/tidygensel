#' Example phased data
#'
#' A small phased [`tidypopgen::gen_tibble`], with 62 diploid individuals from
#' each of two populations (`pop1` and `pop2`) typed at 2000 loci of a single
#' chromosome, with a genetic map. These are the first 2000 loci of the
#' two-population example distributed with selscan (Szpiech & Hernandez
#' 2014), keeping 124 haplotypes per population. The backing files are
#' written to a temporary directory.
#'
#' @param backingfile the path, without extension, of the backing files to
#'   create. If `NULL` (the default), a temporary file is used.
#' @returns a phased `gen_tibble`.
#' @export
#' @examples
#' x <- example_phased_gt()
#' x
#' is_phased(x)
example_phased_gt <- function(backingfile = NULL) {
  ex <- readRDS(system.file("extdata", "example_phased.rds",
    package = "tidygensel"
  ))
  haps <- ex$haplotypes
  storage.mode(haps) <- "integer"
  tidypopgen::gen_tibble(haps,
    indiv_meta = ex$indiv_meta, loci = ex$loci,
    backingfile = backingfile, phased = TRUE, quiet = TRUE
  )
}
