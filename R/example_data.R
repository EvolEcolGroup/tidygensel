#' Example phased data
#'
#' A small phased [`tidypopgen::gen_tibble`], with 50 diploid individuals from
#' each of two populations (`pop1` and `pop2`) typed at 14,922 biallelic
#' loci of a chromosome of 4 Mb, with a genetic map. The data were
#' simulated with msprime (Baumdicker et al. 2022): the two populations
#' (each of 10,000 diploid individuals) split 2,000 generations ago, and in
#' `pop1` a new beneficial allele at 2 Mb (selection coefficient 0.05) has
#' since swept to a frequency of 0.8 (an incomplete hard sweep); `pop2` is
#' neutral. The recombination rate is 1e-8 per bp (1 cM per Mb, the genetic
#' map), and the mutation rate 1.25e-8 per bp. The reference allele is the
#' ancestral one. The loci are named `1_<position>`. The script that
#' simulated them is in the `data-raw/` folder of the package's source.
#' The backing files are written to a temporary directory.
#'
#' @param backingfile the path, without extension, of the backing files to
#'   create. If `NULL` (the default), a temporary file is used.
#' @returns a phased `gen_tibble`.
#' @references
#' Baumdicker F, Bisschop G, Goldstein D, et al. (2022) Efficient ancestry
#' and mutation simulation with msprime 1.0. Genetics 220: iyab229.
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
