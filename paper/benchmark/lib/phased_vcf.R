# The one piece of the benchmark that does not exist yet.
#
# tidygensel works on a phased `gen_tibble`: a tidypopgen gen_tibble whose
# file backed matrix holds one byte per genotype, with 0|0 = 0, 0|1 = 1,
# 1|1 = 2, missing = 3 and 1|0 = 4, and whose `code256` is
# `tidygensel::code_phased` (see DECISIONS.md section 1). tidypopgen cannot
# yet *read* a phased VCF into such an object: its VCF parser drops the phase
# and writes the unphased codes. That import will be added to tidypopgen;
# until then `read_phased_vcf_stub()` below stops with an explicit message
# and everything around it is ready to run.
#
# Everything else in the benchmark is written as if the function existed, so
# that the day it does, `make tidygensel` runs with no other change.

# ---------------------------------------------------------------------------
#' Read a phased VCF into a phased gen_tibble  [NOT IMPLEMENTED YET]
#'
#' This is the only missing piece of the benchmark. When tidypopgen gains
#' phased VCF import, replace the body of this function with the one line
#' that calls it, for example
#'
#'   tidypopgen::gen_tibble(vcf, backingfile = backingfile, phased = TRUE,
#'                          quiet = quiet, ...)
#'
#' What the import has to do (DECISIONS.md section 1, dev/implementation.md
#' section 1.2):
#'  - write one byte per genotype: 0|0 = 0, 0|1 = 1, 1|1 = 2, missing = 3,
#'    1|0 = 4 (so bytes 0-3 keep their unphased meaning);
#'  - set the FBM's `code256` to `tidygensel::code_phased`, which is what
#'    `tidygensel::is_phased()` tests;
#'  - keep the loci in file order with `chromosome`, `position`, `name`,
#'    `genetic_dist`, `allele_ref`, `allele_alt`;
#'  - refuse (or record) unphased or missing genotypes: the EHH statistics
#'    need complete, phased data;
#'  - stream the file: these VCFs have up to 6.2 M sites and 3,202 samples,
#'    so nothing larger than one locus may be held in memory at a time.
#'
#' @param vcf path to a bgzipped (or plain) VCF, phased, biallelic SNPs only.
#' @param backingfile path of the .bk/.rds backing files to create.
#' @param quiet logical, passed on to the importer.
#' @param ... further arguments for the importer (chunk size, ...).
#' @return a phased `gen_tibble`.
read_phased_vcf_stub <- function(vcf, backingfile, quiet = FALSE, ...) {
  stop(
    "not implemented yet: needs tidypopgen phased VCF import.\n",
    "  tidypopgen cannot yet read a phased VCF into a phased gen_tibble ",
    "(code256 = tidygensel::code_phased, with 1|0 stored as byte 4).\n",
    "  Everything else in paper/benchmark/ is ready; replace the body of ",
    "read_phased_vcf_stub() in paper/benchmark/lib/phased_vcf.R with the ",
    "call to the new importer.\n",
    "  Wanted: ", vcf, " -> ", backingfile, "\n",
    "  To check the pipeline meanwhile, run 06_run_tidygensel.R self-test, ",
    "which builds a tiny phased gen_tibble with ",
    "tidygensel::gen_tibble_phased() instead.",
    call. = FALSE
  )
}

# ---------------------------------------------------------------------------
# Build the gen_tibble of one dataset.
#
# This is deliberately separate from the scans and timed on its own: selscan
# parses its input on every run (its "Input file loaded in ..." line), while
# tidygensel reads the file backed matrix of a gen_tibble that already exists,
# as it would in an analysis where the data are loaded once and many
# statistics are computed. Both numbers are reported (plan.md section 6).
#
# `map_file` is the selscan map file written by 03_genetic_map.R (or by
# 04_simulate.py): <chr> <locus id> <genetic position cM> <physical position>,
# one line per site of the VCF, in the same order. Its third column fills the
# `genetic_dist` column of the loci table, so that selscan and tidygensel
# integrate over exactly the same distances.
build_phased_gt <- function(vcf, backingfile, map_file = NULL,
                            populations = NULL, quiet = FALSE) {
  x <- read_phased_vcf_stub(vcf, backingfile = backingfile, quiet = quiet)
  x <- add_genetic_map(x, map_file)
  x <- add_populations(x, populations)
  x
}

# Fill `genetic_dist` from a selscan map file.
add_genetic_map <- function(x, map_file) {
  if (is.null(map_file)) {
    return(x)
  }
  loci <- tidypopgen::show_loci(x)
  gmap <- read_selscan_map(map_file)
  if (nrow(gmap) != nrow(loci)) {
    stop("the map file has ", nrow(gmap), " rows but the gen_tibble has ",
      nrow(loci), " loci", call. = FALSE)
  }
  if (!all(as.numeric(gmap$pos) == as.numeric(loci$position))) {
    stop("the positions of the map file and of the gen_tibble differ",
      call. = FALSE)
  }
  loci$genetic_dist <- as.numeric(gmap$cM)
  tidypopgen::show_loci(x) <- loci
  x
}

# Attach a population column (a data frame with columns id and population).
add_populations <- function(x, populations) {
  if (is.null(populations)) {
    x$population <- "all"
    return(x)
  }
  i <- match(x$id, populations$id)
  if (anyNA(i)) {
    stop(sum(is.na(i)), " individuals of the gen_tibble are not in the ",
      "population table", call. = FALSE)
  }
  x$population <- as.character(populations$population[i])
  x
}

read_selscan_map <- function(path) {
  if (requireNamespace("data.table", quietly = TRUE)) {
    d <- data.table::fread(path, header = FALSE,
      col.names = c("chr", "id", "cM", "pos"))
    as.data.frame(d)
  } else {
    utils::read.table(path, header = FALSE,
      col.names = c("chr", "id", "cM", "pos"), stringsAsFactors = FALSE)
  }
}

# ---------------------------------------------------------------------------
# The sanity check: a phased gen_tibble built from a haplotype matrix, with
# `tidygensel::gen_tibble_phased()`. This is what `06_run_tidygensel.R
# self-test` uses to exercise every other part of the pipeline on tiny data
# (selscan's example dataset) while read_phased_vcf_stub() is missing.
build_phased_gt_from_haplotypes <- function(haplotypes, map, backingfile,
                                            populations = NULL, quiet = TRUE) {
  n_hap <- nrow(haplotypes)
  if (n_hap %% 2 != 0) {
    stop("the haplotype matrix must have two rows per individual",
      call. = FALSE)
  }
  n_indiv <- n_hap / 2
  ids <- sprintf("ind%04d", seq_len(n_indiv))
  pop <- if (is.null(populations)) rep("all", n_indiv) else populations
  loci <- data.frame(
    name = as.character(map$id),
    chromosome = as.character(map$chr),
    position = as.numeric(map$pos),
    genetic_dist = as.numeric(map$cM),
    allele_ref = "A",
    allele_alt = "T",
    stringsAsFactors = FALSE
  )
  storage.mode(haplotypes) <- "integer"
  tidygensel::gen_tibble_phased(
    haplotypes,
    indiv_meta = data.frame(id = ids, population = pop, stringsAsFactors = FALSE),
    loci = loci, backingfile = backingfile, quiet = quiet
  )
}
