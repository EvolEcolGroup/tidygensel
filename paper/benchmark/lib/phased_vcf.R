# Reading a phased VCF into a phased `gen_tibble`.
#
# tidygensel works on a phased `gen_tibble`: a tidypopgen gen_tibble whose
# file backed matrix holds one byte per genotype, with 0|0 = 0, 0|1 = 1,
# 1|1 = 2, missing = 3 and 1|0 = 4, and whose `code256` is `code_phased`
# (see dev_notes/decisions.md section 1). tidypopgen reads one with
# `gen_tibble(..., phased = TRUE)` (tidypopgen >= 0.4.4.9011 / dev);
# until it did, this file held a stub and the benchmark could time every
# tool but tidygensel.

# ---------------------------------------------------------------------------
#' Read a phased VCF into a phased gen_tibble
#'
#' A thin wrapper on [tidypopgen::gen_tibble()] with `phased = TRUE`, kept so
#' that the benchmark has one place to set the parser and to check what it got
#' back.
#'
#' The importer writes one byte per genotype (0|0 = 0, 0|1 = 1, 1|1 = 2,
#' missing = 3, 1|0 = 4, so bytes 0-3 keep their unphased meaning), sets the
#' FBM's `code256` to `code_phased` -- which is what `is_phased()` tests --
#' keeps the loci in file order, and streams the file, which matters here:
#' the largest of these VCFs has 6.2 M sites and 3,202 samples.
#'
#' @param vcf path to a bgzipped (or plain) VCF, phased, biallelic SNPs only.
#' @param backingfile path of the .bk/.rds backing files to create.
#' @param quiet logical, passed on to the importer.
#' @param ... further arguments for the importer (`chunk_size`, ...).
#' @param names_as_int logical: store the names of the loci as integers
#'   (their index in the VCF), as the vignette recommends for whole
#'   chromosomes. The default is the environment variable `NAMES_AS_INT`
#'   ("0" for character names), else `TRUE`: the re-time of tidygensel 0.1.1
#'   (retime4, December 2026) reads the VCFs with integer names; the runs
#'   before it (December run, retime2, retime2s, retime3) with character
#'   names (`NAMES_AS_INT=0` reproduces them).
#' @return a phased `gen_tibble`.
read_phased_vcf <- function(vcf, backingfile, quiet = FALSE,
                            names_as_int = !identical(
                              Sys.getenv("NAMES_AS_INT"), "0"
                            ), ...) {
  x <- tidypopgen::gen_tibble(vcf,
    backingfile = backingfile, parser = "cpp", phased = TRUE,
    names_as_int = names_as_int, quiet = quiet, ...
  )
  # the statistics read the raw bytes, so a gen_tibble that came back
  # unphased would be scored as unphased data without saying so
  if (!tidypopgen::is_phased(x)) {
    stop("tidypopgen::gen_tibble(phased = TRUE) returned an unphased ",
      "gen_tibble for ", vcf, call. = FALSE)
  }
  x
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
                            populations = NULL, quiet = FALSE,
                            n_cores = NULL) {
  # n_cores: the cores of tidypopgen's VCF reader (NULL: its default,
  # tidypopgen_cores()); timed imports pass the cores they are pinned to
  x <- if (is.null(n_cores)) {
    read_phased_vcf(vcf, backingfile = backingfile, quiet = quiet)
  } else {
    read_phased_vcf(vcf,
      backingfile = backingfile, quiet = quiet, n_cores = n_cores
    )
  }
  x <- add_genetic_map(x, map_file)
  x <- add_populations(x, populations)
  x
}

# Fill `genetic_dist` from a selscan map file, with tidygensel's
# gt_add_genetic_dist(), which converts the genetic positions with strtod(),
# as selscan and gensel do. R's own conversion (data.table::fread(),
# read.table(), used here until tidygensel 0.0.0.9002) is not always
# correctly rounded, and read about 0.03% of the positions of the
# benchmark's maps one unit in the last place away; this changed the last
# digits of a few scores (e.g. 80 of the 1.3 million unphased XP-EHH scores
# of xp_chr1) relative to gensel. Loci are matched by chromosome (ignoring
# a "chr" prefix: the maps of chr6 and chr19 name them 6 and 19) and
# position.
add_genetic_map <- function(x, map_file) {
  if (is.null(map_file)) {
    return(x)
  }
  if (!"gt_add_genetic_dist" %in% getNamespaceExports("tidygensel")) {
    stop(
      "a tidygensel with gt_add_genetic_dist() is needed to read the map ",
      "files exactly",
      call. = FALSE
    )
  }
  tidygensel::gt_add_genetic_dist(x, map_file)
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

# ---------------------------------------------------------------------------
# The sanity check: a phased gen_tibble built from a haplotype matrix, with
# `gen_tibble(..., phased = TRUE)`'s matrix method. This is what
# `06_run_tidygensel.R self-test` uses to exercise every other part of the
# pipeline on tiny data (selscan's example dataset), without a VCF.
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
  tidypopgen::gen_tibble(
    haplotypes,
    indiv_meta = data.frame(id = ids, population = pop, stringsAsFactors = FALSE),
    loci = loci, backingfile = backingfile, phased = TRUE, quiet = quiet
  )
}
