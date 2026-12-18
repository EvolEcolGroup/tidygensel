# Example data shipped with tidygensel (example_phased_gt()): two populations
# of 50 diploid individuals typed on a chromosome of 4 Mb, simulated with
# msprime by data-raw/example_data.py, with a sweep in pop1 at 2 Mb (see
# that script for the model).
#
# Usage:
#   python3 data-raw/example_data.py <dir>/example
#   Rscript data-raw/example_data.R <dir>/example
# (from the root of the package; writes inst/extdata/example_phased.rds)
args <- commandArgs(trailingOnly = TRUE)
prefix <- args[1]
info <- jsonlite::fromJSON(paste0(prefix, ".json"))
sites <- utils::read.delim(paste0(prefix, ".tsv"),
  colClasses = c("integer", "character")
)
stopifnot(nrow(sites) == info$n_sites)
n_ind <- info$n_individuals
n_hap <- 4 * n_ind

# one row per haplotype (two per individual), one column per locus
haps <- vapply(strsplit(sites$alleles, "", fixed = TRUE),
  function(a) as.raw(a == "1"), raw(n_hap)
)
stopifnot(identical(dim(haps), c(as.integer(n_hap), nrow(sites))))

# the ancestral allele is the reference allele; random bases
set.seed(2026)
ref <- sample(c("A", "C", "G", "T"), nrow(sites), replace = TRUE)
alt <- vapply(ref, function(b) sample(setdiff(c("A", "C", "G", "T"), b), 1),
  character(1),
  USE.NAMES = FALSE
)

example <- list(
  haplotypes = haps,
  loci = data.frame(
    name = paste0("1_", sites$position),
    chromosome = 1L,
    position = sites$position,
    # a uniform map: recombination rate 1e-8 per bp is 1 cM per Mb
    genetic_dist = sites$position * info$recombination_rate * 100,
    allele_ref = ref,
    allele_alt = alt
  ),
  indiv_meta = data.frame(
    id = c(paste0("p1_", seq_len(n_ind)), paste0("p2_", seq_len(n_ind))),
    population = rep(c("pop1", "pop2"), each = n_ind)
  )
)
saveRDS(example, "inst/extdata/example_phased.rds", compress = "xz")
