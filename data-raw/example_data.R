# Example data shipped with tidygensel: the first 2000 loci of the
# two-population example of selscan (github.com/szpiech/selscan, directory
# example/, files example2.p1.hap, example2.p2.hap and example2.map; GPL-3),
# keeping the first 124 haplotypes of each population (62 diploid
# individuals).
# Usage: Rscript data-raw/example_data.R <dir with inputs.rds from
#   data-raw/selscan/prepare_inputs.R>
args <- commandArgs(trailingOnly = TRUE)
inp <- readRDS(file.path(args[1], "inputs.rds"))$xp
n_loci <- 2000
haps <- rbind(inp$h1[, 1:n_loci], inp$h2[, 1:n_loci])
storage.mode(haps) <- "raw"
map <- inp$map[1:n_loci, ]
example <- list(
  haplotypes = haps,
  loci = data.frame(
    name = map$id, chromosome = map$chr, position = as.integer(map$pos),
    genetic_dist = map$gpos, allele_ref = "A", allele_alt = "T"
  ),
  indiv_meta = data.frame(
    id = c(paste0("p1_", 1:62), paste0("p2_", 1:62)),
    population = rep(c("pop1", "pop2"), each = 62)
  )
)
saveRDS(example, "inst/extdata/example_phased.rds", compress = "xz")
