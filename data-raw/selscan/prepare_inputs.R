# Prepare inputs for selscan from its example data (github.com/szpiech/selscan,
# directory example/), so that each population has an even number of
# haplotypes (to be paired into diploid individuals), and write VCF files for
# the unphased statistics.
# Usage: Rscript prepare_inputs.R <selscan example dir> <output dir>
args <- commandArgs(trailingOnly = TRUE)
ex <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

read_hap <- function(f) as.matrix(data.table::fread(f, header = FALSE))
read_map <- function(f) {
  m <- data.table::fread(f, header = FALSE)
  names(m) <- c("chr", "id", "gpos", "pos")
  m
}
write_hap <- function(h, f) {
  data.table::fwrite(as.data.frame(h), f, sep = " ", col.names = FALSE)
}
# VCF with genotypes of individuals made of consecutive pairs of haplotypes
write_vcf <- function(h, map, f, sep) {
  n_ind <- nrow(h) / 2
  h1 <- h[seq(1, by = 2, length.out = n_ind), , drop = FALSE]
  h2 <- h[seq(2, by = 2, length.out = n_ind), , drop = FALSE]
  gt <- matrix(paste0(h1, sep, h2), nrow = n_ind)
  body <- data.frame(
    CHROM = map$chr, POS = map$pos, ID = map$id, REF = "A", ALT = "T",
    QUAL = ".", FILTER = "PASS", INFO = ".", FORMAT = "GT"
  )
  body <- cbind(body, t(gt))
  names(body) <- c(
    "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
    "FORMAT", paste0("ind", seq_len(n_ind))
  )
  writeLines("##fileformat=VCFv4.2", f)
  data.table::fwrite(body, f, sep = "\t", append = TRUE, col.names = TRUE,
    quote = FALSE
  )
}

# single population: all 50 haplotypes of example.hap
h <- read_hap(file.path(ex, "example.hap"))
map <- read_map(file.path(ex, "example.map"))
write_hap(h, file.path(out, "pop.hap"))
data.table::fwrite(map, file.path(out, "pop.map"), sep = " ", col.names = FALSE)
write_vcf(h, map, file.path(out, "pop.unphased.vcf"), "/")

# two populations: the first 124 haplotypes of each population of example2
h1 <- read_hap(file.path(ex, "example2.p1.hap"))[1:124, ]
h2 <- read_hap(file.path(ex, "example2.p2.hap"))[1:124, ]
map2 <- read_map(file.path(ex, "example2.map"))
write_hap(h1, file.path(out, "xp1.hap"))
write_hap(h2, file.path(out, "xp2.hap"))
data.table::fwrite(map2, file.path(out, "xp.map"), sep = " ", col.names = FALSE)
write_vcf(h1, map2, file.path(out, "xp1.unphased.vcf"), "/")
write_vcf(h2, map2, file.path(out, "xp2.unphased.vcf"), "/")

saveRDS(
  list(pop = list(h = h, map = map), xp = list(h1 = h1, h2 = h2, map = map2)),
  file.path(out, "inputs.rds")
)
