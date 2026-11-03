# 00 - selscan's example data as two tiny datasets of the "test" profile, so
# that the whole pipeline (every runner, the accuracy comparisons, the tables)
# can be run end to end in a few minutes, without downloads or bcftools:
#
#   example     example.hap / example.map: 50 haplotypes (25 individuals)
#               x 8,324 loci, single population
#   example_xp  example2.p1.hap and example2.p2.hap, first 124 haplotypes of
#               each (62 individuals in populations "a" and "b"), 12,920 loci
#
# Usage: Rscript 00_example_data.R [selscan example directory]
#   (default: the example/ directory of the selscan sources unpacked by
#    01b_build_tools.sh, $BENCH_WORK/src/selscan-*/example)
#
# Then, for instance:
#   export PROFILE=test GRID_selscan21=full GRID_rehh=full GRID_hapbin=full
#   bash 05_run_selscan.sh; bash 05_run_selscan.sh --accuracy
#   bash 05b_run_hapbin.sh; Rscript 05c_run_rehh.R
#   Rscript 06_run_tidygensel.R all; Rscript 06_run_tidygensel.R accuracy
#   Rscript 07_compare_outputs.R; Rscript 08_tables.R
# (`make PROFILE=test test-pipeline` does exactly this.)
#
# It writes into FILT_DIR what 02_filter.sh and 03_genetic_map.R write for the
# real data (bgzipped phased VCFs with IDs, selscan map files, site and sample
# lists, the pooled VCF of the cross population dataset, the Table 1 counts),
# plus what bcftools would otherwise make for hapbin (05b_run_hapbin.sh): the
# IMPUTE hap files, with the iHS input restricted to MAF >= P_MAF. And, since
# tidypopgen cannot read phased VCFs yet, the haplotype matrices from which
# 06_run_tidygensel.R builds the gen_tibbles of these two datasets with
# tidygensel::gen_tibble_phased() (the real datasets go through the stub).

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))
cfg <- read_config()
args <- commandArgs(trailingOnly = TRUE)
ex <- if (length(args)) args[1] else {
  cand <- Sys.glob(file.path(cfg$BENCH_WORK, "src", "selscan-*", "example"))
  if (!length(cand)) {
    stop("no selscan example directory: run 01b_build_tools.sh selscan21, ",
      "or give the path", call. = FALSE)
  }
  cand[1]
}
filt <- cfg$FILT_DIR
hb <- file.path(cfg$BENCH_WORK, "hapbin_input")
dir.create(filt, showWarnings = FALSE, recursive = TRUE)
dir.create(hb, showWarnings = FALSE, recursive = TRUE)
maf <- as.numeric(cfg$P_MAF)

read_hap <- function(f) {
  x <- scan(f, what = integer(), quiet = TRUE)
  n_loci <- length(scan(f, what = "", nlines = 1, quiet = TRUE))
  matrix(x, ncol = n_loci, byrow = TRUE)
}
read_map <- function(f) {
  m <- utils::read.table(f, stringsAsFactors = FALSE)
  names(m) <- c("chr", "id", "cM", "pos")
  m
}

# A bgzipped phased VCF (haplotypes in rows, two per individual).
write_vcf <- function(h, map, ids, path) {
  n <- nrow(h) / 2
  gt <- matrix(paste0(h[seq(1, by = 2, length.out = n), ], "|",
    h[seq(2, by = 2, length.out = n), ]), nrow = n)
  body <- cbind(map$chr, map$pos, map$id, "A", "T", ".", "PASS", ".", "GT", t(gt))
  plain <- sub("\\.gz$", "", path)
  writeLines(c("##fileformat=VCFv4.2",
    sprintf("##contig=<ID=%s>", map$chr[1]),
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
      "FORMAT", ids), collapse = "\t")), plain)
  utils::write.table(body, plain, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = FALSE, append = TRUE)
  if (system2("bgzip", c("-f", shQuote(plain))) != 0) stop("bgzip failed")
  path
}

write_map <- function(map, path) {
  utils::write.table(map, path, sep = " ", quote = FALSE, row.names = FALSE,
    col.names = FALSE)
}

# IMPUTE hap file (one row per locus) + its map, for hapbin.
write_hapbin <- function(h, map, prefix, map_file = paste0(prefix, ".map")) {
  utils::write.table(t(h), paste0(prefix, ".hap"), sep = " ", quote = FALSE,
    row.names = FALSE, col.names = FALSE)
  writeLines(map$id, paste0(prefix, ".ids"))
  m <- map
  if (cfg$MAP_MODE == "physical") m$cM <- sprintf("%.6f", m$pos / 1e6)
  write_map(m, map_file)
}

summary_row <- function(name, h, vcf) {
  p <- colMeans(h)
  data.frame(dataset = name, n_indiv = nrow(h) / 2, n_hap = nrow(h),
    n_sites = ncol(h), n_sites_maf = sum(pmin(p, 1 - p) >= maf), vcf = vcf)
}

# ------------------------------------------------------------- example
h <- read_hap(file.path(ex, "example.hap"))
map <- read_map(file.path(ex, "example.map"))
stopifnot(ncol(h) == nrow(map), nrow(h) %% 2 == 0)
ids <- sprintf("ind%02d", seq_len(nrow(h) / 2))
vcf <- write_vcf(h, map, ids, file.path(filt, "example.vcf.gz"))
write_map(map, file.path(filt, "example.map"))
utils::write.table(map[, c("chr", "pos", "id")], file.path(filt, "example.sites.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(ids, file.path(filt, "example.samples"))
saveRDS(list(haplotypes = h, map = map, ids = ids, populations = NULL),
  file.path(filt, "example.haps.rds"))
p <- colMeans(h)
keep <- pmin(p, 1 - p) >= maf # what bcftools view -q maf:minor keeps
write_hapbin(h[, keep], map[keep, ], file.path(hb, "example.ihs"))
file.create(file.path(hb, "example.ihs.done"))
rows <- list(summary_row("example", h, vcf))

# ---------------------------------------------------------- example_xp
h1 <- read_hap(file.path(ex, "example2.p1.hap"))[1:124, ]
h2 <- read_hap(file.path(ex, "example2.p2.hap"))[1:124, ]
map2 <- read_map(file.path(ex, "example2.map"))
ids_a <- sprintf("a%02d", seq_len(62))
ids_b <- sprintf("b%02d", seq_len(62))
vcf_a <- write_vcf(h1, map2, ids_a, file.path(filt, "example_xp.a.vcf.gz"))
vcf_b <- write_vcf(h2, map2, ids_b, file.path(filt, "example_xp.b.vcf.gz"))
write_vcf(rbind(h1, h2), map2, c(ids_a, ids_b), file.path(filt, "example_xp.pooled.vcf.gz"))
write_map(map2, file.path(filt, "example_xp.map"))
utils::write.table(map2[, c("chr", "pos", "id")], file.path(filt, "example_xp.sites.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
writeLines(ids_a, file.path(filt, "example_xp.a.samples"))
writeLines(ids_b, file.path(filt, "example_xp.b.samples"))
writeLines(c(ids_a, ids_b), file.path(filt, "example_xp.samples"))
saveRDS(list(haplotypes = rbind(h1, h2), map = map2, ids = c(ids_a, ids_b),
  populations = rep(c("a", "b"), each = 62)), file.path(filt, "example_xp.haps.rds"))
# hapbin: every site in both populations, one map
write_hapbin(h1, map2, file.path(hb, "example_xp.a"), file.path(hb, "example_xp.xpehh.map"))
write_hapbin(h2, map2, file.path(hb, "example_xp.b"), file.path(hb, "example_xp.xpehh.map"))
file.create(file.path(hb, "example_xp.xpehh.done"))
rows[[2]] <- summary_row("example_xp.a", h1, vcf_a)
rows[[3]] <- summary_row("example_xp.b", h2, vcf_b)

# ------------------------------------------------------- Table 1 counts
st <- file.path(filt, "sites.tsv")
old <- if (file.exists(st)) utils::read.delim(st, stringsAsFactors = FALSE) else NULL
new <- do.call(rbind, rows)
if (!is.null(old)) old <- old[!old$dataset %in% new$dataset, , drop = FALSE]
utils::write.table(rbind(old, new), st, sep = "\t", quote = FALSE, row.names = FALSE)
print(new[, 1:5], row.names = FALSE)
message("example datasets written to ", filt)
