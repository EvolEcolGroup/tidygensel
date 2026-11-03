# Build large, realistic benchmark datasets from selscan's example haplotypes.
#
# Usage:
#   Rscript benchmarks/make_data.R <inputs.rds> <out_dir> <name> \
#     [n_ind_per_pop=500] [n_loci=100000] [n_chrom=1] [seg_kb=100] \
#     [mut=0.001] [seed=1] [selscan=1]
#
# <inputs.rds> is the list written by data-raw/selscan/prepare_inputs.R
# (xp$h1 and xp$h2: 124 haplotypes x 12920 loci of two populations; xp$map).
#
# Loci: the 12920 loci of the example map are tiled (end to end, positions
# shifted by the span of the map) until there are n_loci loci; in each tile
# the source haplotypes of each population are randomly permuted, so that
# tiles are not copies of each other. The loci are split into n_chrom
# chromosomes of (about) equal size, each starting again from position 400.
#
# Haplotypes: each new haplotype is a mosaic of the (tiled) source
# haplotypes of its population, as in the Li & Stephens copying model: it
# copies one source haplotype and switches to a random one between two loci
# with probability 1 - exp(-gap / (seg_kb * 1000)); each copied allele is
# flipped with probability `mut`. Linkage disequilibrium within each copied
# segment is therefore that of the example data (a simulated sweep), and
# pairs of new haplotypes that copy the same source share haplotypes over
# about seg_kb / 2 kb.
#
# Output (in <out_dir>):
# - <name>.gt (+ .bk, .rds): a phased gen_tibble with n_ind_per_pop
#   individuals in each of two populations ("a" and "b", column
#   `population`);
# - if selscan = 1, for each chromosome c: <name>.chr<c>.a.hap,
#   <name>.chr<c>.b.hap (one row per haplotype, 0/1 separated by spaces) and
#   <name>.chr<c>.map (chr, id, genetic position, physical position).
#
# Peak memory is about 2 x n_ind_per_pop x n_loci bytes (plus the tiled
# sources, 248 x n_loci bytes).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("usage: make_data.R <inputs.rds> <out_dir> <name> [n_ind_per_pop] ",
    "[n_loci] [n_chrom] [seg_kb] [mut] [seed] [selscan]")
}
arg_num <- function(i, default) {
  if (length(args) >= i) as.numeric(args[i]) else default
}
inputs <- args[1]
out_dir <- args[2]
name <- args[3]
n_ind <- arg_num(4, 500)
n_loci <- arg_num(5, 1e5)
n_chrom <- arg_num(6, 1)
seg_kb <- arg_num(7, 100)
mut <- arg_num(8, 0.001)
seed <- arg_num(9, 1)
write_selscan <- arg_num(10, 1) == 1

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
inp <- readRDS(inputs)
set.seed(seed)

Rcpp::cppFunction('
RawMatrix mosaic_bytes(RawMatrix src, int n_ind, NumericVector pos,
                       IntegerVector chrom_start, double seg_bp, double mut) {
  // src: n_src x L source alleles (0/1); returns n_ind x L phased bytes
  // (0|0 = 0, 0|1 = 1, 1|1 = 2, 1|0 = 4)
  int n_src = src.nrow(), L = src.ncol(), n_hap = 2 * n_ind;
  RawMatrix out(n_ind, L);
  std::vector<int> cur(n_hap);
  std::vector<unsigned char> is_start(L, 0);
  for (int i = 0; i < chrom_start.size(); i++) is_start[chrom_start[i]] = 1;
  static const unsigned char code[4] = {0, 1, 4, 2}; // 1 + 2 * h1 + h2
  for (int j = 0; j < L; j++) {
    double p_switch = 1.0;
    if (!is_start[j]) p_switch = 1.0 - std::exp(-(pos[j] - pos[j - 1]) / seg_bp);
    for (int h = 0; h < n_hap; h++) {
      if (is_start[j] || unif_rand() < p_switch) {
        cur[h] = std::min(n_src - 1, (int) (unif_rand() * n_src));
      }
    }
    for (int i = 0; i < n_ind; i++) {
      int a[2];
      for (int k = 0; k < 2; k++) {
        a[k] = src(cur[2 * i + k], j);
        if (unif_rand() < mut) a[k] = 1 - a[k];
      }
      out(i, j) = code[2 * a[0] + a[1]];
    }
  }
  return out;
}')

map0 <- inp$xp$map
L0 <- nrow(map0)
n_tiles <- ceiling(n_loci / L0)
span_pos <- max(map0$pos) + min(map0$pos)
span_gpos <- max(map0$gpos) + min(map0$gpos)

# split the loci into chromosomes; positions restart in each chromosome
chrom <- rep(seq_len(n_chrom), length.out = n_loci)
chrom <- sort(chrom)
tile_of <- function(j) (j - 1) %/% L0 # 0-based tile of global locus j
j0 <- ((seq_len(n_loci) - 1) %% L0) + 1 # locus in the example map
pos <- map0$pos[j0] + tile_of(seq_len(n_loci)) * span_pos
gpos <- map0$gpos[j0] + tile_of(seq_len(n_loci)) * span_gpos
chrom_start <- which(!duplicated(chrom))
for (c in seq_len(n_chrom)) {
  i <- which(chrom == c)
  pos[i] <- pos[i] - pos[i[1]] + map0$pos[1]
  gpos[i] <- gpos[i] - gpos[i[1]] + map0$gpos[1]
}
# positions are integers in the gen_tibble: avoid duplicates
stopifnot(all(diff(pos)[chrom[-1] == chrom[-n_loci]] > 0))

tiled_sources <- function(h) {
  src <- matrix(as.raw(0), nrow(h), n_loci)
  for (t in seq_len(n_tiles) - 1) {
    cols <- which(tile_of(seq_len(n_loci)) == t)
    src[, cols] <- as.raw(h[sample(nrow(h)), j0[cols], drop = FALSE])
  }
  src
}

bytes <- lapply(list(inp$xp$h1, inp$xp$h2), function(h) {
  mosaic_bytes(tiled_sources(h), n_ind, pos, chrom_start - 1L,
    seg_kb * 1000, mut)
})

# bigSNP object, then gen_tibble (avoids holding a numeric matrix in memory)
bf <- file.path(out_dir, name)
for (ext in c(".bk", ".rds", ".gt", "_bigsnp.rds")) {
  unlink(paste0(bf, ext))
}
n_tot <- 2 * n_ind
fbm <- bigstatsr::FBM.code256(n_tot, n_loci,
  code = bigsnpr::CODE_012,
  backingfile = bf, init = NULL
)
block <- 10000
for (b0 in seq(1, n_loci, by = block)) {
  cols <- b0:min(n_loci, b0 + block - 1)
  fbm[seq_len(n_ind), cols] <- bytes[[1]][, cols, drop = FALSE]
  fbm[n_ind + seq_len(n_ind), cols] <- bytes[[2]][, cols, drop = FALSE]
}
ids <- paste0(rep(c("a", "b"), each = n_ind), seq_len(n_ind))
fam <- data.frame(
  family.ID = rep(c("a", "b"), each = n_ind), sample.ID = ids,
  paternal.ID = 0L, maternal.ID = 0L, sex = 0L, affection = -9L
)
map <- data.frame(
  chromosome = as.character(chrom), marker.ID = paste0("L", seq_len(n_loci)),
  genetic.dist = gpos, physical.pos = as.integer(pos),
  allele1 = "T", allele2 = "A"
)
snp <- structure(list(genotypes = fbm, fam = fam, map = map),
  class = "bigSNP"
)
saveRDS(snp, paste0(bf, ".rds"))
x <- tidypopgen::gen_tibble(paste0(bf, ".rds"),
  valid_alleles = c("A", "T"),
  quiet = TRUE
)
x$population <- fam$family.ID
fbm2 <- attr(x$genotypes, "fbm")
fbm2$code256 <- tidygensel::code_phased
invisible(fbm2$save())
attr(x$genotypes, "fbm_md5sum") <- tools::md5sum(fbm2$rds)
invisible(tidypopgen::gt_save(x, quiet = TRUE))

# sanity check: the haplotypes of the first individuals, as read back
loci <- tidypopgen::show_loci(x)
stopifnot(identical(loci$name, map$marker.ID))
stopifnot(tidygensel::is_phased(x))

if (write_selscan) {
  # 0/1 alleles of each haplotype, from the bytes
  h1_of <- as.raw(c(0, 0, 1, 0, 1)) # bytes 0..4
  h2_of <- as.raw(c(0, 1, 1, 0, 0))
  write_hap <- function(bytes_pop, cols, file) {
    con <- file(file, "w")
    on.exit(close(con))
    for (i in seq_len(nrow(bytes_pop))) {
      b <- as.integer(bytes_pop[i, cols]) + 1
      writeLines(paste(as.integer(h1_of[b]), collapse = " "), con)
      writeLines(paste(as.integer(h2_of[b]), collapse = " "), con)
    }
  }
  for (c in seq_len(n_chrom)) {
    cols <- which(chrom == c)
    stem <- paste0(bf, ".chr", c)
    write_hap(bytes[[1]], cols, paste0(stem, ".a.hap"))
    write_hap(bytes[[2]], cols, paste0(stem, ".b.hap"))
    data.table::fwrite(
      data.frame(chrom[cols], map$marker.ID[cols], gpos[cols],
        as.integer(pos[cols])),
      paste0(stem, ".map"),
      sep = " ", col.names = FALSE
    )
  }
}
cat("written", paste0(bf, ".gt"), ":", n_tot, "individuals x", n_loci,
  "loci,", n_chrom, "chromosome(s)\n")
