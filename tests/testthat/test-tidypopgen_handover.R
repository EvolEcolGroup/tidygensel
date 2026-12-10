# Phased gen_tibbles read from VCF files by tidypopgen give the same scans
# as those built from the matrices of haplotypes, and match selscan v3.1.0
# (on selscan's example data, see test-selscan.R)

fix <- readRDS(test_path("fixtures", "selscan.rds"))

unpack_haps <- function(p) {
  m <- matrix(as.integer(rawToBits(p$bits))[seq_len(p$nrow * p$ncol)],
    nrow = p$ncol
  )
  t(m)
}
map_to_loci <- function(map) {
  data.frame(
    name = map$id, chromosome = map$chr, position = as.integer(map$pos),
    genetic_dist = map$gpos, allele_ref = "A", allele_alt = "T"
  )
}

# write a phased VCF from a matrix of haplotypes (two rows per individual),
# independently of tidypopgen
write_phased_vcf <- function(H, map, ids, file = tempfile(fileext = ".vcf")) {
  n_ind <- nrow(H) / 2
  h1 <- H[seq(1, by = 2, length.out = n_ind), , drop = FALSE]
  h2 <- H[seq(2, by = 2, length.out = n_ind), , drop = FALSE]
  gt <- matrix(paste0(h1, "|", h2), nrow = n_ind)
  body <- paste(map$chr, as.integer(map$pos), map$id, "A", "T", ".", "PASS",
    ".", "GT", apply(gt, 2, paste, collapse = "\t"),
    sep = "\t"
  )
  header <- c(
    "##fileformat=VCFv4.2",
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
    paste(c(
      "#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
      "FORMAT", ids
    ), collapse = "\t")
  )
  writeLines(c(header, body), file)
  file
}

# read a VCF with tidypopgen, and add the genetic map (VCF files have no
# genetic positions)
read_vcf <- function(vcf, map, phased = TRUE) {
  x <- tidypopgen::gen_tibble(vcf,
    backingfile = tempfile(), phased = phased, quiet = TRUE
  )
  loci <- tidypopgen::show_loci(x)
  loci$genetic_dist <- map$gpos
  tidypopgen::show_loci(x) <- loci
  x
}

# the scans of two gen_tibbles are identical (except for the type of the
# chromosome column, which depends on how the gen_tibble was made)
expect_same_scan <- function(a, b) {
  a$chromosome <- as.character(a$chromosome)
  b$chromosome <- as.character(b$chromosome)
  expect_identical(a, b)
}

# a selscan output (6 significant digits) agrees with a scan
expect_selscan <- function(res, out, cols) {
  expect_identical(which(res$status == "ok"), out$scored)
  smp <- out$sample[out$sample$locus %in% out$scored, ]
  ours <- as.matrix(res[smp$locus, cols])
  theirs <- as.matrix(smp[, c("a", "b", "score")])
  expect_true(all(abs(ours - theirs) <= pmax(1e-4 * abs(theirs), 2e-6)))
}

pop_h <- unpack_haps(fix$pop$haps)
pop_ids <- paste0("i", seq_len(nrow(pop_h) / 2))
pop_mat <- tidypopgen::gen_tibble(pop_h,
  data.frame(id = pop_ids),
  map_to_loci(fix$pop$map),
  phased = TRUE, quiet = TRUE
)
pop_vcf <- write_phased_vcf(pop_h, fix$pop$map, pop_ids)

test_that("a phased VCF read by tidypopgen holds the same haplotypes", {
  x <- read_vcf(pop_vcf, fix$pop$map)
  expect_true(is_phased(x))
  expect_identical(
    tidypopgen::show_loci(x)$name,
    tidypopgen::show_loci(pop_mat)$name
  )
  expect_identical(show_haplotypes(x), show_haplotypes(pop_mat))
  expect_identical(unname(show_haplotypes(x)), pop_h)
})

test_that("scans of a phased VCF match the haplotype matrix and selscan", {
  x <- read_vcf(pop_vcf, fix$pop$map)
  ihs <- loci_ihs(x)
  expect_same_scan(ihs, loci_ihs(pop_mat))
  expect_same_scan(loci_nsl(x), loci_nsl(pop_mat))
  expect_same_scan(loci_ihh12(x), loci_ihh12(pop_mat))
  expect_same_scan(
    loci_ihs(x, phased = FALSE),
    loci_ihs(pop_mat, phased = FALSE)
  )
  expect_identical(
    ehh_decay(x, locus = "Locus2000", window = 50000),
    ehh_decay(pop_mat, locus = "Locus2000", window = 50000)
  )
  expect_selscan(
    ihs, fix$outputs$ihs_phased_v31,
    c("ihh1", "ihh0", "ihs")
  )
})

test_that("the same VCF read as unphased genotypes gives unphased scans", {
  xu <- read_vcf(pop_vcf, fix$pop$map, phased = FALSE)
  expect_false(is_phased(xu))
  # the unphased statistics are used, and are the same as those computed on
  # the phased data with phased = FALSE
  expect_same_scan(loci_ihs(xu), loci_ihs(pop_mat, phased = FALSE))
  expect_same_scan(loci_nsl(xu), loci_nsl(pop_mat, phased = FALSE))
  expect_error(loci_ihs(xu, phased = TRUE), "phased")
  expect_error(loci_ihh12(xu), "phased")
})

test_that("XP scans of phased VCFs merged with rbind match selscan", {
  h_a <- unpack_haps(fix$xp$haps1)
  h_b <- unpack_haps(fix$xp$haps2)
  n <- nrow(h_a) / 2
  ids_a <- paste0("a", seq_len(n))
  ids_b <- paste0("b", seq_len(n))
  xp_mat <- tidypopgen::gen_tibble(rbind(h_a, h_b),
    data.frame(
      id = c(ids_a, ids_b),
      population = rep(c("a", "b"), each = n)
    ),
    map_to_loci(fix$xp$map),
    phased = TRUE, quiet = TRUE
  )
  xp_mat <- dplyr::group_by(xp_mat, population)
  # one VCF per population, merged by tidypopgen
  x_a <- read_vcf(write_phased_vcf(h_a, fix$xp$map, ids_a), fix$xp$map)
  x_a$population <- "a"
  x_b <- read_vcf(write_phased_vcf(h_b, fix$xp$map, ids_b), fix$xp$map)
  x_b$population <- "b"
  x <- rbind(x_a, x_b, quiet = TRUE, backingfile = tempfile())
  expect_true(is_phased(x))
  # rbind keeps the genetic map
  expect_identical(tidypopgen::show_loci(x)$genetic_dist, fix$xp$map$gpos)
  x <- dplyr::group_by(x, population)
  xpehh <- loci_xpehh(x, pop_a = "a", pop_b = "b")
  expect_same_scan(xpehh, loci_xpehh(xp_mat, pop_a = "a", pop_b = "b"))
  expect_same_scan(
    loci_xpnsl(x, pop_a = "a", pop_b = "b"),
    loci_xpnsl(xp_mat, pop_a = "a", pop_b = "b")
  )
  expect_selscan(
    xpehh, fix$outputs$xpehh_phased_v31,
    c("ihh_a", "ihh_b", "xpehh")
  )
})

test_that("phased gen_tibbles written to VCF by tidypopgen are read back", {
  vcf <- tidypopgen::gt_as_vcf(pop_mat, file = tempfile(fileext = ".vcf"))
  x <- read_vcf(vcf, fix$pop$map)
  expect_true(is_phased(x))
  expect_identical(show_haplotypes(x), show_haplotypes(pop_mat))
  expect_same_scan(loci_ihs(x), loci_ihs(pop_mat))
})

test_that("integer names of loci are kept, looked up and used by ehh_decay", {
  x <- tidypopgen::gen_tibble(pop_vcf,
    backingfile = tempfile(), phased = TRUE, names_as_int = TRUE,
    quiet = TRUE
  )
  loci <- tidypopgen::show_loci(x)
  loci$genetic_dist <- fix$pop$map$gpos
  tidypopgen::show_loci(x) <- loci
  expect_type(tidypopgen::show_loci(x)$name, "integer")
  # the scan is the same, with integer names
  ihs <- loci_ihs(x)
  ihs_chr <- loci_ihs(pop_mat)
  expect_type(ihs$name, "integer")
  expect_identical(ihs$name, seq_len(nrow(ihs)))
  expect_same_scan(
    ihs[, names(ihs) != "name"],
    ihs_chr[, names(ihs_chr) != "name"]
  )
  # the names of the highest scores come back from the sidecar
  top <- order(-abs(ihs$ihs))[1:5]
  expect_false(anyNA(ihs$ihs[top]))
  hits <- tidypopgen::gt_lookup_loci(x, ihs[top, ])
  expect_identical(hits$name, ihs_chr$name[top])
  expect_identical(hits$ihs, ihs$ihs[top])
  # once loci are removed, integer names are no longer row numbers:
  # ehh_decay() takes a number as a name
  x_sub <- tidypopgen::select_loci(x, 1001:3000)
  d <- ehh_decay(x_sub, locus = 2001L, window = 50000)
  d_chr <- ehh_decay(pop_mat, locus = "Locus2000", window = 50000)
  expect_type(d$name, "integer")
  # the output of ehh_decay() is a subset of the loci table, as
  # gt_lookup_loci() takes it
  expect_identical(tidypopgen::gt_lookup_loci(x, d)$name, d_chr$name)
  expect_same_scan(d[, names(d) != "name"], d_chr[, names(d_chr) != "name"])
  expect_error(ehh_decay(x_sub, locus = 5L, window = 50000), "not found")
  expect_error(
    ehh_decay(x_sub, locus = "Locus2000", window = 50000),
    "names are integers"
  )
})
