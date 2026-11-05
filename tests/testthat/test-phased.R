test_that("gen_tibble_phased stores haplotypes with code_phased", {
  H <- matrix(c(
    0, 1, 1, 0, NA,
    1, 1, 0, 0, 1,
    0, 0, 1, 1, 1,
    0, 1, 1, 0, 0
  ), nrow = 4, byrow = TRUE)
  loci <- sim_loci(5)
  x <- sim_phased_gt(H, loci)
  expect_true(is_phased(x))
  expect_true(is_phased(x$genotypes))
  expect_identical(attr(x$genotypes, "fbm")$code256, code_phased)
  haps <- show_haplotypes(x)
  expected <- H
  expected[1:2, 5] <- NA # a missing haplotype makes the genotype missing
  storage.mode(expected) <- "integer"
  expect_identical(unname(haps), expected)
  expect_identical(rownames(haps), c("ind1_1", "ind1_2", "ind2_1", "ind2_2"))
  # raw bytes follow the documented encoding
  raw_fbm <- attr(x$genotypes, "fbm")$copy(code = as.numeric(0:255))
  bytes <- raw_fbm[, ]
  # ind1: 0|1, 1|1, 1|0, 0|0, NA ; ind2: 0|0, 0|1, 1|1, 1|0, 1|0
  expect_identical(bytes, matrix(c(1, 0, 2, 1, 4, 2, 0, 4, 3, 4), 2))
  # tidypopgen sees the dosages
  expect_equal(
    tidypopgen::show_genotypes(x),
    unname(haps_to_genotypes(H)),
    ignore_attr = TRUE
  )
  expect_equal(tidypopgen::loci_alt_freq(x),
    colSums(haps_to_genotypes(H), na.rm = TRUE) /
      (2 * colSums(!is.na(haps_to_genotypes(H)))),
    ignore_attr = TRUE
  )
  # subsets keep the phase
  x_sub <- tidypopgen::select_loci(x, c(3, 1))
  expect_true(is_phased(x_sub))
  expect_identical(unname(show_haplotypes(x_sub)), expected[, c(3, 1)])
  expect_identical(unname(show_haplotypes(x[2, ])), expected[3:4, ])
})

test_that("unphased data are not phased", {
  G <- matrix(c(0, 1, 2, 1, 0, 2), nrow = 2)
  loci <- sim_loci(3)
  x <- tidypopgen::gen_tibble(G,
    indiv_meta = data.frame(id = c("a", "b")),
    loci = loci, quiet = TRUE
  )
  expect_false(is_phased(x))
  expect_error(show_haplotypes(x), "not phased")
  expect_error(loci_ihs(x, phased = TRUE), "not phased")
})

test_that("gen_tibble_phased validates its input", {
  loci <- sim_loci(2)
  indiv <- data.frame(id = "a")
  expect_error(gen_tibble_phased(matrix(0, 3, 2), indiv, loci), "two rows")
  expect_error(gen_tibble_phased(matrix(2, 2, 2), indiv, loci), "0, 1 or NA")
  # a string is a path to a phased VCF since the constructor moved to
  # tidypopgen, so "a" is a bad file name rather than a bad matrix
  expect_error(gen_tibble_phased("a", indiv, loci), "vcf")
  # ploidy used to be passed on to gen_tibble(), writing phased bytes into a
  # haploid gen_tibble
  expect_error(gen_tibble_phased(matrix(0, 2, 2), indiv, loci, ploidy = 1),
    "diploid")
})
