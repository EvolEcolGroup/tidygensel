test_that("ehh_decay matches the reference homozygosity", {
  H <- sim_haplotypes(30, 80, seed = 51)
  loci <- sim_loci(80, seed = 52)
  x <- sim_phased_gt(H, loci)
  focal <- 40
  d <- ehh_decay(x, locus = loci$name[focal], window = 1e5, keep_low_freq = TRUE)
  expect_identical(d$name, loci$name[abs(loci$position - loci$position[focal]) <= 1e5])
  i_focal <- match(loci$name[focal], d$name)
  a <- H[, focal]
  for (dir in c(-1, 1)) {
    grp <- a + 1L
    idx <- if (dir < 0) rev(seq_len(i_focal - 1)) else (i_focal + 1):nrow(d)
    for (j in idx) {
      l <- match(d$name[j], loci$name)
      key <- grp * 3L + H[, l]
      grp <- match(key, unique(key))
      expect_equal(d$ehh1[j], ref_homozygosity(grp, a == 1, FALSE))
      expect_equal(d$ehh0[j], ref_homozygosity(grp, a == 0, FALSE))
      expect_equal(d$ehh[j], ref_homozygosity(grp, rep(TRUE, 30), FALSE))
    }
  }
  expect_equal(d$distance[i_focal], 0)
  # EHH of each allele at the core is 1
  expect_equal(d$ehh1[i_focal], 1)
  expect_equal(d$ehh0[i_focal], 1)
  # unphased
  du <- ehh_decay(x, locus = focal, window = 1e5, phased = FALSE)
  expect_named(du, c("name", "chromosome", "position", "distance",
    "genetic_distance", "ehh2", "ehh0", "ehh"))
  # the loci columns are those of the loci table (as in loci_ihs())
  shown <- tidypopgen::show_loci(x)
  rows <- match(d$name, shown$name)
  expect_identical(d$chromosome, shown$chromosome[rows])
  expect_identical(d$position, shown$position[rows])
  expect_named(d, c("name", "chromosome", "position", "distance",
    "genetic_distance", "ehh1", "ehh0", "ehh"))
})
