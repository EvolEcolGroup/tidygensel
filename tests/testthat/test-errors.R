test_that("scans check their input", {
  H <- sim_haplotypes(20, 50, seed = 61)
  loci <- sim_loci(50, seed = 62)
  x <- sim_phased_gt(H, loci)
  expect_error(loci_ihs(tibble::tibble(a = 1)), "gen_tibble")
  expect_error(loci_ihs(x, maf = 0.7), "maf")
  expect_error(loci_ihs(x, trunc_ok = NA), "trunc_ok")
  # missing data
  H2 <- H
  H2[1, 10] <- NA
  x2 <- sim_phased_gt(H2, loci)
  expect_error(loci_ihs(x2, keep_low_freq = TRUE), "missing genotypes")
  # no genetic map
  loci0 <- loci
  loci0$genetic_dist <- 0
  x0 <- sim_phased_gt(H, loci0)
  expect_error(loci_ihs(x0), "map = \"physical\"")
  expect_s3_class(loci_ihs(x0, map = "physical"), "tbl_df")
  # loci out of order
  x_unordered <- tidypopgen::select_loci(x, c(2, 1, 3:50))
  expect_error(loci_ihs(x_unordered), "not sorted")
  # duplicated positions and decreasing genetic distances (checked by
  # tidypopgen::is_loci_table_ordered())
  loci_dup <- loci
  loci_dup$position[3] <- loci_dup$position[2]
  x_dup <- suppressWarnings(tidypopgen::gen_tibble(H,
    indiv_meta = data.frame(id = paste0("i", 1:10)), loci = loci_dup,
    allow_duplicates = TRUE, phased = TRUE, quiet = TRUE
  ))
  expect_error(loci_ihs(x_dup), "find_duplicated_loci")
  loci_map <- loci
  loci_map$genetic_dist[3] <- 0
  x_map <- sim_phased_gt(H, loci_map)
  expect_error(loci_ihs(x_map), "genetic distances are not sorted")
  # the genetic map is not used by nSL or with map = "physical"
  expect_s3_class(loci_nsl(x_map), "tbl_df")
  expect_s3_class(loci_ihs(x_map, map = "physical"), "tbl_df")
  # XP needs groups
  expect_error(loci_xpehh(x), "grouped")
  xg <- dplyr::group_by(sim_phased_gt(H, loci, pops = rep(c("a", "b", "c"), c(3, 3, 4))), population)
  expect_error(loci_xpehh(xg), "3 groups")
  expect_error(loci_xpehh(xg, "a", "d"), "should be groups")
  expect_error(loci_xpehh(xg, "a", "a"), "different groups")
})
