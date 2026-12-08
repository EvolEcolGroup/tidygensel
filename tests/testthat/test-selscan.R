# Comparison with selscan v3.1.0, v3.0.1 and v2.0.0 on selscan's example
# data (fixtures built by data-raw/selscan/make_fixtures.R; see
# dev_notes/decisions.md for the expected differences). tidygensel follows
# v3.1.0 wherever EHH is defined.

fix <- readRDS(test_path("fixtures", "selscan.rds"))

unpack <- function(p) {
  m <- matrix(as.integer(rawToBits(p$bits))[seq_len(p$nrow * p$ncol)],
    nrow = p$ncol
  )
  t(m)
}
fix_loci <- function(map) {
  data.frame(
    name = map$id, chromosome = map$chr, position = as.integer(map$pos),
    genetic_dist = map$gpos, allele_ref = "A", allele_alt = "T"
  )
}

pop_gt <- local({
  H <- unpack(fix$pop$haps)
  tidypopgen::gen_tibble(H,
    data.frame(id = paste0("i", seq_len(nrow(H) / 2))),
    fix_loci(fix$pop$map),
    phased = TRUE, quiet = TRUE
  )
})
xp_gt <- local({
  H <- rbind(unpack(fix$xp$haps1), unpack(fix$xp$haps2))
  n <- nrow(H) / 4
  x <- tidypopgen::gen_tibble(H,
    data.frame(
      id = paste0("i", seq_len(2 * n)),
      population = rep(c("a", "b"), each = n)
    ),
    fix_loci(fix$xp$map),
    phased = TRUE, quiet = TRUE
  )
  dplyr::group_by(x, population)
})

# compare a tidygensel result with a selscan output
check_fixture <- function(res, out, cols, same_set = TRUE, min_equal = 1) {
  scored <- which(res$status == "ok")
  if (same_set) {
    expect_identical(scored, out$scored)
  }
  smp <- out$sample[out$sample$locus %in% scored, ]
  expect_gt(nrow(smp), 100)
  ours <- as.matrix(res[smp$locus, cols])
  theirs <- as.matrix(smp[, c("a", "b", "score")])
  # selscan prints 6 significant digits
  close <- abs(ours - theirs) <= pmax(1e-4 * abs(theirs), 2e-6)
  expect_gte(mean(apply(close, 1, all)), min_equal)
}

# n_hom: the number of individuals in the smaller homozygous class of each
# locus
n_hom <- local({
  g <- tidypopgen::show_genotypes(pop_gt)
  pmin(colSums(g == 2), colSums(g == 0))
})

test_that("phased iHS matches selscan v3.1.0 and v3.0.1, and v2 except ties", {
  res <- loci_ihs(pop_gt)
  cols <- c("ihh1", "ihh0", "ihs")
  check_fixture(res, fix$outputs$ihs_phased_v31, cols)
  check_fixture(res, fix$outputs$ihs_phased_v3, cols)
  # v2 sums floating point quotients, so EHH exactly at the cutoff can be
  # integrated one more step (56 of 4782 loci)
  check_fixture(res, fix$outputs$ihs_phased_v2, cols, min_equal = 0.97)
})

test_that("phased nSL matches selscan v3.1.0 and v2", {
  res <- loci_nsl(pop_gt)
  cols <- c("sl1", "sl0", "nsl")
  check_fixture(res, fix$outputs$nsl_phased_v31, cols)
  check_fixture(res, fix$outputs$nsl_phased_v2, cols)
  # v3.0.1 stopped integrating phased nSL when EHH < 0.05 (same loci)
  expect_identical(which(res$status == "ok"), fix$outputs$nsl_phased_v3$scored)
})

test_that("unphased iHS and nSL match selscan v3 where EHH is defined", {
  for (stat in c("ihs", "nsl")) {
    fun <- if (stat == "ihs") loci_ihs else loci_nsl
    res <- fun(pop_gt, phased = FALSE)
    scored <- which(res$status == "ok")
    for (v in c("v31", "v3")) {
      out <- fix$outputs[[paste0(stat, "_unphased_", v)]]
      # selscan v3 also scores the cores with fewer than two individuals
      # homozygous for one of the alleles, where EHH is undefined
      # (dev_notes/decisions.md, section 10): tidygensel skips them
      # ("too_few"); it scores no core that selscan skips
      expect_true(all(scored %in% out$scored))
      only_v <- setdiff(out$scored, scored)
      expect_gt(length(only_v), 0)
      expect_true(all(res$status[only_v] == "too_few"))
      expect_true(all(n_hom[only_v] < 2))
      check_fixture(res, out, c("lr2", "lr0", stat), same_set = FALSE)
    }
  }
})

test_that("unphased cores skipped by selscan v2 have a single homozygote", {
  res <- loci_nsl(pop_gt, phased = FALSE)
  out <- fix$outputs$nsl_unphased_v2
  # v2 skips the cores without individuals homozygous for one of the
  # alleles, and scores those with a single one
  only_v2 <- setdiff(out$scored, which(res$status == "ok"))
  expect_true(all(n_hom[only_v2] == 1 | res$status[only_v2] == "edge"))
})

test_that("XP-EHH and XP-nSL match selscan v3.1.0", {
  for (phased in c(TRUE, FALSE)) {
    tag <- if (phased) "phased" else "unphased"
    for (stat in c("xpehh", "xpnsl")) {
      res <- if (stat == "xpehh") {
        loci_xpehh(xp_gt, "a", "b", phased = phased)
      } else {
        loci_xpnsl(xp_gt, "a", "b", phased = phased)
      }
      cols <- if (stat == "xpehh") c("ihh_a", "ihh_b", "xpehh") else
        c("sl_a", "sl_b", "xpnsl")
      check_fixture(res, fix$outputs[[paste(stat, tag, "v31", sep = "_")]],
        cols
      )
      # v2.0.0 and v3.0.1 also used the loci that are monomorphic in the
      # pooled sample to build haplotypes (which changes the gap scaling and
      # XP-nSL's distance), and v2 scored them; tidygensel follows v3.1.0
      out <- fix$outputs[[paste(stat, tag, "v2", sep = "_")]]
      expect_true(all(which(res$status == "ok") %in% out$scored))
      if (phased) {
        expect_identical(
          which(res$status == "ok"),
          fix$outputs[[paste(stat, tag, "v3", sep = "_")]]$scored
        )
      }
    }
  }
})

test_that("iHH12 matches selscan v3.1.0 exactly", {
  res <- loci_ihh12(pop_gt)
  out <- fix$outputs$ihh12_phased_v31
  expect_identical(which(res$status == "ok"), out$scored)
  smp <- out$sample
  expect_equal(res$ihh12[smp$locus], smp$ihh12, tolerance = 1e-4)
  # v2.0.0 and v3.0.1 stopped when the EHH of all haplotypes, rather than
  # EHH12, reached the cutoff: EHH12 decays later, so that they score more
  # cores (whose extension does not reach the chromosome edge)
  for (v in c("v2", "v3")) {
    old <- fix$outputs[[paste0("ihh12_phased_", v)]]$scored
    expect_true(all(which(res$status == "ok") %in% old))
    expect_true(all(res$status[setdiff(old, which(res$status == "ok"))] ==
      "edge"))
  }
})
