# Cores where a class of haplotypes used by the statistic has fewer than 2
# members (1 with alt = TRUE) are skipped, with status "too_few": EHH (the
# fraction of identical pairs, C(n_h, 2) / C(n_c, 2)) is undefined there
# (Rahman, Smith & Szpiech 2026, Eq. 1, 3 and 9; dev_notes/decisions.md,
# section 10). selscan scores them, since it sets EHH to 1 at the core.

# haplotypes of 10 individuals (rows 2i - 1 and 2i) with chosen genotypes at
# locus `at`: g gives the genotype of each individual (0, 1 or 2; a
# heterozygote is 1|0)
set_genotypes <- function(H, at, g) {
  H[seq(1, by = 2, length.out = length(g)), at] <- as.integer(g >= 1)
  H[seq(2, by = 2, length.out = length(g)), at] <- as.integer(g == 2)
  H
}

too_few_data <- function() {
  H <- sim_haplotypes(20, 40, seed = 91)
  # phased: a single derived haplotype (locus 10), a single ancestral one
  # (locus 12)
  H[, 10] <- c(1L, rep(0L, 19))
  H[, 12] <- c(rep(1L, 19), 0L)
  # unphased: one individual homozygous derived (locus 20), none (locus
  # 22), and all heterozygous (locus 24)
  H <- set_genotypes(H, 20, c(2, 1, 1, 1, 0, 0, 0, 0, 0, 0))
  H <- set_genotypes(H, 22, c(1, 1, 1, 0, 0, 0, 0, 0, 0, 0))
  H <- set_genotypes(H, 24, rep(1, 10))
  list(H = H, loci = sim_loci(40, seed = 92))
}

test_that("phased cores with a single derived or ancestral haplotype are too_few", {
  d <- too_few_data()
  x <- sim_phased_gt(d$H, d$loci)
  for (stat in c("ihs", "nsl")) {
    fun <- if (stat == "ihs") loci_ihs else loci_nsl
    cols <- c(paste0(if (stat == "ihs") "ihh" else "sl", c("1", "0")), stat)
    res <- fun(x, maf = 0, trunc_ok = TRUE)
    expect_identical(as.character(res$status[c(10, 12)]), c("too_few", "too_few"))
    expect_true(all(is.na(as.matrix(res[c(10, 12), cols]))))
    # with alt, the sum of squared frequencies is defined for a single
    # haplotype: they are scored
    res <- fun(x, maf = 0, trunc_ok = TRUE, alt = TRUE)
    expect_identical(as.character(res$status[c(10, 12)]), c("ok", "ok"))
    expect_true(all(is.finite(as.matrix(res[c(10, 12), cols]))))
  }
  # iHH12 uses all the haplotypes: not affected
  res <- loci_ihh12(x, maf = 0, trunc_ok = TRUE)
  expect_identical(as.character(res$status[c(10, 12)]), c("ok", "ok"))
})

test_that("unphased cores with fewer than 2 homozygotes of an allele are too_few", {
  d <- too_few_data()
  x <- sim_phased_gt(d$H, d$loci)
  for (stat in c("ihs", "nsl")) {
    fun <- if (stat == "ihs") loci_ihs else loci_nsl
    res <- fun(x, phased = FALSE, trunc_ok = TRUE)
    # one individual homozygous derived; none
    expect_identical(as.character(res$status[c(20, 22)]), c("too_few", "too_few"))
    expect_true(all(is.na(res[[stat]][c(20, 22)])))
    # with alt: one is enough, none is not
    res <- fun(x, phased = FALSE, trunc_ok = TRUE, alt = TRUE)
    expect_identical(as.character(res$status[c(20, 22)]), c("ok", "too_few"))
    # all heterozygous: too many heterozygotes if maf > 0, and too few
    # homozygotes at maf = 0, with or without alt
    expect_identical(as.character(res$status[24]), "hets")
    for (alt in c(FALSE, TRUE)) {
      res <- fun(x, phased = FALSE, trunc_ok = TRUE, maf = 0, alt = alt)
      expect_identical(as.character(res$status[24]), "too_few")
    }
  }
})

test_that("an unphased XP population of a single individual gives too_few", {
  d <- too_few_data()
  pops <- rep(c("a", "b"), c(1, 9))
  xg <- dplyr::group_by(sim_phased_gt(d$H, d$loci, pops = pops), population)
  for (fun in list(loci_xpehh, loci_xpnsl)) {
    res <- fun(xg, "a", "b", phased = FALSE, trunc_ok = TRUE)
    # every core (the loci that segregate in the pooled sample); they used
    # to be zero_ihh, as EHH of a single "haplotype" was 0
    expect_true(all(res$status %in% c("not_core", "too_few")))
    expect_gt(sum(res$status == "too_few"), 20)
    expect_identical(fun(xg, "b", "a", phased = FALSE)$status, res$status)
    # with alt, a single individual is enough
    res_alt <- fun(xg, "a", "b", phased = FALSE, trunc_ok = TRUE, alt = TRUE)
    expect_identical(
      res_alt$status == "not_core", res$status == "not_core"
    )
    expect_false(any(res_alt$status == "too_few"))
    # phased, an individual has two haplotypes
    res_ph <- fun(xg, "a", "b", phased = TRUE, trunc_ok = TRUE)
    expect_false(any(res_ph$status == "too_few"))
  }
})
