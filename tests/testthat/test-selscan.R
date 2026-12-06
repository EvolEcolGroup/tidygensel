# Comparison with selscan v2.0.0 and v3.0.1 on selscan's example data
# (fixtures built by data-raw/selscan/make_fixtures.R; see
# dev_notes/decisions.md for the expected differences)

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

test_that("phased iHS matches selscan v3 exactly, and v2 except for ties", {
  res <- loci_ihs(pop_gt)
  check_fixture(res, fix$outputs$ihs_phased_v3, c("ihh1", "ihh0", "ihs"))
  # v2 sums floating point quotients, so EHH exactly at the cutoff can be
  # integrated one more step (56 of 4782 loci)
  check_fixture(res, fix$outputs$ihs_phased_v2, c("ihh1", "ihh0", "ihs"),
    min_equal = 0.97
  )
})

test_that("phased nSL matches selscan v2 exactly", {
  res <- loci_nsl(pop_gt)
  check_fixture(res, fix$outputs$nsl_phased_v2, c("sl1", "sl0", "nsl"))
  # v3 stops integrating phased nSL when EHH < 0.05
  expect_identical(which(res$status == "ok"), fix$outputs$nsl_phased_v3$scored)
})

test_that("unphased nSL matches selscan v2", {
  res <- loci_nsl(pop_gt, phased = FALSE)
  out <- fix$outputs$nsl_unphased_v2
  # v2 skips the cores without individuals homozygous for one of the
  # alleles, and scores those with a single one, whose EHH is undefined
  # (dev_notes/decisions.md, section 10): tidygensel skips both ("too_few")
  scored <- which(res$status == "ok")
  expect_true(all(scored %in% out$scored))
  only_v2 <- setdiff(out$scored, scored)
  expect_gt(length(only_v2), 0)
  expect_true(all(res$status[only_v2] == "too_few"))
  g <- tidypopgen::show_genotypes(pop_gt)
  n_hom <- pmin(colSums(g == 2), colSums(g == 0))
  expect_true(all(n_hom[only_v2] == 1))
  # the other loci where v2 scores are the same
  expect_identical(setdiff(out$scored, which(n_hom < 2)), scored)
  check_fixture(res, out, c("lr2", "lr0", "nsl"), same_set = FALSE)
})

test_that("XP-EHH and XP-nSL match selscan v2 and v3", {
  for (phased in c(TRUE, FALSE)) {
    tag <- if (phased) "phased" else "unphased"
    xpehh <- loci_xpehh(xp_gt, "a", "b", phased = phased)
    xpnsl <- loci_xpnsl(xp_gt, "a", "b", phased = phased)
    # v2 also scores loci that are monomorphic in the pooled sample
    for (stat in c("xpehh", "xpnsl")) {
      res <- if (stat == "xpehh") xpehh else xpnsl
      cols <- if (stat == "xpehh") c("ihh_a", "ihh_b", "xpehh") else
        c("sl_a", "sl_b", "xpnsl")
      out <- fix$outputs[[paste(stat, tag, "v2", sep = "_")]]
      expect_true(all(which(res$status == "ok") %in% out$scored))
      check_fixture(res, out, cols, same_set = FALSE)
      if (phased) {
        check_fixture(res, fix$outputs[[paste(stat, tag, "v3", sep = "_")]],
          cols
        )
      }
    }
  }
})

test_that("iHH12 matches selscan v3 exactly", {
  res <- loci_ihh12(pop_gt)
  out <- fix$outputs$ihh12_phased_v3
  expect_identical(which(res$status == "ok"), out$scored)
  smp <- out$sample
  expect_equal(res$ihh12[smp$locus], smp$ihh12, tolerance = 1e-4)
  # selscan v2.0.0 reports only the upstream half of iHH12 (its downstream
  # integral is reset before the upstream one; fixed in v2.0.3), but scores
  # the same loci
  expect_identical(which(res$status == "ok"), fix$outputs$ihh12_phased_v2$scored)
})
