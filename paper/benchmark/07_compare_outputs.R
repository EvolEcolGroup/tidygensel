# 07 - Accuracy: compare the outputs of the tools.
#
# Usage:
#   Rscript 07_compare_outputs.R                 (everything it finds)
#   Rscript 07_compare_outputs.R <selscan.out> <tidygensel.rds> <stat> <phasing> [map] [ref]
#
# Two comparisons.
#
# 1. tidygensel against selscan v3.1.0 (SELSCAN3_VERSION; and v2.0.3 if it
#    was run), for every
#    (dataset, statistic, phasing) and both with and without --trunc-ok
#    (ACC_TRUNC; the outputs with it come from the timing runs, those without
#    from `05_run_selscan.sh --accuracy` and `06_run_tidygensel.R accuracy`).
#    With ACC_THAP=1, selscan is also compared on IMPUTE input
#    ("selscan3_thap", phased statistics): needed for v3.0.1, whose VCF reader gives different phased XP results from its
#    .hap/--thap readers on the same data (found by the test pipeline: on
#    selscan's example2 data it drops the loci whose pooled allele count is
#    exactly half the haplotypes, and 21 % of the remaining XP-EHH values
#    change; its .hap and --thap inputs agree exactly with each other):
#    * the set of scored loci: selscan prints one line per core it scored,
#      tidygensel one row per locus with `status == "ok"`;
#    * the values: the two integrals and the score. selscan prints 6
#      significant digits, so "identical" means sprintf("%g", tidygensel)
#      equals the string selscan printed; Pearson and Spearman correlations
#      and the largest relative difference are reported as well.
#    Written to $RES_DIR/accuracy.tsv. What counts as success is fixed in
#    advance (EXPECT below, from dev_notes/decisions.md section 2):
#      v3.1.0  phased, and unphased XP           identical, same loci
#              unphased ihs, nsl                 identical on the common loci;
#                                                selscan also scores the cores
#                                                with fewer than 2 homozygous
#                                                individuals of a class, where
#                                                EHH is undefined (tidygensel:
#                                                status "too_few")
#      v3.0.1  ihs, ihh12, xpehh, xpnsl phased   identical, same loci (before
#                                                tidygensel followed v3.1.0;
#                                                iHH12 and XP now differ)
#              nsl phased                        same loci, values differ (v3
#                                                stops phased nSL at --cutoff)
#              all unphased                      correlation only (v3 differs
#                                                from v2.0.3 in documented ways)
#              without --trunc-ok, v3 checks the chromosome edge before the
#              cutoff, so a core whose EHH decays exactly at the last locus is
#              scored by tidygensel (and v2) but not by v3: a few extra cores
#              are expected at the chromosome ends.
#      v2.0.3  values identical on the common loci, except for exact ties
#              between EHH and the cutoff in iHS (about 1 %); the sets of loci
#              differ in documented ways (v2 also scores pooled-monomorphic XP
#              cores; it skips unphased cores without one homozygous class).
#    A run that misses its expectation is reported as FAILURE.
#
# 2. All the tools against each other, for iHS and XP-EHH (what rehh and
#    hapbin implement; they run on the small datasets only, by default), as
#    the selscan 2.1 paper's Table 7 (Pearson
#    correlation of unstandardised iHS on chr19) and its section 3.7
#    (correlation of standardised scores, "over 0.96" for hapbin and rehh2).
#    Each tool's score is put on a common scale before comparing:
#      iHS     log10(iHH of ALT / iHH of REF)   (selscan, tidygensel: as is;
#              rehh: -ln(IHH_A/IHH_D)/ln 10; hapbin: -ln(iHH_0/iHH_1)/ln 10)
#      XP-EHH  log10(iHH_a / iHH_b)             (rehh: from its IES columns;
#              hapbin: from iHH_A1, iHH_B1)
#    and three correlations are reported for each pair of tools on their
#    common loci: of the unstandardised scores; of the scores standardised by
#    one common procedure (100 bins of ALT frequency, as selscan's norm and
#    tidygensel's standardise_by_freq; genome-wide for XP-EHH, where it
#    changes nothing); and of each tool's own standardised score, where it
#    has one (tidygensel, rehh, hapbin's iHS). Written to
#    $RES_DIR/accuracy_crosstool.tsv. The outputs compared are those of the
#    timing runs (with --trunc-ok; hapbin has no such option, so it scores
#    fewer cores at the ends). These comparisons are expected to give high
#    but not perfect correlations: the tools differ in documented ways
#    (plan.md section 4).
#
# 3. gensel against tidygensel, for every output of gensel (its timing runs,
#    with --trunc-ok): the two programs compile the same C++ code (the kernel
#    and the results layer) and differ only in how they read the data (a VCF
#    file, a gen_tibble), so the expectation is identity: the same scored
#    loci, and every value column (frequencies, integrals, unstandardised and
#    standardised scores) equal to the 10 significant digits gensel prints
#    (relative difference at most 1e-8, the tolerance of gensel's own
#    end-to-end tests). Anything else is a FAILURE. Written to
#    $RES_DIR/accuracy_gensel.tsv. Together with comparison 1, this extends
#    the agreement with selscan to gensel.
#
# Map modes. With MAP_MODE=physical selscan (--pmap) and tidygensel
# (map = "physical") both use the position in Mb. MAP_SCALE can be set to 1e6
# to compare with outputs of older tidygensel versions, which used bp. rehh
# always integrates over the physical position in bp, hapbin over the map it
# is given: neither matters for the scores, which are ratios.

suppressWarnings(suppressMessages({
  has_dt <- requireNamespace("data.table", quietly = TRUE)
}))

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))

MAP_SCALE <- as.numeric(Sys.getenv("MAP_SCALE", "1"))
`%||%` <- function(a, b) if (is.null(a)) b else a

# ----------------------------------------------------------- column mapping
# For each statistic and phasing: the tidygensel columns matching selscan's
# two integral columns and its score, and whether the integrals are scaled by
# the genetic distance (relevant to MAP_SCALE only).
COLS <- list(
  ihs_phased = list(tg = c("ihh1", "ihh0", "ihs"), scaled = TRUE),
  ihs_unphased = list(tg = c("lr2", "lr0", "ihs"), scaled = FALSE),
  nsl_phased = list(tg = c("sl1", "sl0", "nsl"), scaled = FALSE),
  nsl_unphased = list(tg = c("lr2", "lr0", "nsl"), scaled = FALSE),
  ihh12_phased = list(tg = c("ihh12"), scaled = TRUE),
  xpehh_phased = list(tg = c("ihh_a", "ihh_b", "xpehh"), scaled = TRUE),
  xpehh_unphased = list(tg = c("ihh_a", "ihh_b", "xpehh"), scaled = TRUE),
  xpnsl_phased = list(tg = c("sl_a", "sl_b", "xpnsl"), scaled = FALSE),
  xpnsl_unphased = list(tg = c("sl_a", "sl_b", "xpnsl"), scaled = FALSE)
)

# What we expect of each selscan (see the header).
EXPECT_V31 <- list(
  ihs_phased = "identical", nsl_phased = "identical",
  ihh12_phased = "identical", xpehh_phased = "identical",
  xpnsl_phased = "identical",
  ihs_unphased = "identical_subset", nsl_unphased = "identical_subset",
  xpehh_unphased = "identical", xpnsl_unphased = "identical"
)
# (v3.0.1: iHH12 and XP were identical before tidygensel followed v3.1.0's
# rules, in December 2026; now only correlated)
EXPECT_V3 <- list(
  ihs_phased = "identical", nsl_phased = "same_loci",
  ihh12_phased = "correlated", xpehh_phased = "correlated",
  xpnsl_phased = "correlated",
  ihs_unphased = "correlated", nsl_unphased = "correlated",
  xpehh_unphased = "correlated", xpnsl_unphased = "correlated"
)
EXPECT <- list(
  # v3.0.1 with IMPUTE (--thap) input: the reference
  selscan3_thap = EXPECT_V3,
  # v3.0.1 with VCF input (the timing runs): the same, except that its VCF
  # reader changes the phased XP results (it drops loci whose pooled allele
  # count is exactly half the haplotypes, and the neighbouring integrals
  # change), which its .hap/--thap input does not
  selscan3 = utils::modifyList(EXPECT_V3, list(
    xpehh_phased = "vcf_xp", xpnsl_phased = "vcf_xp"
  )),
  selscan31 = EXPECT_V31,
  selscan203 = list(
    ihs_phased = "identical_common", nsl_phased = "identical_common",
    ihh12_phased = "identical_common", xpehh_phased = "identical_common",
    xpnsl_phased = "identical_common", ihs_unphased = "identical_common",
    nsl_unphased = "identical_common", xpehh_unphased = "identical_common",
    xpnsl_unphased = "identical_common"
  )
)

# ------------------------------------------------------------------ reading
read_tsv_chr <- function(path) {
  d <- if (has_dt) {
    data.table::fread(path, header = TRUE, colClasses = "character",
      data.table = FALSE, check.names = FALSE)
  } else {
    utils::read.delim(path, colClasses = "character", stringsAsFactors = FALSE,
      check.names = FALSE)
  }
  names(d) <- tolower(names(d))
  d
}

# Read a selscan .out file, keeping the printed strings (only the columns
# needed: these files have up to 6 M rows). selscan v3 writes a header (and a
# chr column); v2.x writes iHS and nSL without a header ("id pos freq ihh1
# ihh0 score") and XP and iHH12 with one but without chr.
read_selscan_out <- function(path, keep = NULL, stat = NULL) {
  first <- strsplit(readLines(path, n = 1L), "\t", fixed = TRUE)[[1]]
  if (length(first) && tolower(first[1]) %in% c("id", "chr")) {
    d <- read_tsv_chr(path)
  } else {
    if (is.null(stat)) stat <- sub("^.*\\.([a-z0-9]+)\\.out$", "\\1", basename(path))
    nm <- c("id", "pos", "freq", "ihh1", "ihh0", stat)
    d <- if (has_dt) {
      data.table::fread(path, header = FALSE, colClasses = "character",
        data.table = FALSE, col.names = nm[seq_along(first)])
    } else {
      utils::read.delim(path, header = FALSE, colClasses = "character",
        col.names = nm[seq_along(first)], stringsAsFactors = FALSE)
    }
  }
  if (!"freq" %in% names(d) && "p1" %in% names(d) && !"p2" %in% names(d)) {
    d$freq <- d$p1 # v2 iHH12: "id pos p1 ihh12"
  }
  if (!is.null(keep)) d <- d[, intersect(c("id", keep), names(d)), drop = FALSE]
  d
}

# The selscan columns holding the two integrals and the score, by statistic.
selscan_cols <- function(stat) {
  switch(stat,
    ihs = c("ihh1", "ihh0", "ihs"),
    nsl = c("ihh1", "ihh0", "nsl"),
    ihh12 = c("ihh12"),
    xpehh = c("ihh1", "ihh2", "xpehh"),
    xpnsl = c("sl1", "sl2", "xpnsl"),
    stop("unknown statistic ", stat, call. = FALSE)
  )
}

# --------------------------------------------- 1. tidygensel against selscan
compare_one <- function(out_file, rds_file, stat, phasing, map_mode = "genetic",
                        ref = "selscan3", trunc = NA, detail_file = NULL) {
  key <- paste(stat, phasing, sep = "_")
  spec <- COLS[[key]]
  if (is.null(spec)) stop("no column mapping for ", key, call. = FALSE)
  sc <- selscan_cols(stat)
  ss <- read_selscan_out(out_file, keep = sc, stat = stat)
  tg <- readRDS(rds_file)
  if (!all(c("id", sc) %in% names(ss))) {
    stop("unexpected columns in ", out_file, ": ", paste(names(ss), collapse = ", "),
      call. = FALSE)
  }
  tg_ok <- tg[!is.na(tg$status) & tg$status == "ok", , drop = FALSE]
  i <- match(ss$id, tg_ok$name)
  n_common <- sum(!is.na(i))
  res <- list(
    ref = ref, stat = stat, phasing = phasing, map = map_mode, trunc = trunc,
    n_selscan = nrow(ss), n_tidygensel = nrow(tg_ok), n_common = n_common,
    n_only_selscan = sum(is.na(i)),
    n_only_tidygensel = nrow(tg_ok) - n_common
  )
  keep <- !is.na(i)
  ss_c <- ss[keep, , drop = FALSE]
  tg_c <- tg_ok[i[keep], , drop = FALSE]
  scale <- if (map_mode == "physical" && spec$scaled) MAP_SCALE else 1
  n_cols <- length(spec$tg)
  exact <- rep(TRUE, nrow(ss_c))
  per_col <- list()
  for (j in seq_len(n_cols)) {
    their_txt <- ss_c[[sc[j]]]
    their <- as.numeric(their_txt)
    ours <- as.numeric(tg_c[[spec$tg[j]]])
    is_score <- j == n_cols && n_cols > 1
    if (!is_score) their <- their * scale
    # "identical to the 6 digits selscan prints": format ours the way selscan
    # does (C++ default precision 6 == %g) and compare the strings
    ours_txt <- sprintf("%g", if (is_score) ours else ours / scale)
    same <- ours_txt == their_txt
    rel <- abs(ours - their) / pmax(abs(their), .Machine$double.eps)
    rel[is.na(rel)] <- Inf
    exact <- exact & same
    per_col[[spec$tg[j]]] <- list(
      n_same = sum(same, na.rm = TRUE),
      max_rel = suppressWarnings(max(rel[is.finite(rel)], na.rm = TRUE)),
      cor = suppressWarnings(stats::cor(ours, their, use = "complete.obs")),
      cor_spearman = suppressWarnings(
        stats::cor(ours, their, use = "complete.obs", method = "spearman")
      )
    )
  }
  score_col <- spec$tg[n_cols]
  res$n_identical <- sum(exact)
  res$frac_identical <- if (nrow(ss_c)) sum(exact) / nrow(ss_c) else NA_real_
  res$cor <- per_col[[score_col]]$cor
  res$cor_spearman <- per_col[[score_col]]$cor_spearman
  res$max_rel_score <- per_col[[score_col]]$max_rel
  res$per_col <- per_col
  # selscan3 is v3.1.0 unless SELSCAN3_VERSION says otherwise
  ref_expect <- if (startsWith(ref, "selscan3") &&
    !startsWith(SELSCAN3_VERSION, "3.0")) "selscan31" else ref
  expect <- EXPECT[[ref_expect]][[key]] %||% "correlated"
  res$expected <- expect
  res$verdict <- verdict(res, expect)
  if (!is.null(detail_file) && nrow(ss_c)) {
    failed <- grepl("^FAILURE", res$verdict)
    k <- if (failed || nrow(ss_c) <= 5000) {
      seq_len(nrow(ss_c))
    } else {
      sort(sample.int(nrow(ss_c), 5000))
    }
    saveRDS(list(summary = res, complete = failed || nrow(ss_c) <= 5000,
      selscan = ss_c[k, , drop = FALSE],
      tidygensel = tg_c[k, c("name", spec$tg), drop = FALSE]),
    detail_file, compress = FALSE)
  }
  res
}

verdict <- function(res, expect) {
  same_loci <- res$n_only_selscan == 0 && res$n_only_tidygensel == 0
  all_same <- isTRUE(res$frac_identical > 0.999)
  # without --trunc-ok, v3 drops cores whose EHH decays exactly at the last
  # locus of the chromosome (it checks the edge first): a few extra cores in
  # tidygensel are expected
  edge_ok <- identical(as.character(res$trunc), "0") && res$n_only_selscan == 0 &&
    res$n_only_tidygensel <= max(10, 5e-4 * res$n_selscan)
  switch(expect,
    identical = if (all_same && (same_loci || edge_ok)) {
      if (same_loci) "OK (identical)" else
        sprintf("OK (identical; %d more cores at the edges, expected without --trunc-ok)",
          res$n_only_tidygensel)
    } else {
      sprintf("FAILURE (expected identical: %s, %.4f identical)",
        if (same_loci) "same loci" else sprintf("%d only in selscan, %d only in tidygensel",
          res$n_only_selscan, res$n_only_tidygensel), res$frac_identical)
    },
    same_loci = if (same_loci || edge_ok) {
      sprintf("OK (same loci, values differ as expected, cor %.4f)", res$cor)
    } else {
      sprintf("FAILURE (expected the same loci: %d only in selscan, %d only in tidygensel)",
        res$n_only_selscan, res$n_only_tidygensel)
    },
    # all the loci tidygensel scores, identical; selscan also scores the
    # unphased cores where EHH is undefined
    identical_subset = if (all_same && (res$n_only_tidygensel == 0 || edge_ok)) {
      sprintf("OK (identical; %d cores only in selscan, EHH undefined)",
        res$n_only_selscan)
    } else {
      sprintf("FAILURE (expected identical on tidygensel's loci: %d only in tidygensel, %.4f identical)",
        res$n_only_tidygensel, res$frac_identical)
    },
    identical_common = if (isTRUE(res$frac_identical > 0.97)) {
      sprintf("OK (%.2f%% of common loci identical; %d only in selscan, %d only in tidygensel)",
        100 * res$frac_identical, res$n_only_selscan, res$n_only_tidygensel)
    } else {
      sprintf("FAILURE (expected identical values on common loci, %.2f%%)",
        100 * res$frac_identical)
    },
    correlated = sprintf("OK (known difference, cor %.4f, %.1f%% identical)",
      res$cor, 100 * res$frac_identical),
    vcf_xp = sprintf(paste0("OK (selscan's VCF input differs from its --thap input: ",
      "%d only in tidygensel, %.1f%% identical, cor %.4f)"),
      res$n_only_tidygensel, 100 * res$frac_identical, res$cor),
    sprintf("cor %.4f", res$cor)
  )
}

format_row <- function(r) {
  sprintf(paste0("%-10s %-10s %-6s %-9s tr%s selscan %8d, tidygensel %8d, common %8d ",
    "| identical %7.3f%% | cor %.5f (rho %.5f) | %s"),
    r$ref, r$dataset %||% "", r$stat, r$phasing, r$trunc %||% "?", r$n_selscan,
    r$n_tidygensel, r$n_common, 100 * r$frac_identical, r$cor, r$cor_spearman,
    r$verdict)
}

# Parse a run tag: <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>
parse_tag <- function(tag) {
  p <- strsplit(tag, ".", fixed = TRUE)[[1]]
  if (length(p) != 5 || !grepl("^tr[01]$", p[4]) || !grepl("^t[0-9]+$", p[5])) {
    return(NULL)
  }
  list(dataset = p[1], stat = p[2], phasing = p[3], trunc = sub("^tr", "", p[4]),
    threads = sub("^t", "", p[5]))
}

# The output of a tool for (dataset, stat, phasing, trunc), any thread count
# (the results do not depend on it); NULL if there is none.
find_output <- function(cfg, tool, dataset, stat, phasing, trunc) {
  ext <- switch(tool,
    tidygensel = ".rds", rehh = ".rds", hapbin = ".out",
    gensel = paste0(".", stat, ".tsv"),
    paste0(".", stat, ".out")
  )
  stem <- gsub(".", "\\.", sprintf("%s.%s.%s.tr%s.t", dataset, stat, phasing, trunc),
    fixed = TRUE)
  f <- list.files(out_dir_of(cfg, tool), full.names = TRUE,
    pattern = paste0("^", stem, "[0-9]+", gsub(".", "\\.", ext, fixed = TRUE), "$"))
  if (length(f)) f[1] else NULL
}

driver_pairwise <- function(cfg) {
  refs <- c("selscan3_thap", "selscan3", "selscan203")
  rows <- list()
  for (ref in refs) {
    files <- list.files(out_dir_of(cfg, ref), pattern = "\\.out$", full.names = TRUE)
    files <- files[!grepl("^scratch\\.", basename(files))]
    seen <- character(0)
    for (f in files) {
      # <tag>.<stat>.out
      base <- sub("\\.[a-z0-9]+\\.out$", "", basename(f))
      tg <- parse_tag(base)
      if (is.null(tg)) next
      key <- paste(tg$dataset, tg$stat, tg$phasing, tg$trunc)
      if (key %in% seen) next # one thread count is enough
      seen <- c(seen, key)
      rds <- find_output(cfg, "tidygensel", tg$dataset, tg$stat, tg$phasing, tg$trunc)
      if (is.null(rds)) {
        message("no tidygensel output for ", base, " (skipping)")
        next
      }
      r <- compare_one(f, rds, tg$stat, tg$phasing, cfg$MAP_MODE, ref, tg$trunc,
        detail_file = file.path(cfg$RES_DIR, "accuracy",
          paste0(ref, ".", base, ".detail.rds")))
      r$dataset <- tg$dataset
      rows[[length(rows) + 1]] <- r
      cat(format_row(r), "\n")
    }
  }
  if (!length(rows)) {
    message("nothing to compare (pairwise)")
    return(invisible(NULL))
  }
  flat <- do.call(rbind, lapply(rows, function(r) {
    data.frame(ref = r$ref, dataset = r$dataset, stat = r$stat,
      phasing = r$phasing, trunc_ok = r$trunc, map = r$map,
      n_selscan = r$n_selscan, n_tidygensel = r$n_tidygensel,
      n_common = r$n_common, n_only_selscan = r$n_only_selscan,
      n_only_tidygensel = r$n_only_tidygensel, n_identical = r$n_identical,
      frac_identical = r$frac_identical, cor = r$cor,
      cor_spearman = r$cor_spearman, max_rel_score = r$max_rel_score,
      expected = r$expected, verdict = r$verdict, stringsAsFactors = FALSE)
  }))
  out <- file.path(cfg$RES_DIR, "accuracy.tsv")
  utils::write.table(flat, out, sep = "\t", quote = FALSE, row.names = FALSE)
  message("pairwise accuracy written to ", out)
  bad <- grepl("^FAILURE", flat$verdict)
  if (any(bad)) {
    message(sum(bad), " comparison(s) did not meet the expectation:")
    message(paste(" ", flat$verdict[bad], collapse = "\n"))
  }
  invisible(flat)
}

# -------------------------------------------------- 2. all tools, iHS / XP-EHH
# One tool's scores on a common scale: data frame name, freq (ALT, may be NA),
# score (unstandardised, common convention), native_std (or NA).
common_scores <- function(tool, file, stat) {
  if (grepl("^selscan", tool)) {
    d <- read_selscan_out(file, stat = stat)
    if (stat == "ihs") {
      return(data.frame(name = d$id, freq = as.numeric(d$freq),
        score = as.numeric(d$ihs), native_std = NA_real_))
    }
    return(data.frame(name = d$id, freq = NA_real_,
      score = as.numeric(d$xpehh), native_std = NA_real_))
  }
  if (tool == "tidygensel") {
    d <- readRDS(file)
    d <- d[!is.na(d$status) & d$status == "ok", , drop = FALSE]
    if (stat == "ihs") {
      return(data.frame(name = d$name, freq = d$freq, score = d$ihs,
        native_std = d$ihs_std))
    }
    return(data.frame(name = d$name, freq = NA_real_, score = d$xpehh,
      native_std = d$xpehh_std))
  }
  if (tool == "gensel") {
    d <- read_gensel(file)
    if (stat == "ihs") {
      return(data.frame(name = d$name, freq = d$freq, score = d$ihs,
        native_std = d$ihs_std))
    }
    return(data.frame(name = d$name, freq = NA_real_, score = d$xpehh,
      native_std = d$xpehh_std))
  }
  if (tool == "rehh") {
    d <- readRDS(file)
    # rehh: ln(REF/ALT) for iHS, ln(a/b) for XP-EHH; common: log10(ALT/REF),
    # log10(a/b). Its standardised iHS has the same orientation as its
    # unstandardised one, so it is flipped too.
    if (stat == "ihs") {
      return(data.frame(name = d$name, freq = d$freq,
        score = -d$score_unstd / log(10), native_std = -d$score_std))
    }
    return(data.frame(name = d$name, freq = NA_real_,
      score = d$score_unstd / log(10), native_std = d$score_std))
  }
  if (tool == "hapbin") {
    d <- read_tsv_chr(file)
    id <- d[[intersect(c("location", "id"), names(d))[1]]]
    if (stat == "ihs") {
      # ihsbin: iHS = ln(iHH_0 / iHH_1), 0 = REF, 1 = ALT
      return(data.frame(name = id, freq = NA_real_,
        score = log10(as.numeric(d$ihh_1) / as.numeric(d$ihh_0)),
        native_std = -as.numeric(d[["std ihs"]])))
    }
    return(data.frame(name = id, freq = NA_real_,
      score = log10(as.numeric(d$ihh_a1) / as.numeric(d$ihh_b1)),
      native_std = if ("std xpehh" %in% names(d)) as.numeric(d[["std xpehh"]]) else NA_real_))
  }
  stop("unknown tool ", tool, call. = FALSE)
}

# A gensel output (a TSV with a header; only the scored loci unless it was
# run with --all-loci), with the value columns as numbers.
read_gensel <- function(path) {
  d <- if (has_dt) {
    data.table::fread(path, header = TRUE, data.table = FALSE,
      colClasses = list(character = c("name", "chromosome")), na.strings = c("NA", ""))
  } else {
    utils::read.delim(path, stringsAsFactors = FALSE, na.strings = c("NA", ""))
  }
  if ("status" %in% names(d)) d <- d[is.na(d$status) | d$status == "ok", , drop = FALSE]
  d
}

# ------------------------------------------------ 3. gensel against tidygensel
GENSEL_TOL <- 1e-8

compare_gensel <- function(tsv, rds) {
  gs <- read_gensel(tsv)
  tg <- readRDS(rds)
  tg <- tg[!is.na(tg$status) & tg$status == "ok", , drop = FALSE]
  i <- match(gs$name, tg$name)
  keep <- !is.na(i)
  cols <- setdiff(intersect(names(gs), names(tg)),
    c("name", "chromosome", "position", "status"))
  cols <- cols[vapply(cols, function(cc) is.numeric(tg[[cc]]), logical(1))]
  worst <- 0
  worst_col <- NA_character_
  n_diff <- 0L
  for (cc in cols) {
    a <- as.numeric(gs[[cc]][keep])
    b <- as.numeric(tg[[cc]][i[keep]])
    both_na <- is.na(a) & is.na(b)
    rel <- abs(a - b) / pmax(abs(b), 1e-300)
    rel[abs(a - b) <= 1e-300] <- 0
    rel[both_na] <- 0
    rel[is.na(rel)] <- Inf # NA in one program only
    m <- max(c(0, rel))
    n_diff <- n_diff + sum(rel > GENSEL_TOL)
    if (m > worst) {
      worst <- m
      worst_col <- cc
    }
  }
  res <- list(n_gensel = nrow(gs), n_tidygensel = nrow(tg), n_common = sum(keep),
    n_only_gensel = sum(!keep), n_only_tidygensel = nrow(tg) - sum(keep),
    n_columns = length(cols), n_values_differ = n_diff, max_rel = worst,
    worst_column = worst_col)
  res$verdict <- if (res$n_only_gensel == 0 && res$n_only_tidygensel == 0 &&
    n_diff == 0) {
    sprintf("OK (identical: same %d loci, %d columns, max rel. diff. %.2g)",
      res$n_common, length(cols), worst)
  } else {
    sprintf("FAILURE (%d only in gensel, %d only in tidygensel, %d values differ; worst %s %.3g)",
      res$n_only_gensel, res$n_only_tidygensel, n_diff, worst_col, worst)
  }
  res
}

driver_gensel <- function(cfg) {
  files <- list.files(out_dir_of(cfg, "gensel"), pattern = "\\.tsv$", full.names = TRUE)
  files <- files[!grepl("^scratch\\.", basename(files))]
  rows <- list()
  for (f in files) {
    base <- sub("\\.[a-z0-9]+\\.tsv$", "", basename(f))
    tg <- parse_tag(base)
    if (is.null(tg)) next
    rds <- find_output(cfg, "tidygensel", tg$dataset, tg$stat, tg$phasing, tg$trunc)
    if (is.null(rds)) {
      message("no tidygensel output for gensel ", base, " (skipping)")
      next
    }
    r <- compare_gensel(f, rds)
    rows[[length(rows) + 1]] <- data.frame(dataset = tg$dataset, stat = tg$stat,
      phasing = tg$phasing, trunc_ok = tg$trunc, threads = tg$threads,
      n_gensel = r$n_gensel, n_tidygensel = r$n_tidygensel, n_common = r$n_common,
      n_only_gensel = r$n_only_gensel, n_only_tidygensel = r$n_only_tidygensel,
      n_columns = r$n_columns, n_values_differ = r$n_values_differ,
      max_rel = r$max_rel, verdict = r$verdict, stringsAsFactors = FALSE)
    cat(sprintf("gensel     %-10s %-6s %-9s tr%s t%-3s | %s\n", tg$dataset, tg$stat,
      tg$phasing, tg$trunc, tg$threads, r$verdict))
  }
  if (!length(rows)) {
    message("nothing to compare (gensel)")
    return(invisible(NULL))
  }
  flat <- do.call(rbind, rows)
  out <- file.path(cfg$RES_DIR, "accuracy_gensel.tsv")
  utils::write.table(flat, out, sep = "\t", quote = FALSE, row.names = FALSE)
  message("gensel against tidygensel written to ", out)
  bad <- grepl("^FAILURE", flat$verdict)
  if (any(bad)) message(sum(bad), " gensel output(s) differ from tidygensel's")
  invisible(flat)
}

# The common standardisation: 100 bins of ALT frequency (selscan norm,
# tidygensel standardise_by_freq), sample sd, bins with < 20 loci give NA;
# genome-wide if there are no frequencies (XP-EHH).
std_common <- function(score, freq, n_bins = 100, min_n = 20) {
  if (all(is.na(freq))) {
    return((score - mean(score, na.rm = TRUE)) / stats::sd(score, na.rm = TRUE))
  }
  bin <- pmin(floor(freq * n_bins), n_bins - 1)
  out <- rep(NA_real_, length(score))
  for (b in unique(bin[!is.na(bin)])) {
    k <- which(bin == b & is.finite(score))
    if (length(k) >= min_n) {
      out[k] <- (score[k] - mean(score[k])) / stats::sd(score[k])
    }
  }
  out
}

driver_crosstool <- function(cfg) {
  tools <- c("selscan21", "selscan3", "selscan3_thap", "tidygensel", "gensel",
    "rehh", "hapbin")
  # every (dataset, iHS/XP-EHH, phasing) that some tool produced
  cells <- list()
  for (tool in tools) {
    f <- list.files(out_dir_of(cfg, tool), full.names = FALSE)
    f <- f[!grepl("^scratch\\.", f)]
    for (x in f) {
      tg <- parse_tag(sub("(\\.[a-z0-9]+)?\\.(out|rds|tsv)$", "", x))
      if (!is.null(tg) && tg$stat %in% c("ihs", "xpehh")) {
        cells[[paste(tg$dataset, tg$stat, tg$phasing)]] <- tg
      }
    }
  }
  rows <- list()
  for (cell in cells) {
    sc <- list()
    for (tool in tools) {
      # the timing runs: --trunc-ok as configured; hapbin has no such option
      tr <- if (tool == "hapbin") "0" else cfg$P_TRUNC_OK
      f <- find_output(cfg, tool, cell$dataset, cell$stat, cell$phasing, tr)
      if (!is.null(f)) sc[[tool]] <- common_scores(tool, f, cell$stat)
    }
    if (length(sc) < 2) next
    # ALT frequencies, from the first tool that reports them exactly
    freq_ref <- NULL
    for (tool in c("tidygensel", "gensel", "selscan3", "selscan21", "rehh")) {
      if (!is.null(sc[[tool]]) && !all(is.na(sc[[tool]]$freq))) {
        freq_ref <- sc[[tool]][, c("name", "freq")]
        break
      }
    }
    for (tool in names(sc)) {
      d <- sc[[tool]]
      if (!is.null(freq_ref) && cell$stat == "ihs") {
        d$freq <- freq_ref$freq[match(d$name, freq_ref$name)]
      }
      d$std <- std_common(d$score, d$freq)
      sc[[tool]] <- d
    }
    pairs <- utils::combn(names(sc), 2)
    for (k in seq_len(ncol(pairs))) {
      a <- sc[[pairs[1, k]]]
      b <- sc[[pairs[2, k]]]
      m <- match(a$name, b$name)
      ok <- !is.na(m)
      cor2 <- function(x, y, method = "pearson") {
        keep <- is.finite(x) & is.finite(y)
        if (sum(keep) < 3) return(NA_real_)
        stats::cor(x[keep], y[keep], method = method)
      }
      for (measure in c("unstandardised", "standardised_common", "standardised_native")) {
        x <- switch(measure, unstandardised = a$score[ok],
          standardised_common = a$std[ok], standardised_native = a$native_std[ok])
        y <- switch(measure, unstandardised = b$score[m[ok]],
          standardised_common = b$std[m[ok]], standardised_native = b$native_std[m[ok]])
        rows[[length(rows) + 1]] <- data.frame(
          dataset = cell$dataset, stat = cell$stat, phasing = cell$phasing,
          measure = measure, tool_a = pairs[1, k], tool_b = pairs[2, k],
          n_a = nrow(a), n_b = nrow(b),
          n_common = sum(is.finite(x) & is.finite(y)),
          pearson = cor2(x, y), spearman = cor2(x, y, "spearman"),
          stringsAsFactors = FALSE)
      }
    }
  }
  if (!length(rows)) {
    message("nothing to compare (cross-tool)")
    return(invisible(NULL))
  }
  flat <- do.call(rbind, rows)
  out <- file.path(cfg$RES_DIR, "accuracy_crosstool.tsv")
  utils::write.table(flat, out, sep = "\t", quote = FALSE, row.names = FALSE)
  shown <- flat[flat$measure != "standardised_native" | is.finite(flat$pearson), ]
  print(shown[, c("dataset", "stat", "phasing", "measure", "tool_a", "tool_b",
    "n_common", "pearson", "spearman")], row.names = FALSE, digits = 4)
  message("cross-tool accuracy written to ", out)
  invisible(flat)
}

args <- commandArgs(trailingOnly = TRUE)
SELSCAN3_VERSION <- Sys.getenv("SELSCAN3_VERSION", "3.1.0")
if (length(args) >= 4) {
  r <- compare_one(args[1], args[2], args[3], args[4],
    if (length(args) >= 5) args[5] else "genetic",
    if (length(args) >= 6) args[6] else "selscan3")
  r$dataset <- basename(args[1])
  cat(format_row(r), "\n")
} else if (!length(args)) {
  cfg <- read_config()
  if (nzchar(cfg$SELSCAN3_VERSION %||% "")) SELSCAN3_VERSION <- cfg$SELSCAN3_VERSION
  dir.create(file.path(cfg$RES_DIR, "accuracy"), showWarnings = FALSE,
    recursive = TRUE)
  driver_pairwise(cfg)
  driver_gensel(cfg)
  driver_crosstool(cfg)
} else {
  stop("usage: 07_compare_outputs.R [<selscan.out> <tidygensel.rds> <stat> <phasing> [map] [ref]]",
    call. = FALSE)
}
