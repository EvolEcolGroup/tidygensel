# 07 - Compare the tidygensel and selscan outputs of every run.
#
# Usage:
#   Rscript 07_compare_outputs.R                       (every pair it finds)
#   Rscript 07_compare_outputs.R <selscan.out> <tidygensel.rds> <stat> <phasing>
#
# What is compared, for each (dataset, statistic, phasing):
#   * the set of scored loci: selscan prints one line per core it scored,
#     tidygensel one row per locus with `status == "ok"`;
#   * the values: the two integrated haplotype homozygosities and the score.
#     selscan prints 6 significant digits, so "identical" means
#     sprintf("%g", tidygensel) equals the string selscan printed. The
#     relative difference is also reported, together with the Pearson and
#     Spearman correlations of the scores (what the selscan 2.1 paper reports
#     in its Table 7).
#
# Expected differences (DECISIONS.md section 2). tidygensel implements the
# selscan v2.0 rules, which selscan v3 follows except where noted:
#   ihs   phased    identical to v3
#   nsl   phased    same loci, different values: v3 stops integrating phased
#                   nSL at --cutoff although nSL has no cutoff (a v3 bug)
#   ihh12 phased    identical to v3
#   xpehh phased    identical to v3
#   xpnsl phased    identical to v3
#   *     unphased  v3 differs from v2.0.3 in several ways (it drops cores
#                   "with no variation", drops loci as "duplicate positions",
#                   and its iHS/nSL values differ); correlation only
# The table below drives the verdict, so a run that is "expected identical"
# and is not is reported as a FAILURE, while a known difference is not.
#
# Map modes. With MAP_MODE=physical the benchmark runs selscan with --pmap,
# which uses the position *in Mb* as the genetic position; tidygensel's
# map = "physical" does the same (since commit "Use physical positions in Mb
# with map = "physical""), so no rescaling is needed. `MAP_SCALE` below
# can be set to 1e6 to compare with outputs of older tidygensel versions,
# which used positions in bp.

suppressWarnings(suppressMessages({
  has_dt <- requireNamespace("data.table", quietly = TRUE)
}))

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})

read_config <- function() {
  out <- system2("bash", shQuote(file.path(bench_dir, "lib", "dump_config.sh")),
    stdout = TRUE)
  setNames(as.list(sub("^[^=]*=", "", out)), sub("=.*$", "", out))
}

# integrals of tidygensel / selscan with map = "physical" (1 since tidygensel
# uses Mb, as selscan's --pmap)
MAP_SCALE <- as.numeric(Sys.getenv("MAP_SCALE", "1"))

# ----------------------------------------------------------- column mapping
# For each statistic and phasing: the tidygensel columns matching selscan's
# two integral columns and its score, and whether the integrals are scaled by
# the genetic distance (so that --pmap needs the 1e6 rescaling).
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

# What we expect of selscan v3 (see the header).
EXPECT <- list(
  ihs_phased = "identical", nsl_phased = "same_loci",
  ihh12_phased = "identical", xpehh_phased = "identical",
  xpnsl_phased = "identical",
  ihs_unphased = "correlated", nsl_unphased = "correlated",
  xpehh_unphased = "correlated", xpnsl_unphased = "correlated"
)

# ------------------------------------------------------------------ reading
# Read a selscan .out file, keeping the printed strings as well as the values
# (only the columns needed: these files have up to 6 M rows).
read_selscan_out <- function(path, keep = NULL) {
  if (has_dt) {
    d <- data.table::fread(path, header = TRUE, colClasses = "character",
      data.table = FALSE)
  } else {
    d <- utils::read.delim(path, colClasses = "character",
      stringsAsFactors = FALSE)
  }
  names(d) <- tolower(names(d))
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

# --------------------------------------------------------------- comparison
compare_one <- function(out_file, rds_file, stat, phasing, map_mode = "genetic",
                        detail_file = NULL) {
  key <- paste(stat, phasing, sep = "_")
  spec <- COLS[[key]]
  if (is.null(spec)) stop("no column mapping for ", key, call. = FALSE)
  sc <- selscan_cols(stat)
  ss <- read_selscan_out(out_file, keep = sc)
  tg <- readRDS(rds_file)
  if (!all(c("id", sc) %in% names(ss))) {
    stop("unexpected columns in ", out_file, ": ", paste(names(ss), collapse = ", "),
      call. = FALSE)
  }
  tg_ok <- tg[!is.na(tg$status) & tg$status == "ok", , drop = FALSE]
  i <- match(ss$id, tg_ok$name)
  n_common <- sum(!is.na(i))
  res <- list(
    stat = stat, phasing = phasing, map = map_mode,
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
    # the value columns (not the score) are scaled by the genetic distance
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
  expect <- EXPECT[[key]]
  res$expected <- expect
  res$verdict <- verdict(res, expect)
  # the aligned values, for a closer look: a sample normally, everything when
  # the comparison did not meet the expectation (these files can be large, so
  # only the columns compared are kept)
  if (!is.null(detail_file) && nrow(ss_c)) {
    failed <- grepl("^FAILURE", res$verdict)
    i <- if (failed || nrow(ss_c) <= 5000) {
      seq_len(nrow(ss_c))
    } else {
      sort(sample.int(nrow(ss_c), 5000))
    }
    saveRDS(list(summary = res, complete = failed || nrow(ss_c) <= 5000,
      selscan = ss_c[i, , drop = FALSE],
      tidygensel = tg_c[i, c("name", spec$tg), drop = FALSE]),
    detail_file, compress = FALSE)
  }
  res
}

verdict <- function(res, expect) {
  same_loci <- res$n_only_selscan == 0 && res$n_only_tidygensel == 0
  all_same <- isTRUE(res$frac_identical > 0.999)
  switch(expect,
    identical = if (same_loci && all_same) "OK (identical)" else
      sprintf("FAILURE (expected identical: %s, %.4f identical)",
        if (same_loci) "same loci" else "different loci", res$frac_identical),
    same_loci = if (same_loci) {
      sprintf("OK (same loci, values differ as expected, cor %.4f)", res$cor)
    } else {
      sprintf("FAILURE (expected the same loci: %d only in selscan, %d only in tidygensel)",
        res$n_only_selscan, res$n_only_tidygensel)
    },
    correlated = sprintf("OK (known v3 difference, cor %.4f, %.1f%% identical)",
      res$cor, 100 * res$frac_identical),
    sprintf("cor %.4f", res$cor)
  )
}

format_row <- function(r) {
  sprintf(paste0("%-10s %-9s %-9s selscan %8d, tidygensel %8d, common %8d ",
    "| identical %7.3f%% | cor %.5f (rho %.5f) | %s"),
    r$dataset %||% "", r$stat, r$phasing, r$n_selscan, r$n_tidygensel,
    r$n_common, 100 * r$frac_identical, r$cor, r$cor_spearman, r$verdict)
}
`%||%` <- function(a, b) if (is.null(a)) b else a

# ---------------------------------------------------------------- the driver
# Pair every selscan output in $RES_DIR/selscan with the tidygensel .rds of
# the same (dataset, statistic, phasing); the thread count does not change the
# results (tidygensel's tests check that), so the 1 thread run is compared.
driver <- function(cfg) {
  ss_dir <- file.path(cfg$RES_DIR, "selscan")
  tg_dir <- file.path(cfg$RES_DIR, "tidygensel")
  files <- list.files(ss_dir, pattern = "\\.out$", full.names = TRUE)
  files <- files[!grepl("^scratch\\.", basename(files))]
  rows <- list()
  for (f in files) {
    # <dataset>.<stat>.<phasing>.t<threads>.<stat>.out
    base <- sub("\\.out$", "", basename(f))
    parts <- strsplit(base, ".", fixed = TRUE)[[1]]
    if (length(parts) < 5) next
    stat <- parts[length(parts)]
    tag <- paste(parts[-length(parts)], collapse = ".")
    dataset <- parts[1]
    phasing <- parts[length(parts) - 2]
    rds <- file.path(tg_dir, paste0(tag, ".rds"))
    if (!file.exists(rds)) {
      # 06_run_tidygensel.R keeps the full result of one thread count only
      # (the results do not depend on it): fall back to whichever is there
      alt <- list.files(tg_dir, full.names = TRUE, pattern = paste0(
        "^", gsub(".", "\\.", paste(parts[1:(length(parts) - 2)],
          collapse = "."), fixed = TRUE), "\\.t[0-9]+\\.rds$"))
      if (!length(alt)) {
        message("no tidygensel output for ", tag, " (skipping)")
        next
      }
      rds <- alt[1]
    }
    r <- compare_one(f, rds, stat, phasing, cfg$MAP_MODE,
      detail_file = file.path(cfg$RES_DIR, "accuracy",
        paste0(tag, ".detail.rds")))
    r$dataset <- dataset
    r$threads <- sub("^t", "", parts[length(parts) - 1])
    rows[[length(rows) + 1]] <- r
    cat(format_row(r), "\n")
  }
  if (!length(rows)) {
    message("nothing to compare")
    return(invisible(NULL))
  }
  flat <- do.call(rbind, lapply(rows, function(r) {
    data.frame(dataset = r$dataset, stat = r$stat, phasing = r$phasing,
      map = r$map, threads = r$threads, n_selscan = r$n_selscan,
      n_tidygensel = r$n_tidygensel, n_common = r$n_common,
      n_only_selscan = r$n_only_selscan,
      n_only_tidygensel = r$n_only_tidygensel,
      n_identical = r$n_identical, frac_identical = r$frac_identical,
      cor = r$cor, cor_spearman = r$cor_spearman,
      max_rel_score = r$max_rel_score, expected = r$expected,
      verdict = r$verdict, stringsAsFactors = FALSE)
  }))
  out <- file.path(cfg$RES_DIR, "accuracy.tsv")
  utils::write.table(flat, out, sep = "\t", quote = FALSE, row.names = FALSE)
  message("accuracy table written to ", out)
  bad <- grepl("^FAILURE", flat$verdict)
  if (any(bad)) {
    message(sum(bad), " comparison(s) did not meet the expectation:")
    message(paste(" ", flat$verdict[bad], collapse = "\n"))
  }
  invisible(flat)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 4) {
  r <- compare_one(args[1], args[2], args[3], args[4],
    if (length(args) >= 5) args[5] else "genetic")
  r$dataset <- basename(args[1])
  cat(format_row(r), "\n")
  str(r$per_col)
} else if (!length(args)) {
  cfg <- read_config()
  dir.create(file.path(cfg$RES_DIR, "accuracy"), showWarnings = FALSE,
    recursive = TRUE)
  driver(cfg)
} else {
  stop("usage: 07_compare_outputs.R [<selscan.out> <tidygensel.rds> <stat> <phasing> [map]]",
    call. = FALSE)
}
