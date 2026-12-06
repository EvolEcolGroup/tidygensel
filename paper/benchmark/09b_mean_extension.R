# 09b - Measure exact mean extension T_bar (loci crossed per core per
# direction) and decay-cap statistics (fraction of edges skipped, retry rate)
# for benchmark datasets and/or for the max-extend grid of 09_extension.sh.
#
# Usage:
#   Rscript 09b_mean_extension.R datasets [dataset ...]
#     -> writes $RES_DIR/mean_extension.tsv (all datasets in profile that have
#        a built gen_tibble in $GT_DIR)
#   Rscript 09b_mean_extension.R grid <dataset> <stat> <phasing> <max_extend_list>
#     -> appends rows to $RES_DIR/extension_tbar.tsv

suppressWarnings(suppressMessages({
  library(dplyr, warn.conflicts = FALSE)
}))

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))

load_packages <- function(cfg) {
  if (nzchar(cfg$TG_LIB)) {
    .libPaths(c(cfg$TG_LIB, .libPaths()))
    library(tidygensel, lib.loc = cfg$TG_LIB)
  } else {
    library(tidygensel)
  }
  cache_dir <- file.path(cfg$BENCH_WORK, "rcpp_cache")
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  Rcpp::sourceCpp(
    file.path(bench_dir, "lib", "mean_extension.cpp"),
    cacheDir = cache_dir
  )
}

measure_one <- function(x, ds_name, stat, phased, cutoff, max_extend,
                        max_gap, trunc_ok, maf, n_cores = 4L) {
  fbm <- attr(x$genotypes, "fbm")
  loci <- tidypopgen::show_loci(x)
  rows <- vctrs::vec_data(x$genotypes)
  lut_phased <- tidygensel::phased_bytes
  storage.mode(lut_phased) <- "integer"
  code <- fbm$code256
  ok_code <- !is.na(code) & code == round(code) & code >= 0 & code <= 2
  lut_unphased <- rep(NA_integer_, 256L)
  lut_unphased[ok_code] <- as.integer(code[ok_code])

  is_xp <- stat %in% c("xpehh", "xpnsl")
  if (is_xp) {
    cnt <- tidypopgen::loci_alt_freq(
      dplyr::ungroup(x), as_counts = TRUE, n_cores = n_cores
    )
    n_alt <- cnt[, 1]
    n_valid <- cnt[, 2]
    retained <- rep(TRUE, nrow(loci))
    is_core <- n_alt > 0 & n_alt < n_valid
  } else {
    cnt <- tidypopgen::loci_alt_freq(
      dplyr::ungroup(x), as_counts = TRUE, n_cores = n_cores
    )
    n_alt <- cnt[, 1]
    n_valid <- cnt[, 2]
    minor <- pmin(n_alt, n_valid - n_alt)
    freq_min <- minor / n_valid
    retained <- !is.na(freq_min) & freq_min >= maf
    is_core <- retained & freq_min > 0
  }

  idx <- which(retained)
  chrom <- as.character(loci$chromosome[idx])
  by_chr <- split(idx, factor(chrom, levels = unique(chrom)))

  t_ok <- integer(0)
  t_all <- integer(0)
  n_cores_scored <- 0L
  total_edges <- 0
  kept_first <- 0
  kept_all <- 0
  n_core_dirs <- 0
  n_retried_dirs <- 0

  for (ii in by_chr) {
    res <- measure_extension_cpp(
      BM = fbm,
      rows = as.integer(rows),
      cols = as.integer(loci$big_index[ii]),
      pos = as.numeric(loci$position[ii]),
      is_core = as.logical(is_core[ii]),
      lut_phased = lut_phased,
      lut_unphased = lut_unphased,
      stat_name = stat,
      phased = phased,
      cutoff = cutoff,
      max_extend = max_extend,
      max_gap = max_gap,
      trunc_ok = trunc_ok,
      maf = maf
    )
    both_ok <- res$status_down == 1L & res$status_up == 1L
    n_cores_scored <- n_cores_scored + sum(both_ok)
    t_ok <- c(t_ok, res$t_fin_down[both_ok], res$t_fin_up[both_ok])
    t_all <- c(
      t_all,
      res$t_fin_down[!is.na(res$t_fin_down)],
      res$t_fin_up[!is.na(res$t_fin_up)]
    )
    total_edges <- total_edges + res$total_edges
    kept_first <- kept_first + res$kept_edges_first
    kept_all <- kept_all + res$kept_edges_all
    n_core_dirs <- n_core_dirs + res$n_core_dirs
    n_retried_dirs <- n_retried_dirs + res$n_retried_dirs
  }

  data.frame(
    dataset = ds_name,
    stat = stat,
    phasing = if (phased) "phased" else "unphased",
    cutoff = cutoff,
    max_extend = max_extend,
    trunc_ok = as.integer(trunc_ok),
    n_loci_retained = length(idx),
    n_cores_scored = n_cores_scored,
    n_core_dirs = n_core_dirs,
    mean_T_per_dir = if (length(t_ok)) mean(t_ok) else NA_real_,
    mean_T_both_dirs = if (length(t_ok)) 2 * mean(t_ok) else NA_real_,
    median_T_per_dir = if (length(t_ok)) stats::median(t_ok) else NA_real_,
    p95_T_per_dir = if (length(t_ok)) unname(stats::quantile(t_ok, 0.95)) else NA_real_,
    max_T_per_dir = if (length(t_ok)) max(t_ok) else NA_integer_,
    mean_T_all_dirs = if (length(t_all)) mean(t_all) else NA_real_,
    frac_edges_skipped_first = if (total_edges > 0) 1 - kept_first / total_edges else NA_real_,
    frac_edges_kept_all = if (total_edges > 0) kept_all / total_edges else NA_real_,
    frac_dirs_retried = if (n_core_dirs > 0) n_retried_dirs / n_core_dirs else NA_real_,
    stringsAsFactors = FALSE
  )
}

append_tsv <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  has_file <- file.exists(path) && file.info(path)$size > 0
  utils::write.table(
    df, path, sep = "\t", quote = FALSE, row.names = FALSE,
    col.names = !has_file, append = has_file
  )
}

cfg <- read_config()
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("usage: 09b_mean_extension.R datasets [ds...] | grid <ds> <stat> <phasing> <max_ext_csv>")
}
load_packages(cfg)

mode <- args[1]
if (mode == "datasets") {
  ds_tab <- read_datasets(cfg)
  if (length(args) > 1) {
    ds_tab <- ds_tab[ds_tab$name %in% args[-1], , drop = FALSE]
  }
  out_path <- file.path(cfg$RES_DIR, "mean_extension.tsv")
  rows_out <- list()
  for (i in seq_len(nrow(ds_tab))) {
    ds <- ds_tab[i, ]
    gt_file <- file.path(cfg$GT_DIR, paste0(ds$name, ".gt"))
    if (!file.exists(gt_file)) {
      message("skip ", ds$name, " (no ", gt_file, ")")
      next
    }
    x <- tidypopgen::gt_load(gt_file)
    stats_list <- strsplit(ds$stats, ",")[[1]]
    for (st in stats_list) {
      me <- if (st %in% c("nsl", "xpnsl")) num(cfg$P_MAX_EXTEND_NSL) else num(cfg$P_MAX_EXTEND)
      co <- if (st == "nsl") 0 else num(cfg$P_CUTOFF)
      for (ph in c(TRUE, FALSE)) {
        if (st == "ihh12" && !ph) next
        message("measuring ", ds$name, " ", st, " ", if (ph) "phased" else "unphased")
        rows_out[[length(rows_out) + 1L]] <- measure_one(
          x = x, ds_name = ds$name, stat = st, phased = ph,
          cutoff = co, max_extend = me,
          max_gap = num(cfg$P_MAX_GAP), trunc_ok = flag(cfg$P_TRUNC_OK),
          maf = num(cfg$P_MAF)
        )
      }
    }
  }
  if (length(rows_out)) {
    res <- do.call(rbind, rows_out)
    if (file.exists(out_path) && file.info(out_path)$size > 0) {
      old <- utils::read.table(out_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
      key_cols <- c("dataset", "stat", "phasing", "cutoff", "max_extend", "trunc_ok")
      key_old <- do.call(paste, c(old[key_cols], sep = "|"))
      key_new <- do.call(paste, c(res[key_cols], sep = "|"))
      res <- rbind(old[!(key_old %in% key_new), , drop = FALSE], res)
    }
    utils::write.table(res, out_path, sep = "\t", quote = FALSE, row.names = FALSE)
    message("wrote ", out_path)
  }
} else if (mode == "grid") {
  if (length(args) < 5) {
    stop("usage: 09b_mean_extension.R grid <dataset> <stat> <phasing> <max_ext_csv> [cutoff]")
  }
  ds_name <- args[2]
  stat <- args[3]
  phased <- identical(args[4], "phased")
  grid_vals <- as.numeric(strsplit(args[5], ",")[[1]])
  co <- if (length(args) >= 6) as.numeric(args[6]) else {
    if (stat == "nsl") 0 else num(cfg$P_CUTOFF)
  }
  gt_file <- file.path(cfg$GT_DIR, paste0(ds_name, ".gt"))
  x <- tidypopgen::gt_load(gt_file)
  out_path <- file.path(cfg$RES_DIR, "extension_tbar.tsv")
  rows_out <- lapply(grid_vals, function(me) {
    message("grid ", ds_name, " ", stat, " max_extend=", me)
    measure_one(
      x = x, ds_name = ds_name, stat = stat, phased = phased,
      cutoff = co, max_extend = me,
      max_gap = num(cfg$P_MAX_GAP), trunc_ok = flag(cfg$P_TRUNC_OK),
      maf = num(cfg$P_MAF)
    )
  })
  res <- do.call(rbind, rows_out)
  append_tsv(res, out_path)
  message("appended to ", out_path)
} else {
  stop("unknown mode: ", mode)
}
