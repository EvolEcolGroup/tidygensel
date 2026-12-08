# 08 - Turn $RES_DIR/timings.tsv, accuracy.tsv, accuracy_crosstool.tsv and
# the site counts into the tables and figures of the paper, mirroring Tables
# 1-7, S1 and Figures 3 and 5 of Rahman, Smith & Szpiech (2025), with every
# tool side by side: selscan v2.1 (the paper's version), selscan v3.0.1 (the
# latest release), tidygensel, gensel, and, on the small datasets of the
# all-tools comparison (SMALL_DATASETS), rehh and hapbin.
#
# Usage: Rscript 08_tables.R [results dir]
#
# Writes, into <results>/tables and <results>/figures:
#   table1_datasets       individuals, haplotypes, sites, sites MAF >= 0.05
#   table_alltools        every tool on the small datasets (SMALL_DATASETS)
#   table_alltools_fold   the same, as total time relative to gensel's
#   table2_ihs            phased iHS, per dataset and thread count (Table 2)
#   table4_phasing        phased vs unphased iHS (Table 4)
#   table5_xp             XP-EHH and XP-nSL (Table 5)
#   tableS1_other         nSL, iHH12, XP-nSL (Table S1)
#   table6_scaling        sample size scaling (Table 6)
#   table_all_runs        every cell of every tool
#   table_preparation     one-off input preparation: the tidygensel gen_tibble
#                         build, the hapbin hap files
#   table7_accuracy       tidygensel vs selscan v3.0.1 (and v2.0.3), with and
#                         without --trunc-ok
#   table7_gensel         gensel vs tidygensel (expected identical)
#   table7_crosstool      correlation of iHS / XP-EHH between all tools,
#                         lower triangle (the paper's Table 7)
#   figure3_scaling.png   time and memory against haplotypes (Figure 3)
#   figure5_tradeoff.png  time against memory on one dataset (Figure 5)
#   figure_alltools.png   total time of every tool on the small datasets
# each as .md (with footnotes) and .csv.
#
# Times. Each cell reports two times, for every tool:
#   total  the whole process, as `/usr/bin/time -v` measured it
#   scan   the statistic itself, without reading the input:
#            selscan     "Program took" - "Input file loaded in" (its log)
#            tidygensel  the loci_*() call, without gt_load()
#            rehh        scan_hh() + ihh2ihs()/ies2xpehh(), without
#                        data2haplohh()
#            hapbin      its own "Calculations took"
#            gensel      the scan of each chromosome as it reports it, after
#                        the chromosome has been read from the VCF
# and the one-off preparation of the input (the gen_tibble build, the hapbin
# hap files) is reported on its own rows, not added to either. Repeats: the
# first warms the page cache and is dropped when there are at least three;
# the minimum (and the median, in the CSV) of the rest is reported.
#
# Memory. Each cell leads with the anonymous (allocated) memory, the peak of
# RssAnon over the process tree, and gives the peak resident set size of
# `/usr/bin/time -v` beside it. The two differ for tidygensel, which reads the
# genotypes through a memory map: its resident set includes file pages of the
# backing file that the kernel keeps as page cache and can drop at any time,
# so peak RSS overstates the memory it needs (by up to the size of the
# backing file). For selscan, rehh and hapbin, which read their input into
# allocated memory, the two agree.
#
# Tables 2, 4, 5, S1 and 6 leave out the small datasets, which have tables
# of their own (table_alltools, table_alltools_fold, figure_alltools).
#
# Runs that hit the time cap (48 hours, as in the paper; 4 hours for rehh and
# hapbin, which run on the small datasets only) are marked "*"; runs that
# failed (e.g. killed for lack of memory) are marked "x"; cells a tool does
# not implement or did not run are "-".

args <- commandArgs(trailingOnly = TRUE)
bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))
cfg <- read_config()
res_dir <- if (length(args) >= 1) args[1] else cfg$RES_DIR
tab_dir <- file.path(res_dir, "tables")
fig_dir <- file.path(res_dir, "figures")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

read_if <- function(path, ...) {
  if (!file.exists(path)) {
    message("missing ", path)
    return(NULL)
  }
  utils::read.delim(path, stringsAsFactors = FALSE, ...)
}
timings <- read_if(file.path(res_dir, "timings.tsv"))
accuracy <- read_if(file.path(res_dir, "accuracy.tsv"))
crosstool <- read_if(file.path(res_dir, "accuracy_crosstool.tsv"))
acc_gensel <- read_if(file.path(res_dir, "accuracy_gensel.tsv"))
# the cap of rehh and hapbin, for the runs stopped there
TIME_LIMIT_SLOW <- suppressWarnings(as.numeric(cfg$TIME_LIMIT_rehh))
if (!is.finite(TIME_LIMIT_SLOW)) TIME_LIMIT_SLOW <- 14400
sites <- read_if(file.path(cfg$FILT_DIR, "sites.tsv"))

TOOL_ORDER <- c("selscan21", "selscan3", "selscan3_thap", "tidygensel", "gensel",
  "rehh", "hapbin")
SMALL <- strsplit(trimws(cfg$SMALL_DATASETS), "[ ,]+")[[1]]
SELSCAN3_VERSION <- if (nzchar(cfg$SELSCAN3_VERSION %||% "")) {
  cfg$SELSCAN3_VERSION
} else {
  "3.1.0"
}
tool_label <- function(tool, version = NA) {
  lab <- c(selscan21 = "selscan v2.1",
    selscan3 = paste0("selscan v", SELSCAN3_VERSION),
    selscan3_thap = paste0("selscan v", SELSCAN3_VERSION, " (IMPUTE input)"),
    selscan203 = "selscan v2.0.3", tidygensel = "tidygensel", gensel = "gensel",
    rehh = "rehh", hapbin = "hapbin")[tool]
  ifelse(is.na(lab), tool, ifelse(tool %in% c("tidygensel", "gensel", "rehh", "hapbin") &
    !is.na(version) & version != "NA", paste(lab, version), lab))
}

MEM_NOTE <- paste0(
  "Memory: *allocated* is the peak anonymous resident memory (RssAnon) of ",
  "the process tree; *peak RSS* is the maximum resident set size reported by ",
  "`/usr/bin/time -v`. tidygensel reads the genotypes through a memory map ",
  "of the gen_tibble's backing file; the pages of that file it touches count ",
  "in its resident set but are page cache, which the kernel can reclaim at ",
  "any time, so its peak RSS overstates the memory it needs (by up to the ",
  "size of the backing file). The other tools read their input into ",
  "allocated memory, and the two numbers agree.")
TIME_NOTE <- paste0(
  "Time: *total* is the whole process (`/usr/bin/time -v`, including reading ",
  "the input); *scan* excludes reading the input (selscan: its 'Program ",
  "took' minus 'Input file loaded in'; tidygensel: the scan without opening ",
  "the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without ",
  "data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of ",
  "the chromosomes it reports, after reading each from the VCF). selscan, ",
  "gensel and rehh read the same VCF on every run, so their total times ",
  "compare directly. One-off input ",
  "preparation (the tidygensel gen_tibble, the hapbin hap files) is in ",
  "table_preparation. Minimum over repeats (the first dropped as a warm-up ",
  "when there are three or more). * = stopped at the time cap (48 hours; ",
  "4 hours for rehh and hapbin), ",
  "x = failed (see the status column of timings.tsv), - = not run or not ",
  "implemented.")

# ------------------------------------------------------------------ helpers
fmt_time <- function(s) {
  vapply(s, function(x) {
    if (is.na(x)) return("-")
    if (!is.finite(x)) return("-")
    h <- floor(x / 3600)
    m <- floor((x - 3600 * h) / 60)
    sec <- x - 3600 * h - 60 * m
    if (h > 0) sprintf("%d:%02d:%02.0f", h, m, sec)
    else if (m > 0) sprintf("%d:%04.1f", m, sec)
    else sprintf("%.2fs", sec)
  }, character(1))
}
fmt_gb <- function(kb) {
  ifelse(is.na(kb) | !is.finite(kb), "-", sprintf("%.2f", as.numeric(kb) / 1048576))
}

write_table <- function(df, name, caption, notes = character(0)) {
  utils::write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE)
  md <- c(paste0("### ", caption), "",
    paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
    "", if (length(notes)) paste0("<sub>", notes, "</sub>\n"), "")
  writeLines(md, file.path(tab_dir, paste0(name, ".md")))
  cat(paste(md, collapse = "\n"), "\n")
  invisible(df)
}

# The repeats of one cell, as one row: min/median of the total and of the
# scan alone, the memory, and the status.
summarise_runs <- function(d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  for (v in c("wall_s", "inner_s", "load_s", "maxrss_kb", "anon_kb", "n_scored")) {
    d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
  }
  key <- with(d, paste(tool, dataset, stat, phasing, threads, map, trunc_ok, sep = "\r"))
  do.call(rbind, lapply(split(d, key), function(g) {
    g <- g[order(as.integer(g$rep)), , drop = FALSE]
    ok <- g[g$status == "ok", , drop = FALSE]
    status <- if (nrow(ok)) "ok" else if (any(g$status == "timeout")) "timeout" else g$status[1]
    use <- if (nrow(ok) >= 3) ok[-1, , drop = FALSE] else ok
    scan_s <- if (!nrow(use)) numeric(0) else if (grepl("^selscan", g$tool[1])) {
      use$inner_s - use$load_s
    } else {
      use$inner_s
    }
    mn <- function(x) if (length(x) && any(is.finite(x))) min(x, na.rm = TRUE) else NA_real_
    md <- function(x) if (length(x) && any(is.finite(x))) stats::median(x, na.rm = TRUE) else NA_real_
    mx <- function(x) if (length(x) && any(is.finite(x))) max(x, na.rm = TRUE) else NA_real_
    data.frame(
      tool = g$tool[1], version = g$version[1], dataset = g$dataset[1],
      stat = g$stat[1], phasing = g$phasing[1],
      threads = as.integer(g$threads[1]), map = g$map[1],
      trunc_ok = g$trunc_ok[1], status = status, n_rep = nrow(use),
      total_min = mn(use$wall_s), total_med = md(use$wall_s),
      scan_min = mn(scan_s), scan_med = md(scan_s), load_med = md(use$load_s),
      anon_kb = mx(use$anon_kb), maxrss_kb = mx(use$maxrss_kb),
      n_scored = mx(use$n_scored), stringsAsFactors = FALSE
    )
  }))
}

# The cell of a tool, as display strings (handles timeouts and failures).
cell_strings <- function(r) {
  if (is.null(r) || !nrow(r)) {
    return(c(total = "-", scan = "-", alloc = "-", rss = "-"))
  }
  if (r$status == "timeout") return(c(total = "*", scan = "*", alloc = "*", rss = "*"))
  if (r$status != "ok") return(c(total = "x", scan = "x", alloc = "x", rss = "x"))
  c(total = fmt_time(r$total_min), scan = fmt_time(r$scan_min),
    alloc = fmt_gb(r$anon_kb), rss = fmt_gb(r$maxrss_kb))
}

# A comparison table: one row per (dataset, stat, phasing, threads), and for
# each tool four columns (total, scan, allocated GB, peak RSS GB).
side_by_side <- function(s, rows_filter, tools = TOOL_ORDER) {
  d <- s[rows_filter(s), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  tools <- intersect(tools, unique(d$tool))
  keys <- unique(d[, c("dataset", "stat", "phasing", "threads")])
  keys <- keys[order(keys$stat, keys$dataset, keys$phasing, keys$threads), , drop = FALSE]
  out <- keys
  names(out) <- c("dataset", "stat", "phasing", "threads")
  for (tool in tools) {
    vals <- t(vapply(seq_len(nrow(keys)), function(i) {
      r <- d[d$tool == tool & d$dataset == keys$dataset[i] & d$stat == keys$stat[i] &
        d$phasing == keys$phasing[i] & d$threads == keys$threads[i], , drop = FALSE]
      cell_strings(if (nrow(r)) r[1, ] else NULL)
    }, character(4)))
    lab <- tool_label(tool, d$version[d$tool == tool][1])
    out[[paste(lab, "total")]] <- vals[, "total"]
    out[[paste(lab, "scan")]] <- vals[, "scan"]
    out[[paste(lab, "allocated GB")]] <- vals[, "alloc"]
    out[[paste(lab, "peak RSS GB")]] <- vals[, "rss"]
  }
  out
}

notes <- c(TIME_NOTE, MEM_NOTE)

# ------------------------------------------------------- Table 1: datasets
if (!is.null(sites)) {
  t1 <- sites[, c("dataset", "n_indiv", "n_hap", "n_sites", "n_sites_maf")]
  names(t1) <- c("dataset", "individuals", "haplotypes", "sites",
    "sites MAF >= 0.05")
  write_table(t1, "table1_datasets",
    "Table 1: datasets (cf. Rahman et al. 2025, Table 1)")
}

timing_rows <- if (!is.null(timings)) timings[timings$role == "timing", , drop = FALSE] else NULL
prep <- if (!is.null(timing_rows)) timing_rows[timing_rows$stat %in% c("build", "prepare"), , drop = FALSE] else NULL
s <- summarise_runs(timing_rows[!timing_rows$stat %in% c("build", "prepare"), , drop = FALSE])

if (!is.null(s) && nrow(s)) {
  utils::write.csv(s, file.path(tab_dir, "runs_summary.csv"), row.names = FALSE)
  is_sim <- function(x) grepl("^sim_", x)
  is_scale <- function(x) grepl("^scale_", x)
  is_small <- function(x) x %in% SMALL

  # ------------------------------------------- the all-tools comparison
  ta <- side_by_side(s, function(d) is_small(d$dataset))
  if (!is.null(ta)) {
    write_table(ta, "table_alltools",
      "All tools on the small datasets (the all-tools comparison)", notes)
  }
  # the same, as fold differences: total time of each tool over gensel's
  # (both read the same VCF) in the same cell
  sm <- s[is_small(s$dataset), , drop = FALSE]
  if (nrow(sm) && any(sm$tool == "gensel")) {
    keys <- unique(sm[, c("dataset", "stat", "phasing", "threads")])
    keys <- keys[order(keys$dataset, keys$stat, keys$phasing, keys$threads), , drop = FALSE]
    fold <- keys
    ref <- vapply(seq_len(nrow(keys)), function(i) {
      r <- sm[sm$tool == "gensel" & sm$status == "ok" &
        sm$dataset == keys$dataset[i] & sm$stat == keys$stat[i] &
        sm$phasing == keys$phasing[i] & sm$threads == keys$threads[i], , drop = FALSE]
      if (nrow(r)) r$total_min[1] else NA_real_
    }, numeric(1))
    fold$`gensel total` <- fmt_time(ref)
    for (tool in setdiff(intersect(TOOL_ORDER, unique(sm$tool)), "gensel")) {
      fold[[tool_label(tool)]] <- vapply(seq_len(nrow(keys)), function(i) {
        r <- sm[sm$tool == tool & sm$dataset == keys$dataset[i] &
          sm$stat == keys$stat[i] & sm$phasing == keys$phasing[i] &
          sm$threads == keys$threads[i], , drop = FALSE]
        if (!nrow(r)) return("-")
        if (r$status[1] == "timeout") return(sprintf("> %.0f", TIME_LIMIT_SLOW / ref[i]))
        if (r$status[1] != "ok") return("x")
        if (!is.finite(ref[i]) || ref[i] <= 0) return("-")
        v <- r$total_min[1] / ref[i]
        if (v >= 100) sprintf("%.0f", v) else sprintf("%.3g", v)
      }, character(1))
    }
    write_table(fold, "table_alltools_fold",
      "All tools on the small datasets: total time relative to gensel's",
      paste0("Each tool's total time divided by gensel's in the same cell ",
        "(both read the same VCF file); > n: stopped at the time cap. ",
        "tidygensel's total includes starting R and loading its packages ",
        "(about a second), which dominates on the smallest data; its scan ",
        "time is in table_alltools. ", TIME_NOTE))
  }

  t2 <- side_by_side(s, function(d) d$stat == "ihs" & d$phasing == "phased" &
    !is_scale(d$dataset) & !is_small(d$dataset))
  if (!is.null(t2)) write_table(t2, "table2_ihs", "Table 2: phased iHS (cf. Table 2)", notes)

  t4 <- side_by_side(s, function(d) d$stat == "ihs" & !is_scale(d$dataset) &
    !is_small(d$dataset) & d$dataset %in% unique(d$dataset[d$phasing == "unphased"]))
  if (!is.null(t4)) write_table(t4, "table4_phasing", "Table 4: phased and unphased iHS (cf. Table 4)", notes)

  t5 <- side_by_side(s, function(d) d$stat %in% c("xpehh", "xpnsl") & !is_small(d$dataset))
  if (!is.null(t5)) write_table(t5, "table5_xp", "Table 5: cross population statistics (cf. Table 5)", notes)

  tS1 <- side_by_side(s, function(d) d$stat %in% c("nsl", "ihh12") & !is_small(d$dataset))
  if (!is.null(tS1)) write_table(tS1, "tableS1_other", "Table S1: nSL and iHH12 (cf. Table S1; XP-nSL is in Table 5)", notes)

  t6 <- side_by_side(s, function(d) is_scale(d$dataset) & d$stat == "ihs" & d$phasing == "phased")
  if (!is.null(t6)) write_table(t6, "table6_scaling", "Table 6: scaling with the number of haplotypes (cf. Table 6)", notes)

  all_runs <- s[order(s$dataset, s$stat, s$phasing, s$threads,
    match(s$tool, TOOL_ORDER)), ]
  write_table(data.frame(
    dataset = all_runs$dataset, stat = all_runs$stat, phasing = all_runs$phasing,
    threads = all_runs$threads, tool = tool_label(all_runs$tool, all_runs$version),
    status = all_runs$status, `time total` = fmt_time(all_runs$total_min),
    `time scan` = fmt_time(all_runs$scan_min),
    `allocated GB` = fmt_gb(all_runs$anon_kb), `peak RSS GB` = fmt_gb(all_runs$maxrss_kb),
    `loci scored` = all_runs$n_scored, check.names = FALSE
  ), "table_all_runs", "All runs", notes)

  # ------------------------------------------------------------- Figure 3
  sc <- s[is_scale(s$dataset) & s$stat == "ihs" & s$phasing == "phased" & s$status == "ok", ]
  if (nrow(sc) && requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    sc$haplotypes <- as.numeric(sub("k$", "", sub("^scale_", "", sc$dataset))) * 1000
    sc$tool_label <- tool_label(sc$tool, sc$version)
    long <- rbind(
      data.frame(haplotypes = sc$haplotypes, tool = sc$tool_label,
        threads = sc$threads, quantity = "time (minutes)", value = sc$total_min / 60),
      data.frame(haplotypes = sc$haplotypes, tool = sc$tool_label,
        threads = sc$threads, quantity = "allocated memory (GB)",
        value = sc$anon_kb / 1048576)
    )
    p <- ggplot(long, aes(haplotypes, value, colour = tool, linetype = factor(threads))) +
      geom_line() + geom_point() + scale_x_log10() +
      facet_wrap(~quantity, scales = "free_y") +
      labs(x = "number of haplotypes", y = NULL, linetype = "threads",
        title = "Scaling with the number of haplotypes (cf. Figure 3)") +
      theme_bw()
    ggsave(file.path(fig_dir, "figure3_scaling.png"), p, width = 9, height = 4, dpi = 150)
    message("wrote ", file.path(fig_dir, "figure3_scaling.png"))
  }

  # ------------------------------------- the all-tools comparison, as a figure
  if (nrow(sm) && requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    d <- sm[sm$status %in% c("ok", "timeout"), , drop = FALSE]
    if (nrow(d)) {
      d$time <- ifelse(d$status == "timeout", TIME_LIMIT_SLOW, d$total_min)
      d$tool_label <- factor(tool_label(d$tool),
        levels = rev(tool_label(intersect(TOOL_ORDER, unique(d$tool)))))
      d$cell <- paste(d$stat, d$phasing)
      p <- ggplot(d, aes(time, tool_label, colour = factor(threads),
        shape = status == "timeout")) +
        geom_point(size = 2.5) + scale_x_log10() +
        scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4),
          labels = c("finished", "stopped at the cap"), name = NULL) +
        facet_wrap(~cell) +
        labs(x = "total time (s, log scale)", y = NULL, colour = "threads",
          title = "All tools on the small datasets") +
        theme_bw()
      ggsave(file.path(fig_dir, "figure_alltools.png"), p, width = 9, height = 5, dpi = 150)
      message("wrote ", file.path(fig_dir, "figure_alltools.png"))
    }
  }

  # ------------------------------------------------- Figure 5: time vs memory
  real <- unique(s$dataset[!is_sim(s$dataset) & !is_scale(s$dataset) &
    !is_small(s$dataset)])
  if (length(real) && requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    d <- s[s$dataset == real[1] & s$phasing == "phased" & s$status == "ok" &
      s$threads == max(s$threads), , drop = FALSE]
    if (nrow(d)) {
      d$tool_label <- tool_label(d$tool, d$version)
      p <- ggplot(d, aes(anon_kb / 1048576, total_min / 60, colour = tool_label,
        shape = stat)) +
        geom_point(size = 3) +
        labs(x = "allocated memory (GB)", y = "time (minutes)", colour = "tool",
          title = paste0("Time and memory on ", real[1], ", ", max(d$threads),
            " threads (cf. Figure 5)")) +
        theme_bw()
      ggsave(file.path(fig_dir, "figure5_tradeoff.png"), p, width = 6, height = 4, dpi = 150)
      message("wrote ", file.path(fig_dir, "figure5_tradeoff.png"))
    }
  }
}

# ------------------------------------------------------ one-off preparation
if (!is.null(prep) && nrow(prep)) {
  for (v in c("wall_s", "anon_kb", "maxrss_kb")) prep[[v]] <- suppressWarnings(as.numeric(prep[[v]]))
  write_table(data.frame(
    dataset = prep$dataset,
    step = ifelse(prep$tool == "tidygensel", "tidygensel: build the gen_tibble",
      paste0(prep$tool, ": prepare the input")),
    status = prep$status, time = fmt_time(prep$wall_s),
    `allocated GB` = fmt_gb(prep$anon_kb), `peak RSS GB` = fmt_gb(prep$maxrss_kb),
    check.names = FALSE
  ), "table_preparation", "One-off preparation of the inputs (once per dataset)",
  c(paste0("Done once per dataset and reused by every run of that tool: ",
    "selscan and rehh have no such step, since they read the VCF on every ",
    "run (in their total time)."), MEM_NOTE))
}

# ------------------------------------------- Table 7: tidygensel vs selscan
if (!is.null(accuracy)) {
  acc <- accuracy[order(accuracy$ref, accuracy$dataset, accuracy$stat,
    accuracy$phasing, -as.integer(accuracy$trunc_ok)), ]
  write_table(data.frame(
    reference = tool_label(acc$ref), dataset = acc$dataset, stat = acc$stat,
    phasing = acc$phasing, `--trunc-ok` = ifelse(acc$trunc_ok == "1", "yes", "no"),
    `loci selscan` = acc$n_selscan, `loci tidygensel` = acc$n_tidygensel,
    `identical (%)` = sprintf("%.2f", 100 * acc$frac_identical),
    `Pearson r` = sprintf("%.5f", acc$cor), `Spearman rho` = sprintf("%.5f", acc$cor_spearman),
    verdict = acc$verdict, check.names = FALSE, stringsAsFactors = FALSE
  ), "table7_accuracy",
  "Agreement between tidygensel and selscan, with and without --trunc-ok",
  "identical = equal to the 6 significant digits selscan prints, for both integrals and the score.")
}

# ------------------------------------------ gensel against tidygensel
if (!is.null(acc_gensel) && nrow(acc_gensel)) {
  ag <- acc_gensel[order(acc_gensel$dataset, acc_gensel$stat,
    acc_gensel$phasing, as.integer(acc_gensel$threads)), ]
  write_table(data.frame(
    dataset = ag$dataset, stat = ag$stat, phasing = ag$phasing,
    threads = ag$threads, `loci gensel` = ag$n_gensel,
    `loci tidygensel` = ag$n_tidygensel, `values differing` = ag$n_values_differ,
    `max relative difference` = sprintf("%.2g", ag$max_rel), verdict = ag$verdict,
    check.names = FALSE, stringsAsFactors = FALSE
  ), "table7_gensel", "Agreement between gensel and tidygensel",
  paste0("gensel's outputs (its timing runs, one per thread count) against ",
    "tidygensel's on the same cell: the scored loci, and every value column ",
    "(frequencies, integrals, scores, standardised scores) to a relative ",
    "difference of 1e-8 (gensel prints 10 significant digits)."))
}

# ---------------------------------------- Table 7: all tools, lower triangle
if (!is.null(crosstool) && nrow(crosstool)) {
  out <- list()
  for (key in unique(paste(crosstool$dataset, crosstool$stat, crosstool$phasing,
    crosstool$measure, sep = "\r"))) {
    k <- strsplit(key, "\r")[[1]]
    d <- crosstool[crosstool$dataset == k[1] & crosstool$stat == k[2] &
      crosstool$phasing == k[3] & crosstool$measure == k[4], , drop = FALSE]
    if (!any(is.finite(d$pearson))) next
    tools <- intersect(TOOL_ORDER, unique(c(d$tool_a, d$tool_b)))
    m <- matrix("", length(tools), length(tools), dimnames = list(tools, tools))
    for (i in seq_len(nrow(d))) {
      a <- match(d$tool_a[i], tools)
      b <- match(d$tool_b[i], tools)
      v <- if (is.finite(d$pearson[i])) sprintf("%.4f", d$pearson[i]) else "-"
      m[max(a, b), min(a, b)] <- v
    }
    m <- m[-1, -length(tools), drop = FALSE]
    df <- data.frame(dataset = k[1], stat = k[2], phasing = k[3], measure = k[4],
      tool = tool_label(rownames(m)), m, check.names = FALSE, stringsAsFactors = FALSE)
    names(df)[-(1:5)] <- tool_label(colnames(m))
    out[[length(out) + 1]] <- df
  }
  if (length(out)) {
    all_cols <- unique(unlist(lapply(out, names)))
    out <- lapply(out, function(df) {
      for (cc in setdiff(all_cols, names(df))) df[[cc]] <- ""
      df[, all_cols]
    })
    write_table(do.call(rbind, out), "table7_crosstool",
      "Pearson correlation of iHS and XP-EHH between the tools (lower triangle; cf. Table 7)",
      paste0("Scores on a common scale (log10 of ALT over REF for iHS, of ",
        "population a over b for XP-EHH). unstandardised: the raw scores; ",
        "standardised_common: every tool standardised the same way (100 bins of ",
        "ALT frequency for iHS, genome-wide for XP-EHH); standardised_native: ",
        "each tool's own standardisation, where it has one. Common loci only; ",
        "spearman correlations and loci counts in accuracy_crosstool.tsv."))
  }
}

message("tables in ", tab_dir)
