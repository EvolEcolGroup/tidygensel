# 08 - Turn $RES_DIR/timings.tsv, accuracy.tsv and sites.tsv into the tables
# and figures of the paper, mirroring Tables 1-7 and Figure 3 of Rahman,
# Smith & Szpiech (2025).
#
# Usage: Rscript 08_tables.R [results dir]
#
# Writes, into <results>/tables and <results>/figures:
#   table1_datasets.{md,csv}     datasets: individuals, haplotypes, sites,
#                                sites with MAF >= 0.05 (paper Table 1)
#   table2_ihs.{md,csv}          time and memory for phased iHS, per dataset
#                                and thread count (paper Table 2)
#   table4_phasing.{md,csv}      phased vs unphased, one dataset (Table 4)
#   table5_xp.{md,csv}           XP-EHH / XP-nSL (Table 5)
#   tableS1_other.{md,csv}       iHH12, nSL, XP-nSL (Table S1)
#   table6_scaling.{md,csv}      sample size scaling (Table 6)
#   table7_accuracy.{md,csv}     agreement with selscan (Table 7)
#   figure3_scaling.png          time and memory against haplotypes (Figure 3)
#   figure5_tradeoff.png         time against memory on one dataset (Figure 5)
#
# Timing convention. Every run is repeated REPS times; the first repeat warms
# the page cache and is excluded whenever there are at least two more. The
# tables report the minimum (the usual choice for a benchmark: it is the run
# least disturbed by the rest of the machine) and the median. Two times are
# given for each tool:
#   total  the whole process, as `/usr/bin/time -v` measured it
#   scan   the statistic itself, without reading the input: selscan's
#          "Program took" minus its "Input file loaded in", and tidygensel's
#          scan without `gt_load()`
# selscan re-reads and re-parses its VCF on every run, while tidygensel reads
# a gen_tibble built once (its build time is in the table as the statistic
# "build"). Reporting both makes the comparison fair whichever way the reader
# wants to count the I/O.
#
# Memory. `maxrss` is the peak resident set size of `/usr/bin/time -v`.
# tidygensel reads the genotypes from a memory mapped file, so its maxrss
# includes evictable page cache; `anon` is the part that is really needed.
# Both columns are given.

args <- commandArgs(trailingOnly = TRUE)
bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
cfg <- local({
  out <- system2("bash", shQuote(file.path(bench_dir, "lib", "dump_config.sh")),
    stdout = TRUE)
  setNames(as.list(sub("^[^=]*=", "", out)), sub("=.*$", "", out))
})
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
# 02_filter.sh and 04_simulate.py both record the Table 1 counts there
sites <- read_if(file.path(cfg$FILT_DIR, "sites.tsv"))
if (is.null(sites)) sites <- read_if(file.path(res_dir, "sites.tsv"))

# ------------------------------------------------------------------ helpers
fmt_time <- function(s) {
  ifelse(is.na(s), "-", {
    s <- as.numeric(s)
    h <- floor(s / 3600)
    m <- floor((s - 3600 * h) / 60)
    sec <- s - 3600 * h - 60 * m
    ifelse(h > 0, sprintf("%d:%02d", h, m),
      ifelse(m > 0, sprintf("0:%02d", m), sprintf("%.1fs", sec)))
  })
}
fmt_gb <- function(kb) ifelse(is.na(kb), "-", sprintf("%.2f", as.numeric(kb) / 1048576))

write_table <- function(df, name, caption) {
  utils::write.csv(df, file.path(tab_dir, paste0(name, ".csv")), row.names = FALSE)
  md <- c(paste0("### ", caption), "",
    paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")), "")
  writeLines(md, file.path(tab_dir, paste0(name, ".md")))
  cat(paste(md, collapse = "\n"), "\n")
  invisible(df)
}

# The repeats of one run, as a single row: min/median of the total and of the
# scan itself, and the peak memory.
summarise_runs <- function(d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  d$wall_s <- suppressWarnings(as.numeric(d$wall_s))
  d$inner_s <- suppressWarnings(as.numeric(d$inner_s))
  d$load_s <- suppressWarnings(as.numeric(d$load_s))
  d$maxrss_kb <- suppressWarnings(as.numeric(d$maxrss_kb))
  d$anon_kb <- suppressWarnings(as.numeric(d$anon_kb))
  key <- with(d, paste(tool, dataset, stat, phasing, threads, map, sep = "\r"))
  do.call(rbind, lapply(split(d, key), function(g) {
    g <- g[order(as.integer(g$rep)), , drop = FALSE]
    use <- if (nrow(g) >= 3) g[-1, , drop = FALSE] else g # drop the warm-up
    # selscan's "scan only" is its total minus the time it spent parsing;
    # tidygensel's inner_s is already the scan alone
    scan_s <- if (g$tool[1] == "selscan") use$inner_s - use$load_s else use$inner_s
    data.frame(
      tool = g$tool[1], version = g$version[1], dataset = g$dataset[1],
      stat = g$stat[1], phasing = g$phasing[1],
      threads = as.integer(g$threads[1]), map = g$map[1], n_rep = nrow(use),
      total_min = min(use$wall_s, na.rm = TRUE),
      total_med = stats::median(use$wall_s, na.rm = TRUE),
      scan_min = suppressWarnings(min(scan_s, na.rm = TRUE)),
      scan_med = suppressWarnings(stats::median(scan_s, na.rm = TRUE)),
      load_med = suppressWarnings(stats::median(use$load_s, na.rm = TRUE)),
      maxrss_kb = max(use$maxrss_kb, na.rm = TRUE),
      anon_kb = suppressWarnings(max(use$anon_kb, na.rm = TRUE)),
      n_scored = suppressWarnings(max(as.numeric(use$n_scored), na.rm = TRUE)),
      stringsAsFactors = FALSE
    )
  }))
}

s <- summarise_runs(timings)
if (!is.null(s)) {
  s[!is.finite(s$scan_min), c("scan_min", "scan_med")] <- NA
  utils::write.csv(s, file.path(tab_dir, "runs_summary.csv"), row.names = FALSE)
}

# One block of the comparison tables: the tools side by side.
side_by_side <- function(s, datasets, stat, phasing = "phased") {
  d <- s[s$stat == stat & s$phasing == phasing & s$dataset %in% datasets, ,
    drop = FALSE]
  if (!nrow(d)) return(NULL)
  d <- d[order(d$threads, d$dataset, d$tool), ]
  data.frame(
    threads = d$threads, dataset = d$dataset, tool = d$tool,
    `time total` = fmt_time(d$total_min),
    `time scan` = fmt_time(d$scan_min),
    `memory GB` = fmt_gb(d$maxrss_kb),
    `anon GB` = fmt_gb(d$anon_kb),
    `loci scored` = d$n_scored,
    check.names = FALSE, stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------- Table 1: datasets
if (!is.null(sites)) {
  t1 <- sites[, c("dataset", "n_indiv", "n_hap", "n_sites", "n_sites_maf")]
  names(t1) <- c("dataset", "individuals", "haplotypes", "sites",
    "sites MAF >= 0.05")
  write_table(t1, "table1_datasets",
    "Table 1: datasets (cf. Rahman et al. 2025, Table 1)")
}

# --------------------------------------------------------- Table 2: phased iHS
if (!is.null(s)) {
  real <- unique(s$dataset[!grepl("^(scale_|sim_)", s$dataset)])
  sim <- unique(s$dataset[grepl("^sim_", s$dataset)])
  t2 <- side_by_side(s, c(real, sim), "ihs", "phased")
  if (!is.null(t2)) {
    write_table(t2, "table2_ihs",
      "Table 2: phased iHS, time and memory (cf. Table 2)")
  }

  # ------------------------------------------ Table 4: phased vs unphased
  t4 <- s[s$stat == "ihs", , drop = FALSE]
  if (nrow(t4)) {
    t4 <- t4[order(t4$dataset, t4$threads, t4$phasing, t4$tool), ]
    write_table(data.frame(
      dataset = t4$dataset, threads = t4$threads, phasing = t4$phasing,
      tool = t4$tool, time = fmt_time(t4$total_min),
      `memory GB` = fmt_gb(t4$maxrss_kb), check.names = FALSE
    ), "table4_phasing", "Table 4: phased and unphased iHS (cf. Table 4)")
  }

  # ----------------------------------------------------- Table 5: XP statistics
  t5 <- s[s$stat %in% c("xpehh", "xpnsl"), , drop = FALSE]
  if (nrow(t5)) {
    t5 <- t5[order(t5$dataset, t5$stat, t5$phasing, t5$threads, t5$tool), ]
    write_table(data.frame(
      dataset = t5$dataset, stat = t5$stat, phasing = t5$phasing,
      threads = t5$threads, tool = t5$tool, time = fmt_time(t5$total_min),
      `memory GB` = fmt_gb(t5$maxrss_kb), check.names = FALSE
    ), "table5_xp", "Table 5: cross population statistics (cf. Table 5)")
  }

  # --------------------------------------------- Table S1: the other statistics
  tS1 <- s[s$stat %in% c("nsl", "ihh12", "xpnsl"), , drop = FALSE]
  if (nrow(tS1)) {
    tS1 <- tS1[order(tS1$stat, tS1$dataset, tS1$threads, tS1$tool), ]
    write_table(data.frame(
      stat = tS1$stat, dataset = tS1$dataset, phasing = tS1$phasing,
      threads = tS1$threads, tool = tS1$tool, time = fmt_time(tS1$total_min),
      `memory GB` = fmt_gb(tS1$maxrss_kb), check.names = FALSE
    ), "tableS1_other", "Table S1: nSL, iHH12 and XP-nSL (cf. Table S1)")
  }

  # ---------------------------------------------------- Table 6: sample scaling
  sc <- s[grepl("^scale_", s$dataset) & s$stat == "ihs" &
    s$phasing == "phased", , drop = FALSE]
  if (nrow(sc)) {
    sc$haplotypes <- as.numeric(sub("k$", "", sub("^scale_", "", sc$dataset))) * 1000
    sc <- sc[order(sc$haplotypes, sc$threads, sc$tool), ]
    write_table(data.frame(
      haplotypes = sc$haplotypes, threads = sc$threads, tool = sc$tool,
      `time (min)` = sprintf("%.1f", sc$total_min / 60),
      `memory GB` = fmt_gb(sc$maxrss_kb), check.names = FALSE
    ), "table6_scaling", "Table 6: scaling with the number of haplotypes")

    # ------------------------------------------------------------- Figure 3
    if (requireNamespace("ggplot2", quietly = TRUE)) {
      library(ggplot2)
      long <- rbind(
        data.frame(haplotypes = sc$haplotypes, tool = sc$tool,
          threads = sc$threads, quantity = "time (minutes)",
          value = sc$total_min / 60),
        data.frame(haplotypes = sc$haplotypes, tool = sc$tool,
          threads = sc$threads, quantity = "memory (GB)",
          value = sc$maxrss_kb / 1048576)
      )
      p <- ggplot(long, aes(haplotypes, value, colour = tool,
        linetype = factor(threads))) +
        geom_line() + geom_point() +
        scale_x_log10() +
        facet_wrap(~quantity, scales = "free_y") +
        labs(x = "number of haplotypes", y = NULL, linetype = "threads",
          title = "Scaling with the number of haplotypes (cf. Figure 3)") +
        theme_bw()
      ggsave(file.path(fig_dir, "figure3_scaling.png"), p, width = 9,
        height = 4, dpi = 150)
      message("wrote ", file.path(fig_dir, "figure3_scaling.png"))
    } else {
      message("ggplot2 is not installed: no figures")
    }
  }

  # ------------------------------------------------- Figure 5: time vs memory
  if (requireNamespace("ggplot2", quietly = TRUE) && length(real)) {
    library(ggplot2)
    d <- s[s$dataset == real[1] & s$phasing == "phased", , drop = FALSE]
    if (nrow(d)) {
      p <- ggplot(d, aes(maxrss_kb / 1048576, total_min / 60, colour = tool,
        shape = stat)) +
        geom_point(size = 3) +
        labs(x = "peak memory (GB)", y = "time (minutes)",
          title = paste0("Time and memory on ", real[1], " (cf. Figure 5)")) +
        theme_bw()
      ggsave(file.path(fig_dir, "figure5_tradeoff.png"), p, width = 6,
        height = 4, dpi = 150)
      message("wrote ", file.path(fig_dir, "figure5_tradeoff.png"))
    }
  }
}

# ------------------------------------------------------- Table 7: accuracy
if (!is.null(accuracy)) {
  # the comparison is run for every thread count (the results do not depend on
  # it); one row per dataset, statistic and phasing is enough here
  accuracy <- accuracy[!duplicated(accuracy[, c("dataset", "stat", "phasing")]), ]
  t7 <- data.frame(
    dataset = accuracy$dataset, stat = accuracy$stat,
    phasing = accuracy$phasing,
    `loci selscan` = accuracy$n_selscan,
    `loci tidygensel` = accuracy$n_tidygensel,
    `identical (%)` = sprintf("%.2f", 100 * accuracy$frac_identical),
    `Pearson r` = sprintf("%.5f", accuracy$cor),
    `Spearman rho` = sprintf("%.5f", accuracy$cor_spearman),
    verdict = accuracy$verdict,
    check.names = FALSE, stringsAsFactors = FALSE
  )
  write_table(t7, "table7_accuracy",
    paste0("Table 7: agreement between tidygensel and selscan v3.0.1 ",
      "(identical = equal to the 6 digits selscan prints)"))
}

message("tables in ", tab_dir)
