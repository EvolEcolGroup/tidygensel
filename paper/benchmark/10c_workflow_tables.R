# 10c - Tables of the workflows timed by 10_workflows.sh.
#
# Usage: Rscript 10c_workflow_tables.R [timings.tsv] [output dir]
#   (default: $RES_DIR/workflows/timings.tsv and $RES_DIR/workflows/tables)
#
# For each workflow (pop_<dataset>, xp_<dataset>), tool and repeat, the steps
# are added up:
#   prep      the one-off preparation of the input: selscan's VCF per group
#             (bcftools +split), tidygensel's import into a gen_tibble
#   analysis  every other step: the runs of the statistics, with selscan's
#             norm of each output
#   total     prep + analysis: the whole workflow from the VCF
#   scan      the scans alone, without reading the input (selscan: 'Program
#             took' minus 'Input file loaded in'; gensel: the scans it
#             reports; tidygensel: the calls after loading the gen_tibble)
# and each is reported as its minimum over the repeats (the first dropped as
# a warm-up when there are three or more, as in 08_tables.R). `loci` is the
# number of scored loci over all groups or pairs, in the first repeat: the
# three tools should agree (phased data). Times are in seconds in the .csv.

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_config()
wf_res <- if (nzchar(Sys.getenv("WF_RES"))) {
  Sys.getenv("WF_RES")
} else {
  file.path(cfg$RES_DIR, "workflows")
}
tm_file <- if (length(args) >= 1) args[1] else file.path(wf_res, "timings.tsv")
tab_dir <- if (length(args) >= 2) {
  args[2]
} else {
  file.path(dirname(tm_file), "tables")
}
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

tm <- utils::read.delim(tm_file, stringsAsFactors = FALSE)
tm <- tm[tm$role == "workflow", , drop = FALSE]
num_cols <- c("wall_s", "load_s", "inner_s", "n_scored", "maxrss_kb", "anon_kb")
for (v in num_cols) {
  tm[[v]] <- suppressWarnings(as.numeric(tm[[v]]))
}
tm$workflow <- sub("\\..*$", "", tm$dataset) # pop_chr19, xp_chr19
tm$prep <- tm$stat %in% c("split", "build")
tm$norm <- startsWith(tm$stat, "norm_")
tm$scan_run <- !tm$prep & !tm$norm
# the scan alone, as in 08_tables.R
tm$scan_s <- ifelse(!tm$scan_run, 0,
  ifelse(startsWith(tm$tool, "selscan"), tm$inner_s - tm$load_s, tm$inner_s))

# ------------------------------------------------------------ per repeat
key <- paste(tm$workflow, tm$tool, tm$rep, sep = "\r")
per_rep <- do.call(rbind, lapply(split(tm, key), function(g) {
  data.frame(
    workflow = g$workflow[1], tool = g$tool[1], version = g$version[1],
    rep = as.integer(g$rep[1]),
    ok = all(g$status == "ok"),
    runs = sum(g$scan_run),
    prep_s = sum(g$wall_s[g$prep]),
    analysis_s = sum(g$wall_s[!g$prep]),
    total_s = sum(g$wall_s),
    scan_s = sum(g$scan_s),
    loci = sum(g$n_scored[g$scan_run]),
    peak_gb = max(g$maxrss_kb, na.rm = TRUE) / 1048576,
    stringsAsFactors = FALSE
  )
}))
utils::write.csv(per_rep, file.path(tab_dir, "workflow_repeats.csv"),
  row.names = FALSE)

# ------------------------------------------------- minimum over the repeats
best <- function(x, rep) {
  keep <- if (length(x) >= 3) rep != min(rep) else rep(TRUE, length(x))
  min(x[keep])
}
key <- paste(per_rep$workflow, per_rep$tool, sep = "\r")
summ <- do.call(rbind, lapply(split(per_rep, key), function(g) {
  data.frame(
    workflow = g$workflow[1], tool = g$tool[1], version = g$version[1],
    repeats = nrow(g), all_ok = all(g$ok), runs = g$runs[1],
    prep_s = best(g$prep_s, g$rep), analysis_s = best(g$analysis_s, g$rep),
    total_s = best(g$total_s, g$rep), scan_s = best(g$scan_s, g$rep),
    loci = g$loci[g$rep == min(g$rep)], peak_gb = max(g$peak_gb),
    stringsAsFactors = FALSE
  )
}))
# speed-ups over selscan v3.1.0 (selscan3), from the whole workflow and from
# the scans alone
ss <- summ[summ$tool == "selscan3", c("workflow", "total_s", "scan_s")]
names(ss)[2:3] <- c("ss_total", "ss_scan")
summ <- merge(summ, ss, by = "workflow", all.x = TRUE)
summ$speedup_total <- summ$ss_total / summ$total_s
summ$speedup_scan <- summ$ss_scan / summ$scan_s
summ$ss_total <- summ$ss_scan <- NULL
tool_order <- c("selscan3", "selscan32", "gensel", "tidygensel")
summ <- summ[order(summ$workflow, match(summ$tool, tool_order)), ]
utils::write.csv(summ, file.path(tab_dir, "workflows.csv"), row.names = FALSE)

# ---------------------------------------------------------------- markdown
fmt_time <- function(s) {
  vapply(s, function(x) {
    if (is.na(x) || !is.finite(x)) return("-")
    if (x >= 3600) return(sprintf("%.1f h", x / 3600))
    if (x >= 60) return(sprintf("%.1f min", x / 60))
    sprintf("%.1f s", x)
  }, character(1))
}
fmt_x <- function(x) ifelse(is.na(x), "-", sprintf("%.1fx", x))
tool_labels <- c(selscan3 = "selscan 3.1", selscan32 = "selscan 3.2")
md <- data.frame(
  workflow = summ$workflow,
  tool = ifelse(
    summ$tool %in% names(tool_labels), tool_labels[summ$tool], summ$tool
  ),
  runs = summ$runs,
  preparation = fmt_time(summ$prep_s),
  analysis = fmt_time(summ$analysis_s),
  total = fmt_time(summ$total_s),
  `speed-up (total)` = fmt_x(summ$speedup_total),
  scans = fmt_time(summ$scan_s),
  `speed-up (scans)` = fmt_x(summ$speedup_scan),
  `scored loci` = format(summ$loci, big.mark = ","),
  `peak memory (GB)` = sprintf("%.2f", summ$peak_gb),
  check.names = FALSE
)
lines <- c(
  "### Workflows from the VCF file",
  "",
  paste0("| ", paste(names(md), collapse = " | "), " |"),
  paste0("|", paste(rep("---", ncol(md)), collapse = "|"), "|"),
  apply(md, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")),
  "",
  paste0(
    "<sub>pop: iHS and nSL in each population; xp: XP-EHH between every ",
    "pair of continental groups (10_workflows.sh). Preparation: selscan's VCF ",
    "per group (bcftools +split), tidygensel's import into a gen_tibble. ",
    "Analysis: every run of a statistic, with selscan's norm of each output. ",
    "Minimum over the repeats; speed-ups are selscan's time divided by the ",
    "tool's.</sub>"
  ),
  ""
)
writeLines(lines, file.path(tab_dir, "workflows.md"))
cat(paste(lines, collapse = "\n"), "\n")
if (any(!summ$all_ok)) {
  warning("some steps did not finish (see the status column of ", tm_file, ")",
    call. = FALSE)
}
