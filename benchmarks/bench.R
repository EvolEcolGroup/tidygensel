# Time the scans of tidygensel on a benchmark dataset (see make_data.R).
#
# Usage:
#   Rscript benchmarks/bench.R <dataset.gt> [scans=all] [cores=1,4] [reps=3]
#     [out.csv]
#
# scans: comma separated, from ihs, nsl, xpehh, xpnsl, ihh12 (phased), and
#   ihs_u, nsl_u, xpehh_u, xpnsl_u (unphased statistics on the same data);
#   ihs2, nsl2, ihh12_2 (and ihs2_u, nsl2_u) run on both populations
#   (grouped) instead of population "a" alone. "all" = the 9 scans on
#   population a / a vs b.
#
# The package is loaded from:
# - the library in the environment variable TG_LIB (an installed build), or
# - the source checkout in TG_SRC, loaded with
#   pkgload::load_all(TG_SRC, compile = FALSE): it must have been compiled
#   with pkgbuild::compile_dll(TG_SRC, debug = FALSE) first (never time a
#   plain load_all(), which compiles at -O0).
#
# For each scan and number of cores, the scan runs once as a warm up (if
# reps > 1), then `reps` times; the table reports the minimum and median of
# the total time,
# and of the time spent in the C++ scan (ehh_scan_cpp) and in the genotype
# counts (genotype_counts_cpp), the rest being R code.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: bench.R <dataset.gt> [scans] [cores] [reps] [out.csv]")
gt_file <- args[1]
scans <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else "all"
if (identical(scans, "all")) {
  scans <- c("ihs", "nsl", "xpehh", "xpnsl", "ihh12", "ihs_u", "nsl_u",
    "xpehh_u", "xpnsl_u")
}
cores <- if (length(args) >= 3) as.integer(strsplit(args[3], ",")[[1]]) else c(1L, 4L)
reps <- if (length(args) >= 4) as.integer(args[4]) else 3L
out_csv <- if (length(args) >= 5) args[5] else NA

tg_lib <- Sys.getenv("TG_LIB")
tg_src <- Sys.getenv("TG_SRC")
if (nzchar(tg_src)) {
  pkgload::load_all(tg_src, compile = FALSE, quiet = TRUE)
  version <- paste("src:", tg_src)
} else if (nzchar(tg_lib)) {
  library(tidygensel, lib.loc = tg_lib)
  version <- paste("lib:", tg_lib)
} else {
  library(tidygensel)
  version <- "default library"
}

# accumulate the time spent in the C++ functions
ns <- asNamespace("tidygensel")
timers <- new.env()
wrap_timer <- function(fun_name) {
  orig <- get(fun_name, envir = ns)
  timers[[fun_name]] <- 0
  wrapper <- function(...) {
    t0 <- proc.time()[["elapsed"]]
    on.exit(timers[[fun_name]] <- timers[[fun_name]] +
      proc.time()[["elapsed"]] - t0)
    orig(...)
  }
  unlockBinding(fun_name, ns)
  assign(fun_name, wrapper, envir = ns)
  lockBinding(fun_name, ns)
}
wrap_timer("ehh_scan_cpp")

x <- tidypopgen::gt_load(gt_file)
x_grouped <- dplyr::group_by(x, population)
x_a <- dplyr::filter(x, population == "a")
n_loci <- nrow(tidypopgen::show_loci(x))

run_scan <- function(scan, n_cores) {
  phased <- !grepl("_u$", scan)
  base <- sub("_u$", "", scan)
  switch(base,
    ihs = loci_ihs(x_a, phased = phased, n_cores = n_cores),
    nsl = loci_nsl(x_a, phased = phased, n_cores = n_cores),
    ihs2 = loci_ihs(x_grouped, phased = phased, n_cores = n_cores),
    nsl2 = loci_nsl(x_grouped, phased = phased, n_cores = n_cores),
    ihh12 = loci_ihh12(x_a, n_cores = n_cores),
    ihh12_2 = loci_ihh12(x_grouped, n_cores = n_cores),
    xpehh = loci_xpehh(x_grouped, "a", "b", phased = phased,
      n_cores = n_cores),
    xpnsl = loci_xpnsl(x_grouped, "a", "b", phased = phased,
      n_cores = n_cores),
    stop("unknown scan ", scan)
  )
}

load_avg <- function() {
  as.numeric(strsplit(readLines("/proc/loadavg"), " ")[[1]][1])
}

cat("tidygensel from", version, "\n")
cat("dataset", gt_file, ":", nrow(x), "individuals,", n_loci, "loci;",
  "population a:", nrow(x_a), "individuals\n")
rows <- list()
for (scan in scans) {
  for (nc in cores) {
    if (reps > 1) invisible(run_scan(scan, nc)) # warm up
    tt <- matrix(NA_real_, reps, 2)
    la <- load_avg()
    for (i in seq_len(reps)) {
      timers$ehh_scan_cpp <- 0
      gc(verbose = FALSE)
      t0 <- proc.time()[["elapsed"]]
      res <- run_scan(scan, nc)
      tt[i, ] <- c(proc.time()[["elapsed"]] - t0, timers$ehh_scan_cpp)
    }
    n_ok <- sum(res$status == "ok")
    row <- data.frame(
      dataset = basename(gt_file), scan = scan, cores = nc, reps = reps,
      total_min = min(tt[, 1]), total_med = stats::median(tt[, 1]),
      kernel_min = min(tt[, 2]), kernel_med = stats::median(tt[, 2]),
      r_other_min = min(tt[, 1] - tt[, 2]),
      n_ok = n_ok, load = la
    )
    print(row, row.names = FALSE, digits = 4)
    rows[[length(rows) + 1]] <- row
  }
}
tab <- do.call(rbind, rows)
if (!is.na(out_csv)) {
  utils::write.csv(tab, out_csv, row.names = FALSE)
}
