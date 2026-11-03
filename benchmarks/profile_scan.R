# Run one scan (for profiling with perf, or Rprof for the R side).
#
# Usage:
#   Rscript benchmarks/profile_scan.R <dataset.gt> <scan> [n_cores=1] [reps=1]
#     [rprof.out]
#
# <scan> as in bench.R (ihs, nsl, xpehh, xpnsl, ihh12, with _u for
# unphased).
# The package is loaded as in bench.R (TG_LIB or TG_SRC). If rprof.out is
# given, the scans are run under Rprof and a summary is printed.
#
# Example with perf (frame pointers are on in R's default CXXFLAGS; to split
# the time between the functions of the kernel, which are inlined at -O2,
# profile a scratch copy where they are marked __attribute__((noinline))):
#   perf record -g -o perf.data -- Rscript benchmarks/profile_scan.R L.gt xpehh
#   perf report -i perf.data --no-children --percent-limit 1

args <- commandArgs(trailingOnly = TRUE)
gt_file <- args[1]
scan <- args[2]
n_cores <- if (length(args) >= 3) as.integer(args[3]) else 1L
reps <- if (length(args) >= 4) as.integer(args[4]) else 1L
rprof_out <- if (length(args) >= 5) args[5] else NA

tg_lib <- Sys.getenv("TG_LIB")
tg_src <- Sys.getenv("TG_SRC")
if (nzchar(tg_src)) {
  pkgload::load_all(tg_src, compile = FALSE, quiet = TRUE)
} else if (nzchar(tg_lib)) {
  library(tidygensel, lib.loc = tg_lib)
} else {
  library(tidygensel)
}
x <- tidypopgen::gt_load(gt_file)
xg <- dplyr::group_by(x, population)
xa <- dplyr::filter(x, population == "a")
phased <- !grepl("_u$", scan)
f <- switch(sub("_u$", "", scan),
  ihs = function() loci_ihs(xa, phased = phased, n_cores = n_cores),
  nsl = function() loci_nsl(xa, phased = phased, n_cores = n_cores),
  xpehh = function() loci_xpehh(xg, "a", "b", phased = phased, n_cores = n_cores),
  xpnsl = function() loci_xpnsl(xg, "a", "b", phased = phased, n_cores = n_cores),
  ihh12 = function() loci_ihh12(xa, n_cores = n_cores)
)
if (!is.na(rprof_out)) Rprof(rprof_out, interval = 0.002)
for (i in seq_len(reps)) {
  t0 <- proc.time()[["elapsed"]]
  r <- f()
  cat(scan, "run", i, ":", proc.time()[["elapsed"]] - t0, "s\n")
}
if (!is.na(rprof_out)) {
  Rprof(NULL)
  s <- summaryRprof(rprof_out)
  print(head(s$by.total, 25))
}
