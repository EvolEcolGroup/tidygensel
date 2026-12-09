# one user-level call: gt_load() then one loci_*() call, timed separately
# Usage: Rscript whole.R <dataset.gt> <scan> <n_cores> [out.rds]
args <- commandArgs(trailingOnly = TRUE)
scan <- args[2]
n_cores <- as.integer(args[3])
library(tidygensel, lib.loc = Sys.getenv("TG_LIB"))
t0 <- proc.time()[["elapsed"]]
x <- tidypopgen::gt_load(args[1])
t_load <- proc.time()[["elapsed"]] - t0
if (grepl("^xp", scan)) x <- dplyr::group_by(x, population)
phased <- !grepl("_u$", scan)
t0 <- proc.time()[["elapsed"]]
g0 <- gc.time()[3]
r <- switch(sub("_u$", "", scan),
  ihs = loci_ihs(x, phased = phased, n_cores = n_cores),
  nsl = loci_nsl(x, phased = phased, n_cores = n_cores),
  ihh12 = loci_ihh12(x, n_cores = n_cores),
  xpehh = loci_xpehh(x, Sys.getenv("XP_A", "a"), Sys.getenv("XP_B", "b"), phased = phased, n_cores = n_cores),
  xpnsl = loci_xpnsl(x, Sys.getenv("XP_A", "a"), Sys.getenv("XP_B", "b"), phased = phased, n_cores = n_cores)
)
t_scan <- proc.time()[["elapsed"]] - t0
cat(sprintf("%s %s cores=%d load=%.3f scan=%.3f gc=%.3f ok=%d\n",
  basename(args[1]), scan, n_cores, t_load, t_scan, gc.time()[3] - g0,
  sum(r$status == "ok")))
if (length(args) >= 4) saveRDS(r, args[4])
