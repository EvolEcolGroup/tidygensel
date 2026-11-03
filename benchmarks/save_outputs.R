# Run all the scans, with several parameter sets, on a benchmark dataset and
# save the results, to check that an optimisation does not change them (see
# compare_outputs.R).
#
# Usage:
#   Rscript benchmarks/save_outputs.R <dataset.gt> <out.rds> [n_cores=4]
#     [sets=all]
#
# sets: "all" (default parameters and variants), or "default" (default
#   parameters only, for the largest datasets).
# The package is loaded as in bench.R (TG_LIB or TG_SRC).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: save_outputs.R <dataset.gt> <out.rds> [n_cores] [sets]")
gt_file <- args[1]
out_rds <- args[2]
n_cores <- if (length(args) >= 3) as.integer(args[3]) else 4L
sets <- if (length(args) >= 4) args[4] else "all"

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

calls <- list(
  ihs = quote(loci_ihs(xa, detailed = TRUE)),
  nsl = quote(loci_nsl(xa, detailed = TRUE)),
  xpehh = quote(loci_xpehh(xg, "a", "b")),
  xpnsl = quote(loci_xpnsl(xg, "a", "b")),
  ihh12 = quote(loci_ihh12(xa)),
  ihs_u = quote(loci_ihs(xa, phased = FALSE, detailed = TRUE)),
  nsl_u = quote(loci_nsl(xa, phased = FALSE, detailed = TRUE)),
  xpehh_u = quote(loci_xpehh(xg, "a", "b", phased = FALSE)),
  xpnsl_u = quote(loci_xpnsl(xg, "a", "b", phased = FALSE))
)
if (sets == "all") {
  calls <- c(calls, list(
    ihs_grouped = quote(loci_ihs(xg, detailed = TRUE)),
    nsl_grouped_u = quote(loci_nsl(xg, phased = FALSE, detailed = TRUE)),
    ihs_keep_trunc = quote(loci_ihs(xa,
      keep_low_freq = TRUE,
      trunc_ok = TRUE, detailed = TRUE
    )),
    ihs_alt_noext_pmap = quote(loci_ihs(xa,
      alt = TRUE, max_extend = 0,
      map = "physical", cutoff = 0.1, detailed = TRUE
    )),
    ihs_gaps = quote(loci_ihs(xa,
      gap_scale = 2000, max_gap = 20000,
      max_extend = 2e5, detailed = TRUE
    )),
    nsl_noext_trunc_alt = quote(loci_nsl(xa,
      max_extend = 0, trunc_ok = TRUE,
      alt = TRUE, detailed = TRUE
    )),
    ihs_u_keep_trunc_alt = quote(loci_ihs(xa,
      phased = FALSE, keep_low_freq = TRUE, trunc_ok = TRUE, alt = TRUE,
      maf = 0.1, detailed = TRUE
    )),
    nsl_u_noext = quote(loci_nsl(xa,
      phased = FALSE, max_extend = 0,
      detailed = TRUE
    )),
    xpehh_alt_trunc_noext = quote(loci_xpehh(xg, "a", "b",
      alt = TRUE,
      trunc_ok = TRUE, max_extend = 0, cutoff = 0.02
    )),
    xpnsl_noext_gaps = quote(loci_xpnsl(xg, "a", "b",
      max_extend = 0,
      gap_scale = 2000, max_gap = 20000
    )),
    xpehh_u_trunc = quote(loci_xpehh(xg, "a", "b",
      phased = FALSE,
      trunc_ok = TRUE
    )),
    xpnsl_u_alt = quote(loci_xpnsl(xg, "a", "b", phased = FALSE, alt = TRUE)),
    ihh12_grouped_trunc = quote(loci_ihh12(xg, trunc_ok = TRUE)),
    ihh12_keep_noext_pmap = quote(loci_ihh12(xa,
      keep_low_freq = TRUE,
      max_extend = 0, map = "physical", cutoff = 0.1
    )),
    ihh12_gaps = quote(loci_ihh12(xa,
      gap_scale = 2000, max_gap = 20000,
      max_extend = 2e5
    ))
  ))
}
res <- list()
for (nm in names(calls)) {
  cl <- calls[[nm]]
  cl$n_cores <- n_cores
  t0 <- proc.time()[["elapsed"]]
  res[[nm]] <- eval(cl)
  cat(sprintf("%-24s %7.2f s  %6d ok\n", nm, proc.time()[["elapsed"]] - t0,
    sum(res[[nm]]$status == "ok")))
}
saveRDS(res, out_rds)
