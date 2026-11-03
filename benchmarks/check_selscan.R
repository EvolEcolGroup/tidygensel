# Compare tidygensel's scores with selscan's outputs on a benchmark dataset
# (a sanity check that both programs do the same work).
#
# Usage:
#   Rscript benchmarks/check_selscan.R <dataset.gt> <chromosome> <selscan out
#     prefix> [stats=ihs,nsl,xpehh,xpnsl,ihh12] [threads tag=t4]
#
# The selscan outputs are <prefix>.<stat>.<tag>.<stat>.out, as written by
# bench_selscan.sh. The package is loaded as in bench.R (TG_LIB or TG_SRC).

args <- commandArgs(trailingOnly = TRUE)
gt_file <- args[1]
chrom <- args[2]
prefix <- args[3]
stats <- if (length(args) >= 4) strsplit(args[4], ",")[[1]] else
  c("ihs", "nsl", "xpehh", "xpnsl", "ihh12")
tag <- if (length(args) >= 5) args[5] else "t4"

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

for (st in stats) {
  res <- switch(st,
    ihs = loci_ihs(xa, n_cores = 4),
    nsl = loci_nsl(xa, n_cores = 4),
    xpehh = loci_xpehh(xg, "a", "b", n_cores = 4),
    xpnsl = loci_xpnsl(xg, "a", "b", n_cores = 4),
    ihh12 = loci_ihh12(xa, n_cores = 4)
  )
  res <- res[res$chromosome == chrom, ]
  ss <- data.table::fread(paste0(prefix, ".", st, ".", tag, ".", st, ".out"))
  # selscan v3 columns: chr id pos freq ihh1 ihh0 score (iHS, nSL), chr id
  # pos gpos p1 ihh1 p2 ihh2 score (XP) or chr id pos p1 ihh12 (iHH12)
  score_col <- switch(st, ihs = 7, nsl = 7, xpehh = 9, xpnsl = 9, ihh12 = 5)
  tg_score <- switch(st, ihs = res$ihs, nsl = res$nsl, xpehh = res$xpehh,
    xpnsl = res$xpnsl, ihh12 = res$ihh12)
  m <- match(ss[[2]], res$name)
  d <- abs(tg_score[m] - ss[[score_col]])
  cat(sprintf(
    "%-6s selscan scored %6d, tidygensel %6d; common %6d; |diff| < 1e-5: %6d; max |diff| %.3g\n",
    st, nrow(ss), sum(res$status == "ok"), sum(!is.na(d)),
    sum(d < 1e-5, na.rm = TRUE), max(d, na.rm = TRUE)
  ))
}
