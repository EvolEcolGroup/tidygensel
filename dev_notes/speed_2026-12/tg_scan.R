# Time one tidygensel scan on a saved gen_tibble (benchmark worker).
# Usage: Rscript tg_scan.R <lib> <gt file> <stat> <threads> <out rds>
args <- commandArgs(trailingOnly = TRUE)
lib <- args[[1]]
gt_file <- args[[2]]
stat <- args[[3]]
n_cores <- as.integer(args[[4]])
out_rds <- args[[5]]
library(tidygensel, lib.loc = lib)
t0 <- proc.time()[["elapsed"]]
x <- tidypopgen::gt_load(gt_file)
t_load <- proc.time()[["elapsed"]] - t0
xg <- dplyr::group_by(x, .data$population)
common <- list(gap_scale = 20000, max_gap = 200000, n_cores = n_cores)
res_fun <- switch(stat,
  ihs = function() {
    do.call(tidygensel::loci_ihs, c(list(xg,
      maf = 0.05, cutoff = 0.05, max_extend = 1e6, map = "genetic",
      phased = TRUE
    ), common))
  },
  xpehh = function() {
    do.call(tidygensel::loci_xpehh, c(list(xg,
      pop_a = "CEU", pop_b = "CHB", cutoff = 0.05, max_extend = 1e6,
      map = "genetic", phased = TRUE
    ), common))
  }
)
t1 <- proc.time()[["elapsed"]]
res <- res_fun()
t_scan <- proc.time()[["elapsed"]] - t1
saveRDS(res, out_rds, compress = FALSE)
cat(sprintf(
  "RESULT\t%.3f\t%.3f\t%d\t%s\n", t_load, t_scan, sum(res$status == "ok"),
  as.character(packageVersion("tidygensel", lib.loc = lib))
))
