a <- commandArgs(TRUE); nc <- as.integer(a[2]); stat <- a[3]; reps <- as.integer(a[4])
suppressMessages({library(tidypopgen); library(tidygensel, lib.loc = a[1])})
W <- file.path(Sys.getenv("HOME"), "project_temp/claude/tidygensel/night")
x <- gt_load(file.path(W, Sys.getenv("G", "chr19.gt")), reattach_to = file.path(W, "chr19.rds"))
g <- read.delim(file.path(W, "chr19.groups.tsv"), header = FALSE, col.names = c("id", "population", "continent"))
x$population <- g$population[match(x$id, g$id)]
xg <- dplyr::group_by(x, population)
prof <- nzchar(Sys.getenv("PROF"))
for (i in seq_len(reps)) {
  if (prof) { f <- tempfile(); Rprof(f, interval = 0.01, filter.callframes = TRUE) }
  t <- system.time(r <- switch(stat, ihs = loci_ihs(xg, n_cores = nc, trunc_ok = TRUE), nsl = loci_nsl(xg, n_cores = nc), ihh12 = loci_ihh12(xg, n_cores = nc, trunc_ok = TRUE), ihsu = loci_ihs(xg, n_cores = nc, trunc_ok = TRUE, phased = FALSE, detailed = TRUE)))
  if (prof) { Rprof(NULL); p <- summaryRprof(f)$by.total; print(p[p$total.time > 0.08, 1:2][1:30, ]) }
  cat(sprintf("pop %s nc=%d elapsed %.3f user %.3f sys %.3f rows %d scored %d\n", stat, nc, t[["elapsed"]], t[["user.self"]], t[["sys.self"]], nrow(r), sum(r$status == "ok")))
  if (i == reps && nzchar(Sys.getenv("OUT"))) saveRDS(r, Sys.getenv("OUT"), compress = FALSE)
  rm(r); 
}
print(gc()[, c(2, 6)])
