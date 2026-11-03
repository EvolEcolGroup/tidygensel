# Compare two sets of results saved by save_outputs.R.
#
# Usage: Rscript benchmarks/compare_outputs.R <ref.rds> <new.rds> [tol=1e-12]
#
# Character and integer columns must be identical, NAs must be at the same
# places, and numeric values must agree within a relative tolerance `tol`.
# Exits with status 1 if any difference is found.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: compare_outputs.R <ref.rds> <new.rds> [tol]")
ref <- readRDS(args[1])
new <- readRDS(args[2])
tol <- if (length(args) >= 3) as.numeric(args[3]) else 1e-12

ok_all <- TRUE
if (!identical(names(ref), names(new))) {
  cat("different sets of scans:", setdiff(union(names(ref), names(new)),
    intersect(names(ref), names(new))), "\n")
  ok_all <- FALSE
}
for (nm in intersect(names(ref), names(new))) {
  a <- ref[[nm]]
  b <- new[[nm]]
  msg <- character(0)
  max_rel <- 0
  n_diff <- 0
  if (!identical(names(a), names(b)) || nrow(a) != nrow(b)) {
    msg <- "different columns or rows"
  } else {
    for (col in names(a)) {
      u <- a[[col]]
      v <- b[[col]]
      if (is.double(u) && is.double(v)) {
        if (!identical(is.na(u), is.na(v))) {
          msg <- c(msg, paste0(col, ": NAs differ (", sum(is.na(u) != is.na(v)),
            ")"))
          next
        }
        k <- !is.na(u)
        d <- abs(u[k] - v[k])
        s <- pmax(abs(u[k]), abs(v[k]))
        rel <- ifelse(s > 0, d / s, 0)
        if (length(rel)) {
          max_rel <- max(max_rel, rel)
          n_diff <- n_diff + sum(d != 0)
        }
        if (any(rel > tol)) {
          msg <- c(msg, paste0(col, ": ", sum(rel > tol), " values differ (max rel ",
            signif(max(rel), 3), ")"))
        }
      } else if (!identical(u, v)) {
        msg <- c(msg, paste0(col, ": not identical"))
      }
    }
  }
  if (!identical(attributes(a)[c("pop_a", "pop_b")],
    attributes(b)[c("pop_a", "pop_b")])) {
    msg <- c(msg, "attributes differ")
  }
  status <- if (length(msg)) "DIFFERENT" else if (n_diff == 0) "identical" else "within tol"
  cat(sprintf("%-24s %-10s max rel diff %.3g (%d values not bit-identical)\n",
    nm, status, max_rel, n_diff))
  if (length(msg)) {
    cat(paste0("    ", msg, "\n"), sep = "")
    ok_all <- FALSE
  }
}
if (!ok_all) {
  cat("RESULTS DIFFER\n")
  quit(status = 1)
}
cat("ALL RESULTS MATCH\n")
