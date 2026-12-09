# Capture the arguments that the R wrappers pass to the kernel
# (ehh_scan_cpp) for each scan of a benchmark dataset, and write them as
# binary files for the C++ driver (driver.cpp).
#
# Usage:
#   TG_LIB=<lib> Rscript benchmarks/kernel/capture_args.R <data.gt> <out_dir> <tag>
#
# <data.gt> is a dataset built by benchmarks/make_data.R (populations "a"
# and "b" in column `population`). The package is loaded from TG_LIB (an
# installed build) or TG_SRC (a checkout compiled with
# pkgbuild::compile_dll(debug = FALSE)), as in benchmarks/bench.R.
# Writes <out_dir>/<tag>.<scan>.bin for the scans ihs, nsl, xpehh, xpnsl,
# ihh12 and the unphased ihs_u, nsl_u, xpehh_u, xpnsl_u. The .bin files
# store the path of the backing file (.bk) of the dataset, which must stay
# where it is.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: capture_args.R <data.gt> <out_dir> <tag>")
gt_file <- args[1]
out_dir <- args[2]
tag <- args[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tg_lib <- Sys.getenv("TG_LIB")
tg_src <- Sys.getenv("TG_SRC")
if (nzchar(tg_src)) {
  pkgload::load_all(tg_src, compile = FALSE, quiet = TRUE)
} else if (nzchar(tg_lib)) {
  library(tidygensel, lib.loc = tg_lib)
} else {
  library(tidygensel)
}

# wrap ehh_scan_cpp to keep the arguments of the last call
ns <- asNamespace("tidygensel")
orig <- get("ehh_scan_cpp", envir = ns)
captured <- NULL
wrapper <- function(BM, tasks, lut_phased, lut_unphased, params, n_cores,
                    loci = NULL, external = FALSE) {
  # (the scans give the columns and positions of all the loci in `loci`,
  # and only the indices of its loci in each task: the tasks are written
  # with the values of their loci)
  full <- tasks
  if (!is.null(loci)) {
    for (k in seq_along(full)) {
      i <- full[[k]]$loci_index
      full[[k]]$cols <- as.integer(loci$cols[i])
      full[[k]]$pos <- as.numeric(loci$pos[i])
      full[[k]]$gpos <- as.numeric(loci$gpos[i])
    }
  }
  captured <<- list(BM = BM, tasks = full, lut_phased = lut_phased,
    lut_unphased = lut_unphased, params = params)
  orig(BM, tasks, lut_phased, lut_unphased, params, n_cores, loci, external)
}
unlockBinding("ehh_scan_cpp", ns)
assign("ehh_scan_cpp", wrapper, envir = ns)

# the binary format read by driver.cpp
write_bin <- function(a, file) {
  out <- file(file, "wb")
  on.exit(close(out))
  wi <- function(x) writeBin(as.integer(x), out, size = 4)
  wd <- function(x) writeBin(as.double(x), out, size = 8)
  # the kernel's parameters (the scans pass the name of the statistic,
  # whose fixed settings ehh::scan_params() applies)
  p <- get("ehh_kernel_params_cpp", envir = ns)(a$params)
  bk <- normalizePath(a$BM$backingfile)
  wi(nchar(bk, type = "bytes"))
  writeBin(charToRaw(bk), out)
  wd(c(a$BM$nrow, a$BM$ncol))
  wi(c(p$stat, p$phased, p$trunc_ok, p$alt, p$xp, p$min_chunk))
  wd(c(p$cutoff, p$max_extend, p$gap_scale, p$max_gap, p$maf))
  lp <- a$lut_phased
  lp[is.na(lp)] <- -1L
  lu <- a$lut_unphased
  lu[is.na(lu)] <- -1L
  wi(lp[, 1])
  wi(lp[, 2])
  wi(lu)
  wi(length(a$tasks))
  for (t in a$tasks) {
    wi(length(t$rows)); wi(t$rows - 1L)
    wi(length(t$pop)); wi(t$pop)
    wi(length(t$cols)); wi(t$cols - 1L)
    wd(t$pos); wd(t$gpos); wi(t$is_core)
  }
}

x <- tidypopgen::gt_load(gt_file)
xg <- dplyr::group_by(x, population)
xa <- dplyr::filter(x, population == "a")
calls <- list(
  ihs = quote(loci_ihs(xa)),
  nsl = quote(loci_nsl(xa)),
  xpehh = quote(loci_xpehh(xg, "a", "b")),
  xpnsl = quote(loci_xpnsl(xg, "a", "b")),
  ihh12 = quote(loci_ihh12(xa)),
  ihs_u = quote(loci_ihs(xa, phased = FALSE)),
  nsl_u = quote(loci_nsl(xa, phased = FALSE)),
  xpehh_u = quote(loci_xpehh(xg, "a", "b", phased = FALSE)),
  xpnsl_u = quote(loci_xpnsl(xg, "a", "b", phased = FALSE))
)
for (nm in names(calls)) {
  cl <- calls[[nm]]
  cl$n_cores <- 1L
  invisible(eval(cl))
  write_bin(captured, file.path(out_dir, paste0(tag, ".", nm, ".bin")))
  t1 <- captured$tasks[[1]]
  cat(nm, ": ", length(captured$tasks), " task(s), ", length(t1$cols),
    " loci, ", length(t1$rows), " individuals, ", sum(t1$is_core),
    " cores (first task)\n", sep = "")
}
