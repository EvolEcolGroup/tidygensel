# 06 - Build the gen_tibbles and run the tidygensel scans, timing each run in
# its own R process under `/usr/bin/time -v`.
#
# Usage:
#   Rscript 06_run_tidygensel.R build    [dataset ...]
#   Rscript 06_run_tidygensel.R scan     [dataset ...]   timing runs
#   Rscript 06_run_tidygensel.R all      [dataset ...]   build, then scan
#   Rscript 06_run_tidygensel.R accuracy [dataset ...]   untimed runs for 07
#   Rscript 06_run_tidygensel.R self-test <inputs.rds> <out dir>
#   Rscript 06_run_tidygensel.R --worker <mode> <args...>   (internal)
#
# `build` creates one gen_tibble per dataset and times it separately from the
# scans: selscan re-parses its VCF on every run, while tidygensel reads the
# file backed matrix of a gen_tibble that already exists. It is recorded in
# $RES_DIR/timings.tsv as statistic "build" and reported on its own row.
#
# `scan` runs the cells of GRID_tidygensel (lib/common.sh grid_cells),
# REPS times each, with trunc_ok = P_TRUNC_OK (1, as selscan's --trunc-ok in
# the paper's command lines), capped at TIME_LIMIT_S.
# `accuracy` runs every (dataset, statistic, phasing) once for each value of
# ACC_TRUNC that the timing runs did not already produce, at ACC_THREADS.
#
# IMPORTANT (timing compiled code): tidygensel must be an *installed* build.
# `pkgload::load_all()` compiles the C++ with -O0 and is 2-3x slower; the
# worker refuses to run on a dev build. Set TG_LIB to the library holding the
# installed package:
#   R CMD INSTALL --library=<lib> <tidygensel checkout>
#
# Every scan runs in a fresh R process, so that the peak memory reported by
# /usr/bin/time -v belongs to that scan alone. tidygensel reads the genotypes
# from a memory mapped backing file: its maximum resident set size therefore
# includes evictable page cache. The memory sampler of lib/common.sh records
# the anonymous (allocated) part separately, which is the memory the scan
# really needs, and which the tables lead with (plan.md section 1).
#
# Outputs: $RES_DIR/out/tidygensel/<tag>.rds, with
# tag = <dataset>.<stat>.<phasing>.tr<0|1>.t<threads>.

suppressWarnings(suppressMessages({
  library(dplyr, warn.conflicts = FALSE)
}))

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))
source(file.path(bench_dir, "lib", "phased_vcf.R"))
source(file.path(bench_dir, "lib", "scan_call.R"))
this_script <- file.path(bench_dir, "06_run_tidygensel.R")

# ------------------------------------------------------------------ the data
gt_path <- function(cfg, name) file.path(cfg$GT_DIR, name)
vcf_path <- function(cfg, name, pop = NULL) {
  if (is.null(pop)) {
    file.path(cfg$FILT_DIR, paste0(name, ".vcf.gz"))
  } else {
    file.path(cfg$FILT_DIR, paste0(name, ".", pop, ".vcf.gz"))
  }
}
map_path <- function(cfg, name) file.path(cfg$FILT_DIR, paste0(name, ".map"))

# The population of every individual of a dataset: one group ("all") for the
# large-sample single population scenario, or the two populations of a cross
# population dataset (read from the sample lists written by 02_filter.sh).
population_table <- function(cfg, ds) {
  if (identical(ds$samples, "all")) {
    return(NULL)
  }
  pops <- strsplit(ds$samples, ",")[[1]]
  do.call(rbind, lapply(pops, function(p) {
    f <- file.path(cfg$FILT_DIR, paste0(ds$name, ".", p, ".samples"))
    data.frame(id = readLines(f), population = p, stringsAsFactors = FALSE)
  }))
}

# ------------------------------------------------------------------- workers
worker_build <- function(cfg, name, n_cores = NULL) {
  ds <- dataset_row(cfg, name)
  load_tidygensel(cfg)
  pops <- population_table(cfg, ds)
  vcf <- if (identical(ds$samples, "all")) {
    vcf_path(cfg, name)
  } else {
    # cross population: one gen_tibble holding both populations, built from
    # the pooled VCF written by 02_filter.sh (the two per population VCFs
    # that selscan reads hold exactly these loci and these individuals)
    file.path(cfg$FILT_DIR, paste0(name, ".pooled.vcf.gz"))
  }
  t0 <- proc.time()[["elapsed"]]
  x <- if (identical(ds$kind, "example")) {
    # the test datasets of 00_example_data.R: built from their haplotype
    # matrices, since tidypopgen cannot read phased VCFs yet
    hp <- readRDS(file.path(cfg$FILT_DIR, paste0(name, ".haps.rds")))
    unlink(paste0(gt_path(cfg, name), c(".bk", ".rds", ".gt")))
    build_phased_gt_from_haplotypes(hp$haplotypes, hp$map,
      backingfile = gt_path(cfg, name), populations = hp$populations)
  } else {
    build_phased_gt(vcf,
      backingfile = gt_path(cfg, name), map_file = map_path(cfg, name),
      populations = pops, quiet = TRUE, n_cores = n_cores
    )
  }
  tidypopgen::gt_save(x, quiet = TRUE)
  cat(sprintf("RESULT\tNA\t%.3f\t%d\n", proc.time()[["elapsed"]] - t0,
    nrow(tidypopgen::show_loci(x))))
}

worker_scan <- function(cfg, name, stat, phasing, n_cores, trunc, out_rds) {
  load_tidygensel(cfg)
  ds <- dataset_row(cfg, name)
  t0 <- proc.time()[["elapsed"]]
  x <- tidypopgen::gt_load(paste0(gt_path(cfg, name), ".gt"))
  t_load <- proc.time()[["elapsed"]] - t0
  pops <- if (identical(ds$samples, "all")) NULL else strsplit(ds$samples, ",")[[1]]
  xg <- dplyr::group_by(x, .data$population)
  cl <- scan_call(stat, xg, identical(phasing, "phased"), cfg, n_cores, pops,
    trunc_ok = identical(as.character(trunc), "1"))
  t1 <- proc.time()[["elapsed"]]
  res <- do.call(cl$fun, cl$args)
  t_scan <- proc.time()[["elapsed"]] - t1
  saveRDS(res, out_rds, compress = FALSE)
  cat(sprintf("RESULT\t%.3f\t%.3f\t%d\n", t_load, t_scan,
    sum(res$status == "ok")))
}

# ------------------------------------------------------------------- drivers
# BUILD_THREADS unset: one import per dataset, not pinned, with tidypopgen's
# default cores (recorded as 1 thread). BUILD_THREADS="1 8": the import is
# timed at each thread count, pinned like the scans (tag .t<threads>) and
# given as many cores (n_cores), repeated reps_of(tidygensel, threads) times;
# each repeat starts from no gen_tibble, and the last one is kept.
driver_build <- function(cfg, ds) {
  version <- pkg_version("tidygensel", cfg$TG_LIB)
  build_threads <- trimws(Sys.getenv("BUILD_THREADS"))
  for (name in ds$name) {
    if (!nzchar(build_threads)) {
      timefile <- file.path(cfg$LOG_DIR,
        paste0("tidygensel.build.", name, ".time"))
      message("tidygensel build ", name)
      res <- run_worker(cfg, this_script, paste0("build.", name), timefile,
        c("build", name))
      record_worker(cfg, "timing", "tidygensel", version, name, "build", "NA",
        1, 1, "NA", res, timefile, paste0(gt_path(cfg, name), ".gt"))
      next
    }
    for (th in as.integer(strsplit(build_threads, "[ ,]+")[[1]])) {
      for (rep in seq_len(reps_of(cfg, "tidygensel", th))) {
        unlink(paste0(gt_path(cfg, name), c(".bk", ".rds", ".gt")))
        tag <- paste0("build.", name, ".t", th)
        timefile <- file.path(cfg$LOG_DIR,
          sprintf("tidygensel.%s.r%d.time", tag, rep))
        message("tidygensel ", tag, " rep ", rep)
        res <- run_worker(cfg, this_script, tag, timefile,
          c("build", name, th))
        record_worker(cfg, "timing", "tidygensel", version, name, "build",
          "NA", th, rep, "NA", res, timefile, paste0(gt_path(cfg, name), ".gt"))
      }
    }
  }
}

# One scan, recorded. keep = write the full result where 07 looks for it.
scan_one <- function(cfg, role, name, stat, phasing, th, rep, trunc, keep) {
  tag <- run_tag(name, stat, phasing, trunc, th)
  dir <- out_dir_of(cfg, "tidygensel")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  out_rds <- file.path(dir, paste0(if (keep) tag else paste0("scratch.", tag), ".rds"))
  timefile <- file.path(cfg$LOG_DIR, sprintf("tidygensel.%s.r%d.time", tag, rep))
  message("tidygensel ", tag, " rep ", rep, " (", role, ")")
  res <- run_worker(cfg, this_script, tag, timefile,
    c("scan", name, stat, phasing, th, trunc, out_rds))
  record_worker(cfg, role, "tidygensel", pkg_version("tidygensel", cfg$TG_LIB),
    name, stat, phasing, th, rep, trunc, res, timefile, out_rds)
}

driver_scan <- function(cfg, ds) {
  cells <- grid_cells("tidygensel", ds$name)
  first_th <- if (nrow(cells)) min(cells$threads) else 1L
  for (i in seq_len(nrow(cells))) {
    for (rep in seq_len(reps_of(cfg, "tidygensel", cells$threads[i]))) {
      # the result does not depend on the number of threads or on the
      # repeat (tests/testthat/test-parallel.R checks that), and these
      # tibbles are large (one row per locus): keep the first repeat of the
      # smallest thread count, overwrite a scratch file otherwise.
      # KEEP_ALL_OUTPUTS=1 keeps everything.
      keep <- (rep == 1 && cells$threads[i] == first_th) ||
        identical(Sys.getenv("KEEP_ALL_OUTPUTS"), "1")
      scan_one(cfg, "timing", cells$dataset[i], cells$stat[i],
        cells$phasing[i], cells$threads[i], rep, cfg$P_TRUNC_OK, keep)
    }
  }
}

driver_accuracy <- function(cfg, ds) {
  cells <- unique(grid_cells("tidygensel", ds$name)[, c("dataset", "stat", "phasing")])
  dir <- out_dir_of(cfg, "tidygensel")
  for (i in seq_len(nrow(cells))) {
    for (trunc in strsplit(trimws(cfg$ACC_TRUNC), "[ ,]+")[[1]]) {
      pat <- paste0("^", gsub(".", "\\.", run_tag(cells$dataset[i], cells$stat[i],
        cells$phasing[i], trunc, ""), fixed = TRUE), "[0-9]+\\.rds$")
      if (length(list.files(dir, pattern = pat))) {
        message("have tidygensel ", cells$dataset[i], ".", cells$stat[i], ".",
          cells$phasing[i], ".tr", trunc)
        next
      }
      scan_one(cfg, "accuracy", cells$dataset[i], cells$stat[i],
        cells$phasing[i], as.integer(cfg$ACC_THREADS), 1, trunc, TRUE)
    }
  }
}

# ----------------------------------------------------------------- self test
# Build a tiny phased gen_tibble from selscan's example data and run every
# statistic, to check that this script, lib/phased_vcf.R and
# 07_compare_outputs.R work end to end without a VCF (and without the
# filtered data). Nothing here is timed or reported.
self_test <- function(cfg, inputs_rds, out_dir, trunc_ok = flag(cfg$P_TRUNC_OK)) {
  load_tidygensel(cfg)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  inp <- readRDS(inputs_rds)
  map_cols <- function(m) {
    m <- as.data.frame(m)
    names(m)[1:4] <- c("chr", "id", "cM", "pos")
    m
  }
  pop <- build_phased_gt_from_haplotypes(
    inp$pop$h, map_cols(inp$pop$map),
    backingfile = file.path(out_dir, "selftest_pop")
  )
  xp <- build_phased_gt_from_haplotypes(
    rbind(inp$xp$h1, inp$xp$h2), map_cols(inp$xp$map),
    backingfile = file.path(out_dir, "selftest_xp"),
    populations = rep(c("a", "b"), each = nrow(inp$xp$h1) / 2)
  )
  res <- list()
  for (phasing in c("phased", "unphased")) {
    phased <- phasing == "phased"
    for (stat in c("ihs", "nsl", "ihh12")) {
      if (stat == "ihh12" && !phased) next
      cl <- scan_call(stat, dplyr::group_by(pop, .data$population), phased,
        cfg, 1L, trunc_ok = trunc_ok)
      res[[paste(stat, phasing, sep = "_")]] <- do.call(cl$fun, cl$args)
    }
    for (stat in c("xpehh", "xpnsl")) {
      cl <- scan_call(stat, dplyr::group_by(xp, .data$population), phased, cfg,
        1L, c("a", "b"), trunc_ok = trunc_ok)
      res[[paste(stat, phasing, sep = "_")]] <- do.call(cl$fun, cl$args)
    }
  }
  for (nm in names(res)) {
    saveRDS(res[[nm]], file.path(out_dir, paste0(nm, ".rds")), compress = FALSE)
    cat(sprintf("%-16s %7d loci, %7d scored\n", nm, nrow(res[[nm]]),
      sum(res[[nm]]$status == "ok")))
  }
  invisible(res)
}

# --------------------------------------------------------------------- main
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) args <- "all"
cfg <- read_config()

if (args[1] == "--worker") {
  mode <- args[2]
  if (mode == "build") {
    worker_build(cfg, args[3],
      n_cores = if (length(args) >= 4) as.integer(args[4]) else NULL)
  } else if (mode == "scan") {
    worker_scan(cfg, args[3], args[4], args[5], as.integer(args[6]), args[7],
      args[8])
  } else {
    stop("unknown worker mode ", mode, call. = FALSE)
  }
} else if (args[1] == "self-test") {
  if (length(args) < 3) {
    stop("usage: 06_run_tidygensel.R self-test <inputs.rds> <out dir> [trunc 0|1]",
      call. = FALSE)
  }
  self_test(cfg, args[2], args[3],
    trunc_ok = if (length(args) >= 4) args[4] == "1" else flag(cfg$P_TRUNC_OK))
} else {
  if (!args[1] %in% c("build", "scan", "all", "accuracy")) {
    stop("usage: 06_run_tidygensel.R [build|scan|all|accuracy|self-test] ...",
      call. = FALSE)
  }
  ds <- read_datasets(cfg)
  if (length(args) > 1) {
    all_ds <- utils::read.delim(file.path(bench_dir, "datasets.tsv"),
      comment.char = "#", stringsAsFactors = FALSE)
    ds <- data.frame(name = intersect(args[-1], all_ds[[1]]),
      stringsAsFactors = FALSE)
  }
  if (!nrow(ds)) stop("no dataset selected", call. = FALSE)
  if (args[1] %in% c("build", "all")) driver_build(cfg, ds)
  if (args[1] %in% c("scan", "all")) driver_scan(cfg, ds)
  if (args[1] == "accuracy") driver_accuracy(cfg, ds)
}
