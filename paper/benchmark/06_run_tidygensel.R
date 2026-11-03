# 06 - Build the gen_tibbles and run the tidygensel scans, timing each run in
# its own R process under `/usr/bin/time -v`.
#
# Usage:
#   Rscript 06_run_tidygensel.R build [dataset ...]
#   Rscript 06_run_tidygensel.R scan  [dataset ...]
#   Rscript 06_run_tidygensel.R all   [dataset ...]      build, then scan
#   Rscript 06_run_tidygensel.R self-test <inputs.rds> <out dir>
#   Rscript 06_run_tidygensel.R --worker <mode> <args...>   (internal)
#
# `build` creates one gen_tibble per dataset and times it separately from the
# scans: selscan re-parses its VCF on every run, while tidygensel reads the
# file backed matrix of a gen_tibble that already exists. Both numbers go into
# $RES_DIR/timings.tsv (tool "tidygensel", statistic "build") so that the
# tables can report the scan alone, and the scan plus its share of the build.
#
# IMPORTANT (timing compiled code): tidygensel must be an *installed* build.
# `pkgload::load_all()` compiles the C++ with -O0 and is 2-3x slower; the
# worker refuses to run on a dev build. Set TG_LIB to the library holding the
# installed package:
#   R CMD INSTALL --library=<lib> <tidygensel checkout>
#
# Every scan runs in a fresh R process, so that the peak memory reported by
# /usr/bin/time -v belongs to that scan alone. Note that tidygensel reads the
# genotypes from a memory mapped backing file: its maximum resident set size
# therefore includes evictable page cache. The memory sampler of
# lib/common.sh also records the anonymous (non evictable) part, which is the
# memory the scan really needs; both are reported (plan.md section 6).

suppressWarnings(suppressMessages({
  library(dplyr, warn.conflicts = FALSE)
}))

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "phased_vcf.R"))

# ---------------------------------------------------------------- the config
read_config <- function() {
  out <- system2("bash", c(shQuote(file.path(bench_dir, "lib", "dump_config.sh"))),
    stdout = TRUE)
  key <- sub("=.*$", "", out)
  val <- sub("^[^=]*=", "", out)
  setNames(as.list(val), key)
}

read_datasets <- function(cfg) {
  d <- utils::read.delim(file.path(bench_dir, "datasets.tsv"),
    comment.char = "#", stringsAsFactors = FALSE)
  names(d) <- c("name", "kind", "release", "chrom", "samples", "stats",
    "profile", "n_indiv", "note")
  if (nzchar(cfg$DATASETS)) {
    d <- d[d$name %in% strsplit(cfg$DATASETS, "[ ,]+")[[1]], , drop = FALSE]
  } else if (cfg$PROFILE != "full") {
    d <- d[d$profile == cfg$PROFILE, , drop = FALSE]
  }
  d
}

num <- function(x) as.numeric(x)
flag <- function(x) identical(as.character(x), "1")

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

# --------------------------------------------------------------- the package
load_tidygensel <- function(cfg) {
  if (requireNamespace("pkgload", quietly = TRUE) &&
    isTRUE(try(pkgload::is_dev_package("tidygensel"), silent = TRUE))) {
    stop("tidygensel is loaded as a dev package (pkgload::load_all), which ",
      "compiles the C++ at -O0: never benchmark that build. Install it and ",
      "set TG_LIB.", call. = FALSE)
  }
  if (nzchar(cfg$TG_LIB)) {
    library(tidygensel, lib.loc = cfg$TG_LIB)
  } else {
    library(tidygensel)
  }
  message("tidygensel ", utils::packageVersion("tidygensel"), " from ",
    dirname(system.file(package = "tidygensel")))
}

# ------------------------------------------------------------------ the scans
# The arguments of each statistic, from the selscan defaults in config.sh.
scan_call <- function(stat, x, phased, cfg, n_cores, pops = NULL) {
  map <- cfg$MAP_MODE
  common <- list(
    gap_scale = num(cfg$P_GAP_SCALE), max_gap = num(cfg$P_MAX_GAP),
    trunc_ok = flag(cfg$P_TRUNC_OK), n_cores = n_cores
  )
  args <- switch(stat,
    ihs = c(list(x,
      maf = num(cfg$P_MAF), cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map, phased = phased
    ), common),
    nsl = c(list(x,
      maf = num(cfg$P_MAF), max_extend = num(cfg$P_MAX_EXTEND_NSL),
      phased = phased
    ), common),
    ihh12 = c(list(x,
      maf = num(cfg$P_MAF), cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map
    ), common),
    xpehh = c(list(x,
      pop_a = pops[1], pop_b = pops[2], cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map, phased = phased
    ), common),
    xpnsl = c(list(x,
      pop_a = pops[1], pop_b = pops[2], cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND_NSL), phased = phased
    ), common),
    stop("unknown statistic ", stat, call. = FALSE)
  )
  fun <- switch(stat,
    ihs = tidygensel::loci_ihs, nsl = tidygensel::loci_nsl,
    ihh12 = tidygensel::loci_ihh12, xpehh = tidygensel::loci_xpehh,
    xpnsl = tidygensel::loci_xpnsl
  )
  list(fun = fun, args = args)
}

# ------------------------------------------------------------------- workers
worker_build <- function(cfg, name) {
  ds <- read_datasets(cfg)
  ds <- ds[ds$name == name, ][1, ]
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
  x <- build_phased_gt(vcf,
    backingfile = gt_path(cfg, name), map_file = map_path(cfg, name),
    populations = pops, quiet = TRUE
  )
  tidypopgen::gt_save(x, quiet = TRUE)
  cat(sprintf("BUILD\t%s\t%d\t%d\t%.2f\n", name, nrow(x),
    nrow(tidypopgen::show_loci(x)), proc.time()[["elapsed"]] - t0))
}

worker_scan <- function(cfg, name, stat, phasing, n_cores, out_rds) {
  load_tidygensel(cfg)
  ds <- read_datasets(cfg)
  ds <- ds[ds$name == name, ][1, ]
  t0 <- proc.time()[["elapsed"]]
  x <- tidypopgen::gt_load(paste0(gt_path(cfg, name), ".gt"))
  t_load <- proc.time()[["elapsed"]] - t0
  pops <- if (identical(ds$samples, "all")) NULL else strsplit(ds$samples, ",")[[1]]
  xg <- dplyr::group_by(x, .data$population)
  phased <- identical(phasing, "phased")
  cl <- scan_call(stat, xg, phased, cfg, n_cores, pops)
  t1 <- proc.time()[["elapsed"]]
  res <- do.call(cl$fun, cl$args)
  t_scan <- proc.time()[["elapsed"]] - t1
  saveRDS(res, out_rds, compress = FALSE)
  cat(sprintf("SCAN\t%s\t%s\t%s\t%d\t%.3f\t%.3f\t%d\n", name, stat, phasing,
    n_cores, t_load, t_scan, sum(res$status == "ok")))
}

# ------------------------------------------------------------------- drivers
timings_header <- c("tool", "version", "dataset", "stat", "phasing", "threads",
  "rep", "map", "wall_s", "maxrss_kb", "anon_kb", "file_kb", "cpu_pct",
  "load_s", "inner_s", "n_scored", "out")

# the installed tidygensel, without loading it in the driver process
tg_version <- function(cfg) {
  lib <- if (nzchar(cfg$TG_LIB)) cfg$TG_LIB else NULL
  out <- try(as.character(utils::packageVersion("tidygensel", lib.loc = lib)),
    silent = TRUE)
  if (inherits(out, "try-error")) "NA" else out
}

record_row <- function(cfg, values) {
  f <- file.path(cfg$RES_DIR, "timings.tsv")
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  if (!file.exists(f) || file.size(f) == 0) {
    cat(paste(timings_header, collapse = "\t"), "\n", sep = "", file = f)
  }
  cat(paste(values, collapse = "\t"), "\n", sep = "", file = f, append = TRUE)
}

# parse `/usr/bin/time -v` output (the same fields as parse_time() in
# lib/common.sh, in R so that the driver does not need a shell for it)
parse_time_file <- function(path) {
  out <- c(wall = NA_real_, rss = NA_real_, cpu = NA_real_)
  if (!file.exists(path)) return(out)
  txt <- readLines(path, warn = FALSE)
  val <- function(pat) {
    i <- grep(pat, txt, fixed = TRUE)
    if (!length(i)) return(NA_character_)
    trimws(sub("^[^:]*:", "", txt[i[1]]))
  }
  w <- val("Elapsed (wall clock) time")
  if (!is.na(w)) {
    # the hours field is followed by further ":" separated fields
    w <- trimws(sub("^.*\\)[^0-9]*", "", txt[grep("Elapsed (wall clock) time",
      txt, fixed = TRUE)[1]]))
    p <- as.numeric(strsplit(w, ":")[[1]])
    out[["wall"]] <- switch(as.character(length(p)),
      "3" = p[1] * 3600 + p[2] * 60 + p[3],
      "2" = p[1] * 60 + p[2],
      p[1]
    )
  }
  r <- val("Maximum resident set size")
  if (!is.na(r)) out[["rss"]] <- as.numeric(r)
  cp <- val("Percent of CPU this job got")
  if (!is.na(cp)) out[["cpu"]] <- as.numeric(sub("%", "", cp))
  out
}

parse_mem_file <- function(path) {
  path <- paste0(path, ".mem")
  if (!file.exists(path)) return(c(rss = NA, anon = NA, file = NA))
  v <- as.numeric(strsplit(trimws(readLines(path, warn = FALSE)[1]), " +")[[1]])
  c(rss = v[1], anon = v[2], file = v[3])
}

# Run one worker in its own R process, under lib/run_timed.sh, which collects
# everything it printed into <timefile>.out. Returns those lines (the worker's
# BUILD / SCAN line is among them); a failing worker leaves its error there.
run_worker <- function(cfg, tag, timefile, args) {
  rscript <- if (nzchar(cfg$RSCRIPT)) cfg$RSCRIPT else "Rscript"
  cmd <- c(tag, timefile, "--", rscript,
    file.path(bench_dir, "06_run_tidygensel.R"), "--worker", args)
  status <- system2("bash",
    shQuote(c(file.path(bench_dir, "lib", "run_timed.sh"), cmd)))
  out <- if (file.exists(paste0(timefile, ".out"))) {
    readLines(paste0(timefile, ".out"), warn = FALSE)
  } else {
    character(0)
  }
  if (!identical(status, 0L)) {
    message("worker failed (status ", status, "):\n",
      paste(utils::tail(out, 20), collapse = "\n"))
  }
  out
}

driver_build <- function(cfg, ds) {
  for (i in seq_len(nrow(ds))) {
    name <- ds$name[i]
    timefile <- file.path(cfg$LOG_DIR, paste0("tidygensel.build.", name, ".time"))
    message("tidygensel build ", name)
    out <- run_worker(cfg, paste0("build.", name), timefile, c("build", name))
    tv <- parse_time_file(timefile)
    mv <- parse_mem_file(timefile)
    record_row(cfg, c("tidygensel", tg_version(cfg),
      name, "build", "NA", 1, 1, cfg$MAP_MODE, tv[["wall"]], tv[["rss"]],
      mv[["anon"]], mv[["file"]], tv[["cpu"]], "NA", "NA", "NA",
      paste0(gt_path(cfg, name), ".gt")))
    cat(paste(grep("^BUILD\t", out, value = TRUE), collapse = "\n"), "\n")
  }
}

driver_scan <- function(cfg, ds) {
  threads <- as.integer(strsplit(trimws(cfg$THREADS), "[ ,]+")[[1]])
  reps <- as.integer(cfg$REPS)
  stats <- strsplit(trimws(cfg$STATS), "[ ,]+")[[1]]
  phasings <- strsplit(trimws(cfg$PHASINGS), "[ ,]+")[[1]]
  dir.create(file.path(cfg$RES_DIR, "tidygensel"), showWarnings = FALSE,
    recursive = TRUE)
  for (i in seq_len(nrow(ds))) {
    name <- ds$name[i]
    ds_stats <- strsplit(ds$stats[i], ",")[[1]]
    for (stat in intersect(stats, ds_stats)) {
      for (phasing in phasings) {
        if (stat == "ihh12" && phasing == "unphased") next
        for (th in threads) {
          for (rep in seq_len(reps)) {
            tag <- sprintf("%s.%s.%s.t%d", name, stat, phasing, th)
            # the result does not depend on the number of threads or on the
            # repeat (tests/testthat/test-parallel.R checks that), and these
            # tibbles are large (one row per locus): keep the first run of
            # the first thread count and overwrite a scratch file otherwise.
            # KEEP_ALL_OUTPUTS=1 keeps everything.
            keep <- (rep == 1 && th == threads[1]) ||
              identical(Sys.getenv("KEEP_ALL_OUTPUTS"), "1")
            out_rds <- file.path(cfg$RES_DIR, "tidygensel",
              paste0(if (keep) tag else paste0("scratch.", tag), ".rds"))
            timefile <- file.path(cfg$LOG_DIR,
              sprintf("tidygensel.%s.r%d.time", tag, rep))
            message("tidygensel ", tag, " rep ", rep)
            out <- run_worker(cfg, tag, timefile,
              c("scan", name, stat, phasing, th, out_rds))
            tv <- parse_time_file(timefile)
            mv <- parse_mem_file(timefile)
            line <- grep("^SCAN\t", out, value = TRUE)
            fields <- if (length(line)) strsplit(line[1], "\t")[[1]] else rep(NA, 8)
            record_row(cfg, c("tidygensel", tg_version(cfg), name, stat,
              phasing, th, rep, cfg$MAP_MODE, tv[["wall"]], tv[["rss"]],
              mv[["anon"]], mv[["file"]], tv[["cpu"]],
              fields[6], fields[7], fields[8], out_rds))
          }
        }
      }
    }
  }
}

# ----------------------------------------------------------------- self test
# Build a tiny phased gen_tibble from selscan's example data and run every
# statistic, to check that this script, lib/phased_vcf.R and
# 07_compare_outputs.R work end to end while read_phased_vcf_stub() does not
# exist. Nothing here is timed or reported.
self_test <- function(cfg, inputs_rds, out_dir) {
  load_tidygensel(cfg)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  inp <- readRDS(inputs_rds)
  map_cols <- function(m) {
    m <- as.data.frame(m)
    names(m)[1:4] <- c("chr", "id", "cM", "pos")
    m
  }
  # single population: all haplotypes in one group
  pop <- build_phased_gt_from_haplotypes(
    inp$pop$h, map_cols(inp$pop$map),
    backingfile = file.path(out_dir, "selftest_pop")
  )
  # two populations, for the XP statistics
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
        cfg, 1L)
      res[[paste(stat, phasing, sep = "_")]] <- do.call(cl$fun, cl$args)
    }
    for (stat in c("xpehh", "xpnsl")) {
      cl <- scan_call(stat, dplyr::group_by(xp, .data$population), phased, cfg,
        1L, c("a", "b"))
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
    worker_build(cfg, args[3])
  } else if (mode == "scan") {
    worker_scan(cfg, args[3], args[4], args[5], as.integer(args[6]), args[7])
  } else {
    stop("unknown worker mode ", mode, call. = FALSE)
  }
} else if (args[1] == "self-test") {
  if (length(args) < 3) {
    stop("usage: 06_run_tidygensel.R self-test <inputs.rds> <out dir>",
      call. = FALSE)
  }
  self_test(cfg, args[2], args[3])
} else {
  ds <- read_datasets(cfg)
  if (length(args) > 1) ds <- ds[ds$name %in% args[-1], , drop = FALSE]
  if (!nrow(ds)) stop("no dataset selected", call. = FALSE)
  if (args[1] %in% c("build", "all")) driver_build(cfg, ds)
  if (args[1] %in% c("scan", "all")) driver_scan(cfg, ds)
  if (!args[1] %in% c("build", "scan", "all")) {
    stop("usage: 06_run_tidygensel.R [build|scan|all|self-test] ...",
      call. = FALSE)
  }
}
