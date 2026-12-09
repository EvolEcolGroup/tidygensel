# Helpers shared by the R drivers (06_run_tidygensel.R, 05c_run_rehh.R):
# the configuration, the dataset registry and the grids (read from the shell
# definitions, so that there is a single source of truth), running a worker
# in a fresh R process under lib/run_timed.sh, and recording it in
# timings.tsv with the same columns as the shell runners.
#
# `bench_dir` must be defined by the sourcing script.

read_config <- function() {
  out <- system2("bash", shQuote(file.path(bench_dir, "lib", "dump_config.sh")),
    stdout = TRUE)
  cfg <- setNames(as.list(sub("^[^=]*=", "", out)), sub("=.*$", "", out))
  # config.local.sh may put the tools the R drivers shell out to (bgzip,
  # bcftools) on the PATH; give this process the same one the shell runners get.
  if (!is.null(cfg$PATH) && nzchar(cfg$PATH)) Sys.setenv(PATH = cfg$PATH)
  cfg
}

num <- function(x) as.numeric(x)
flag <- function(x) identical(as.character(x), "1")

read_datasets <- function(cfg) {
  d <- utils::read.delim(file.path(bench_dir, "datasets.tsv"),
    comment.char = "#", stringsAsFactors = FALSE)
  names(d) <- c("name", "kind", "release", "chrom", "samples", "stats",
    "profile", "n_indiv", "note")
  if (nzchar(cfg$DATASETS)) {
    d <- d[d$name %in% strsplit(cfg$DATASETS, "[ ,]+")[[1]], , drop = FALSE]
  } else if (cfg$PROFILE == "full") {
    d <- d[d$profile != "test", , drop = FALSE] # ws + full, never the test data
  } else {
    d <- d[d$profile == cfg$PROFILE, , drop = FALSE]
  }
  d
}

dataset_row <- function(cfg, name) {
  d <- utils::read.delim(file.path(bench_dir, "datasets.tsv"),
    comment.char = "#", stringsAsFactors = FALSE)
  names(d)[1:5] <- c("name", "kind", "release", "chrom", "samples")
  d[d$name == name, , drop = FALSE][1, ]
}

# Run a bash snippet with config.sh and lib/common.sh loaded; returns stdout.
in_shell <- function(code, env = character(0)) {
  script <- paste0(
    ". ", shQuote(file.path(bench_dir, "config.sh")), "; ",
    ". ", shQuote(file.path(bench_dir, "lib", "common.sh")), "; ", code
  )
  system2("bash", c("-c", shQuote(script)), stdout = TRUE, env = env)
}

# The cells of a tool's grid (lib/common.sh grid_cells), as a data frame.
grid_cells <- function(tool, datasets = NULL) {
  env <- if (length(datasets)) paste0("DATASETS=", shQuote(paste(datasets, collapse = " "))) else character(0)
  out <- in_shell(paste("grid_cells", tool), env = env)
  if (!length(out)) {
    return(data.frame(dataset = character(0), stat = character(0),
      phasing = character(0), threads = integer(0)))
  }
  f <- do.call(rbind, strsplit(out, "\t"))
  data.frame(dataset = f[, 1], stat = f[, 2], phasing = f[, 3],
    threads = as.integer(f[, 4]), stringsAsFactors = FALSE)
}

reps_of <- function(cfg, tool, threads = NULL) {
  # REPS_T<threads> (config.sh) sets the repeats at one thread count
  if (!is.null(threads)) {
    v <- cfg[[paste0("REPS_T", threads)]]
    if (!is.null(v) && nzchar(v)) return(as.integer(v))
  }
  v <- cfg[[paste0("REPS_", tool)]]
  if (!is.null(v) && nzchar(v)) as.integer(v) else as.integer(cfg$REPS)
}

run_tag <- function(dataset, stat, phasing, trunc, threads) {
  sprintf("%s.%s.%s.tr%s.t%s", dataset, stat, phasing, trunc, threads)
}

out_dir_of <- function(cfg, tool) file.path(cfg$RES_DIR, "out", tool)

run_status <- function(code) {
  if (is.na(code)) return("failed:NA")
  switch(as.character(code), "0" = "ok", "124" = "timeout", "137" = "killed",
    paste0("failed:", code))
}

timings_header <- c("role", "tool", "version", "dataset", "stat", "phasing",
  "threads", "rep", "map", "trunc_ok", "status", "wall_s", "anon_kb",
  "maxrss_kb", "file_kb", "cpu_pct", "load_s", "inner_s", "n_scored", "out")

record_row <- function(cfg, values) {
  stopifnot(length(values) == length(timings_header))
  f <- file.path(cfg$RES_DIR, "timings.tsv")
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  if (!file.exists(f) || file.size(f) == 0) {
    cat(paste(timings_header, collapse = "\t"), "\n", sep = "", file = f)
  }
  values[is.na(values)] <- "NA"
  cat(paste(values, collapse = "\t"), "\n", sep = "", file = f, append = TRUE)
}

# parse `/usr/bin/time -v` output (the same fields as parse_time() in
# lib/common.sh)
parse_time_file <- function(path) {
  out <- c(wall = NA_real_, rss = NA_real_, cpu = NA_real_)
  if (!file.exists(path)) return(out)
  txt <- readLines(path, warn = FALSE)
  line <- function(pat) {
    i <- grep(pat, txt, fixed = TRUE)
    if (length(i)) txt[i[1]] else NA_character_
  }
  w <- line("Elapsed (wall clock) time")
  if (!is.na(w)) {
    # the label itself contains colons: the value follows the last "): "
    p <- as.numeric(strsplit(trimws(sub("^.*\\): *", "", w)), ":")[[1]])
    out[["wall"]] <- switch(as.character(length(p)),
      "3" = p[1] * 3600 + p[2] * 60 + p[3],
      "2" = p[1] * 60 + p[2],
      p[1]
    )
  }
  r <- line("Maximum resident set size")
  if (!is.na(r)) out[["rss"]] <- as.numeric(sub("^.*: *", "", r))
  cp <- line("Percent of CPU this job got")
  if (!is.na(cp)) out[["cpu"]] <- as.numeric(sub("%", "", sub("^.*: *", "", cp)))
  out
}

parse_mem_file <- function(path) {
  path <- paste0(path, ".mem")
  if (!file.exists(path)) return(c(rss = NA, anon = NA, file = NA))
  v <- as.numeric(strsplit(trimws(readLines(path, warn = FALSE)[1]), " +")[[1]])
  c(rss = v[1], anon = v[2], file = v[3])
}

# Run a worker script in its own R process, under lib/run_timed.sh (time,
# memory sampler, TIME_LIMIT_S cap), which collects everything it printed
# into <timefile>.out. Returns list(code, lines).
run_worker <- function(cfg, script, tag, timefile, args, env = character(0)) {
  rscript <- if (nzchar(cfg$RSCRIPT)) cfg$RSCRIPT else "Rscript"
  cmd <- c(tag, timefile, "--", rscript, script, "--worker", args)
  if (identical(cfg$DRY_RUN, "1")) {
    message("DRY: [", tag, "] ", paste(c(rscript, basename(script), "--worker", args),
      collapse = " "))
    return(list(code = NA_integer_, lines = character(0), dry = TRUE))
  }
  code <- system2("bash",
    shQuote(c(file.path(bench_dir, "lib", "run_timed.sh"), cmd)), env = env)
  out <- if (file.exists(paste0(timefile, ".out"))) {
    readLines(paste0(timefile, ".out"), warn = FALSE)
  } else {
    character(0)
  }
  if (!identical(as.integer(code), 0L)) {
    message("worker ", run_status(code), ":\n",
      paste(utils::tail(out, 20), collapse = "\n"))
  }
  list(code = as.integer(code), lines = out)
}

# Record a finished worker. `fields` is its tab separated RESULT line:
# RESULT <load_s> <inner_s> <n_scored>
record_worker <- function(cfg, role, tool, version, dataset, stat, phasing,
                          threads, rep, trunc, res, timefile, out) {
  if (isTRUE(res$dry)) return(invisible(NULL))
  tv <- parse_time_file(timefile)
  mv <- parse_mem_file(timefile)
  line <- grep("^RESULT\t", res$lines, value = TRUE)
  f <- if (length(line)) strsplit(line[1], "\t")[[1]] else rep(NA, 4)
  record_row(cfg, c(role, tool, version, dataset, stat, phasing, threads, rep,
    cfg$MAP_MODE, trunc, run_status(res$code), tv[["wall"]], mv[["anon"]],
    tv[["rss"]], mv[["file"]], tv[["cpu"]], f[2], f[3], f[4], out))
}

# The installed version of a package, without loading it.
pkg_version <- function(pkg, lib = "") {
  out <- try(as.character(utils::packageVersion(pkg,
    lib.loc = if (nzchar(lib)) lib else NULL)), silent = TRUE)
  if (inherits(out, "try-error")) "NA" else out
}
