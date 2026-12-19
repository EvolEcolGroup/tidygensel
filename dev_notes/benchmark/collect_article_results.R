# Collect the summary files of the benchmark runs into the one set of
# results that the benchmark article reads
# (vignettes/articles/benchmark_results/).
#
# Usage, from the root of the repository:
#   Rscript dev_notes/benchmark/collect_article_results.R
#
# The timings come from the pinned runs on manica01 (run_retime.sh), oldest
# first in `timed_runs`. Each run timed only some cells (a tool, dataset,
# statistic, phasing and number of threads), so each cell is taken from the
# latest run that timed it: tidygensel 0.1.4 and gensel 0.1.4 from retime5
# (which re-timed every cell of both; before it, tidygensel 0.1.1 from
# retime4 and gensel 0.1.0 from retime2 and retime2s), selscan with eight
# threads from retime2 and retime2s, selscan, rehh and hapbin with one
# thread from retime3, and selscan v3.2.0 (tool `selscan32`, which uses the
# PBWT algorithm of tidygensel) from selscan32, which also timed its
# workflows (the other tools' steps merged from retime5). The script stops
# if a tool would be left with rows of more than one version. The accuracy
# comparisons, the datasets and the mean extensions come from the first run
# (desktop_2026-12/, run_desktop.sh); the outputs of the timed runs were
# checked against its outputs (identical.tsv, compare_retime.R).

bench_dir <- file.path("dev_notes", "benchmark")
out_dir <- file.path("vignettes", "articles", "benchmark_results")
first_run <- file.path(bench_dir, "desktop_2026-12")
# oldest first; desktop_2026-12_retime/ (16 threads, mixing P- and E-cores)
# is superseded and left out
timed_runs <- file.path(
  bench_dir,
  paste0("desktop_2026-12_", c(
    "retime2", "retime2s", "retime3", "retime4", "retime5", "selscan32"
  ))
)

#' Read a summary file of each timed run
#'
#' @param file The path of the file inside each run's folder.
#' @param reader The function that reads it.
#' @return A data frame of the rows of every run that has the file, with a
#'   column `run` (the position of the run in `timed_runs`).
#' @examples
#' read_runs("timings.tsv")
read_runs <- function(file, reader = utils::read.delim) {
  parts <- lapply(seq_along(timed_runs), function(i) {
    path <- file.path(timed_runs[i], file)
    if (!file.exists(path)) {
      return(NULL)
    }
    x <- reader(path, stringsAsFactors = FALSE, check.names = FALSE)
    x$run <- i
    x
  })
  dplyr::bind_rows(parts)
}

#' Keep each cell from the latest run that has it
#'
#' @param x A data frame from [read_runs()].
#' @param key The columns that identify a cell.
#' @return `x` without the rows of the earlier runs of each cell and without
#'   the column `run`.
#' @examples
#' latest_per_cell(read_runs("identical.tsv"), c("tool", "output"))
latest_per_cell <- function(x, key) {
  # the cell of each row, and the latest run of each cell
  cell <- do.call(paste, c(x[key], sep = "\r"))
  latest <- stats::ave(x$run, cell, FUN = max)
  x[x$run == latest, names(x) != "run"]
}

#' Keep the rows of the latest run
#'
#' @param x A data frame from [read_runs()].
#' @return The rows of the latest run in `x`, without the column `run`.
#' @examples
#' latest_run(read_runs("extension_tbar.tsv"))
latest_run <- function(x) {
  x[x$run == max(x$run), names(x) != "run"]
}

#' Check that every tool has a single version
#'
#' @param x A data frame with columns `tool` and `version`.
#' @param what The name of the file, for the error message.
#' @return `x`, invisibly; stops if a tool has several versions.
#' @examples
#' check_one_version(data.frame(tool = "gensel", version = "0.1.0"), "x")
check_one_version <- function(x, what) {
  n_versions <- tapply(x$version, x$tool, function(v) length(unique(v)))
  if (any(n_versions > 1)) {
    stop(what, ": several versions of ",
      paste(names(n_versions)[n_versions > 1], collapse = ", "),
      call. = FALSE
    )
  }
  invisible(x)
}

# gensel's version string carries its libdeflate version
# ("0.1.0+core.1.27"): keep the release
strip_gensel_core <- function(version) sub("\\+core.*$", "", version)

# Timings: one cell is a tool, dataset, statistic, phasing and number of
# threads. The paths of the outputs (`out`) are left out.
timings_all <- read_runs("timings.tsv")
timings <- timings_all |>
  latest_per_cell(c("tool", "dataset", "stat", "phasing", "threads")) |>
  dplyr::select(-"out") |>
  dplyr::mutate(version = strip_gensel_core(version)) |>
  check_one_version("timings.tsv")

# The extension experiment: one cell is an experiment, a tool, a maximum
# extension and a number of threads
extension_timings <- read_runs("extension_timings.tsv") |>
  latest_per_cell(c("experiment", "tool", "max_extend", "threads")) |>
  dplyr::mutate(version = strip_gensel_core(version)) |>
  check_one_version("extension_timings.tsv")
# the mean extensions of each point of the experiment, from the latest run
extension_tbar <- latest_run(read_runs("extension_tbar.tsv"))

# The outputs of the timed runs compared with those of the first run
identical_outputs <- read_runs("identical.tsv") |>
  latest_per_cell(c("tool", "output"))

# The outputs of selscan v3.2.0 compared with those of selscan v3.1.0
# (compare_selscan.R; the latest run that compared them)
identical_selscan <- latest_run(read_runs("identical_selscan.tsv")) |>
  dplyr::select("output", "verdict", "max_abs_diff", "max_rel_diff")

# The workflows, from the latest run that timed them
workflows <- latest_run(read_runs(
  file.path("workflows", "tables", "workflows.csv"), utils::read.csv
))

# The versions: tidygensel, tidypopgen and gensel from the machine
# information of the latest run of each (their commits), the other tools
# from their timings
machine <- lapply(timed_runs, function(d) {
  lines <- readLines(file.path(d, "machine_info.txt"))
  stats::setNames(sub("^[^:]+: *", "", lines), sub(":.*$", "", lines))
})
info_of <- function(key, run) machine[[run]][[key]]
# the latest run that timed a tool
last_run_of <- function(tool_id) {
  max(timings_all$run[timings_all$tool == tool_id])
}
tool_version <- function(tool_id) {
  unique(timings$version[timings$tool == tool_id])
}
commit_of <- function(tool_id) {
  substr(info_of(tool_id, last_run_of(tool_id)), 1, 7)
}
tg_run <- last_run_of("tidygensel")
versions <- data.frame(
  program = c(
    "tidygensel", "tidypopgen", "gensel", "selscan", "selscan 3.2", "rehh",
    "hapbin"
  ),
  version = c(
    tool_version("tidygensel"),
    sub("^.*\\((.*)\\)$", "\\1", info_of("tidypopgen", tg_run)),
    tool_version("gensel"),
    paste0("v", tool_version("selscan3")),
    paste0("v", tool_version("selscan32")),
    tool_version("rehh"),
    paste0("v", tool_version("hapbin"))
  ),
  commit = c(
    commit_of("tidygensel"), substr(info_of("tidypopgen", tg_run), 1, 7),
    commit_of("gensel"), NA, NA, NA, NA
  )
)

# The machine, from the latest run, and the dates of the runs
dates <- vapply(machine, function(m) substr(m[["date"]], 1, 10), "")
machine_info <- c(
  dates = paste(unique(range(dates)), collapse = " to "),
  host = machine[[length(machine)]][["host"]],
  cpu = sub("^Model name: *", "", machine[[length(machine)]][["cpu"]]),
  gcc = machine[[length(machine)]][["gcc"]],
  R = machine[[length(machine)]][["R"]],
  # the thread counts of every run, with the 4 threads of scale_500k (the
  # latest run of tidygensel and gensel)
  threads = machine[[tg_run]][["threads"]],
  `tidygensel locus names` = info_of("tidygensel locus names", tg_run)
)

# Write the results, and copy those of the first run
unlink(out_dir, recursive = TRUE)
dir.create(out_dir, recursive = TRUE)
write_tsv <- function(x, file) {
  utils::write.table(x, file.path(out_dir, file),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA"
  )
}
write_tsv(timings, "timings.tsv")
write_tsv(extension_timings, "extension_timings.tsv")
write_tsv(extension_tbar, "extension_tbar.tsv")
write_tsv(identical_outputs, "identical.tsv")
write_tsv(identical_selscan, "identical_selscan.tsv")
utils::write.csv(workflows, file.path(out_dir, "workflows.csv"),
  row.names = FALSE
)
write_tsv(versions, "versions.tsv")
writeLines(paste0(names(machine_info), ": ", machine_info),
  file.path(out_dir, "machine_info.txt")
)
copied <- file.copy(
  file.path(first_run, c(
    "sites.tsv", "accuracy.tsv", "accuracy_crosstool.tsv",
    "accuracy_gensel.tsv", "mean_extension.tsv"
  )),
  out_dir
)
stopifnot(all(copied))
