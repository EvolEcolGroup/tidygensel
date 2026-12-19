# Tables and figures of the formal benchmark, built from the summary files
# that the desktop runs copy into dev_notes/benchmark/ (paper/benchmark/):
#
# - desktop_2026-12/ (run_desktop.sh, December 2026, after the map rerun):
#   the accuracy comparisons, and the runs that stand: selscan, rehh and
#   hapbin with one thread (their binaries and inputs did not change);
# - desktop_2026-12_retime2/, _retime2s/ and _retime3/ (run_retime.sh, 9
#   and 10 December 2026, one series of runs with the final commits, every
#   run pinned): retime2 holds tidygensel and gensel with 1 and 8 threads (and
#   4 for scale_500k) and selscan with 8 on the whole chromosomes and the
#   samples of at least 100,000 haplotypes, and the workflows; retime2s the
#   same on the windows and the smaller samples, with rehh and hapbin at 8
#   threads, and the extension experiment of gensel and tidygensel; retime3
#   tidygensel's import pinned at 1 and 8 threads (those of retime2 and
#   retime2s were not pinned, and are left out), selscan, rehh and hapbin
#   with one thread, selscan's extension runs, and the workflows with
#   tidygensel's import pinned;
# - desktop_2026-12_retime4/ (run_retime.sh, December 2026): tidygensel
#   0.1.1 alone, its VCFs read with integer locus names (names_as_int =
#   TRUE): imports pinned at 1 and 8 threads, scans, the extension
#   experiment and the workflows;
# - desktop_2026-12_retime5/ (run_retime.sh, 19 December 2026): tidygensel
#   0.1.3 and gensel 0.1.3 (the speed work of tidygensel #49-#56 and
#   gensel#16), as retime4 and with gensel: scans at 1 and 8 threads,
#   imports pinned, the extension experiment, and the workflows of both.
# A later run replaces every row of the tools it re-timed (`supersedes`,
# from_latest_runs()): tidygensel from retime5 (before it, retime4), gensel
# from retime5; selscan, rehh and hapbin keep the rows of retime2, retime2s
# and retime3.
# Until retime3 is in, the December single-threaded runs of selscan, rehh
# and hapbin stand in for its own.
#
# Multi-threaded runs use the 8 performance cores of the desktop (Andrea,
# 9 December 2026: no 16 threads, which mixed performance and efficiency
# cores). Missing results are shown as "–", and selscan cells left out of
# the design as "not run", so that the manuscript renders while a benchmark
# runs.

suppressPackageStartupMessages(library(ggplot2))

bench_dir <- file.path("..", "dev_notes", "benchmark", "desktop_2026-12")
retime_runs <- c("retime2", "retime2s", "retime3", "retime4", "retime5")
retime_dirs <- stats::setNames(
  file.path(
    "..", "dev_notes", "benchmark", paste0("desktop_2026-12_", retime_runs)
  ),
  retime_runs
)
# the runs that re-timed some tools wholly, and those tools
supersedes <- list(
  retime4 = "tidygensel",
  retime5 = c("tidygensel", "gensel")
)

#' Take the rows of each re-timed tool from its latest run
#'
#' A run in `supersedes` that has rows of one of its tools replaces every
#' row of that tool in the earlier runs.
#'
#' @param parts a list of data frames (or NULL), one per element of
#'   `retime_dirs` (in that order), each with a `tool` column.
#' @return `parts`, without the rows that later runs replace.
#' @examples
#' parts <- lapply(retime_dirs, function(d) bench_read("timings.tsv", d))
#' from_latest_runs(parts)
from_latest_runs <- function(parts) {
  for (k in seq_along(parts)) {
    run <- names(retime_dirs)[k]
    if (is.null(parts[[k]]) || !run %in% names(supersedes)) {
      next
    }
    tools <- intersect(supersedes[[run]], parts[[k]]$tool)
    for (i in seq_len(k - 1)) {
      if (!is.null(parts[[i]])) {
        parts[[i]] <- parts[[i]][!parts[[i]]$tool %in% tools, , drop = FALSE]
      }
    }
  }
  parts
}
# the thread count of the multi-threaded runs
bench_threads <- 8

#' Read one summary file of the benchmark
#'
#' @param file name of the file.
#' @param dir the directory that holds it (default: the December run).
#' @return a data frame, or NULL if the file does not exist.
#' @examples
#' bench_read("timings.tsv")
bench_read <- function(file, dir = bench_dir) {
  path <- file.path(dir, file)
  if (!file.exists(path)) {
    return(NULL)
  }
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
}

#' Read a summary file from both re-timings, bound by rows
#'
#' @param file name of the file.
#' @return a data frame, or NULL if neither re-timing has it.
#' @examples
#' bench_read_retime("timings.tsv")
bench_read_retime <- function(file) {
  x <- from_latest_runs(lapply(retime_dirs, function(d) bench_read(file, d)))
  x <- x[!vapply(x, is.null, logical(1))]
  if (!length(x)) {
    return(NULL)
  }
  do.call(rbind, unname(x))
}

#' The timings of the paper
#'
#' Every timing from the re-timings, except the unpinned imports of retime2
#' and retime2s (retime3 has them pinned). Until retime3 is in, selscan,
#' rehh and hapbin with one thread come from the December run.
#'
#' @return a data frame with the columns of `timings.tsv`, or NULL.
#' @examples
#' bench_timings()
bench_timings <- function() {
  parts <- lapply(retime_dirs, function(d) {
    x <- bench_read("timings.tsv", d)
    # the imports of retime2 and retime2s were not pinned
    if (!is.null(x) && basename(d) %in%
          c("desktop_2026-12_retime2", "desktop_2026-12_retime2s")) {
      x <- x[x$stat != "build", , drop = FALSE]
    }
    x
  })
  have_retime3 <- !is.null(parts[["retime3"]])
  parts <- from_latest_runs(parts)
  parts <- parts[!vapply(parts, is.null, logical(1))]
  if (!length(parts)) {
    return(NULL)
  }
  new <- do.call(rbind, unname(parts))
  dec <- bench_read("timings.tsv")
  if (have_retime3 || is.null(dec)) {
    return(new)
  }
  stand <- dec$tool %in% c("selscan3", "rehh", "hapbin") & dec$threads == 1
  cols <- intersect(names(dec), names(new))
  rbind(dec[stand, cols], new[, cols])
}

#' One row per timed cell
#'
#' The first repeat warms the page cache and is dropped when there are at
#' least three; the minimum of the others is reported. The scan time leaves
#' out reading the input (selscan's own load time; tidygensel times its
#' loci_*() call only).
#'
#' @param timings the timings table (`timings.tsv`).
#' @return a data frame with one row per tool, dataset, statistic, phasing
#'   and thread count: `total_s`, `scan_s`, `load_s` (seconds; for
#'   tidygensel, the loading of the `gen_tibble`) and `memory_gb` (peak
#'   allocated memory, GB).
#' @examples
#' bench_cells(bench_timings())
bench_cells <- function(timings) {
  if (is.null(timings)) {
    return(NULL)
  }
  timings |>
    dplyr::filter(
      role == "timing", status == "ok",
      !stat %in% c("build", "prepare")
    ) |>
    dplyr::mutate(
      scan_s = dplyr::if_else(
        startsWith(tool, "selscan"), inner_s - load_s, inner_s
      ),
      # the memory sampler (every 0.2 s) misses runs shorter than that
      # (gensel with 8 threads on the smallest datasets): for the programs
      # without a memory-mapped genotype file, whose allocated memory is
      # otherwise 85-99% of their peak resident memory, take the latter
      mem_kb = dplyr::if_else(
        tool != "tidygensel" & anon_kb < 0.5 * maxrss_kb, maxrss_kb, anon_kb
      )
    ) |>
    dplyr::group_by(tool, version, dataset, stat, phasing, threads) |>
    dplyr::filter(dplyr::n() < 3 | rep != min(rep)) |>
    dplyr::summarise(
      total_s = min(wall_s), scan_s = min(scan_s), load_s = min(load_s),
      # the sampler can only miss the peak: the largest over the repeats
      memory_gb = max(mem_kb) / 1024^2, .groups = "drop"
    )
}

#' Format seconds in readable units
#'
#' @param s time in seconds.
#' @return a character vector.
#' @examples
#' bench_time(c(0.5, 75, 7200))
bench_time <- function(s) {
  dplyr::case_when(
    is.na(s) ~ "–",
    s < 10 ~ sprintf("%.1f s", s),
    s < 60 ~ sprintf("%.0f s", s),
    s < 3600 ~ sprintf("%.1f min", s / 60),
    TRUE ~ sprintf("%.1f h", s / 3600)
  )
}

#' One cell of a benchmark table: "scan / total, memory"
#'
#' @param cells the output of [bench_cells()].
#' @param tool_id,dataset_id,stat_id,phasing_id,threads_n the cell.
#' @param design_note text for a cell missing by design.
#' @return a string.
#' @examples
#' cells <- bench_cells(bench_timings())
#' bench_cell(cells, "tidygensel", "chr19", "ihs", "phased", 8)
bench_cell <- function(cells, tool_id, dataset_id, stat_id, phasing_id,
                       threads_n, design_note = "–") {
  if (is.null(cells)) {
    return("–")
  }
  keep <- cells$tool == tool_id & cells$dataset == dataset_id &
    cells$stat == stat_id & cells$phasing == phasing_id &
    cells$threads == threads_n
  r <- cells[keep, , drop = FALSE]
  if (!nrow(r)) {
    return(design_note)
  }
  sprintf(
    "%s / %s, %.2f GB", bench_time(r$scan_s[1]),
    bench_time(r$total_s[1]), r$memory_gb[1]
  )
}

# selscan runs at one thread only on chr19 and the small datasets (Andrea,
# 8 December 2026), and there only in the cells of the selscan 2.1
# benchmark (paper_grid.tsv) and on the small windows: a missing
# one-thread selscan cell is "not run" by design. Every program runs with 8
# threads on the performance cores (Andrea, 9 December 2026).

#' A benchmark table: one row per analysis and thread count
#'
#' @param cells the output of [bench_cells()].
#' @param analyses a data frame with columns `label`, `dataset`, `stat` and
#'   `phasing`.
#' @param threads thread counts.
#' @param tbar the mean extensions (`mean_extension.tsv`), or NULL: the
#'   column `$\bar T$` gives the mean number of loci crossed by an
#'   extension in each direction, on the first row of each analysis.
#' @return a data frame, for knitr::kable().
#' @examples
#' cells <- bench_cells(bench_timings())
#' bench_table(cells, data.frame(
#'   label = "chr19", dataset = "chr19", stat = "ihs", phasing = "phased"
#' ))
bench_table <- function(cells, analyses, threads = c(1, bench_threads),
                        tbar = bench_read("mean_extension.tsv")) {
  rows <- list()
  for (i in seq_len(nrow(analyses))) {
    a <- analyses[i, ]
    tbar_a <- bench_tbar(tbar, a$dataset, a$stat, a$phasing)
    for (th in threads) {
      selscan_note <- if (th == 1) "not run" else "–"
      rows[[length(rows) + 1]] <- data.frame(
        Analysis = a$label,
        "$\\bar T$" = if (th == threads[1]) tbar_a else "",
        Threads = th,
        tidygensel = bench_cell(
          cells, "tidygensel", a$dataset, a$stat, a$phasing, th
        ),
        gensel = bench_cell(
          cells, "gensel", a$dataset, a$stat, a$phasing, th
        ),
        `selscan v3.1.0` = bench_cell(
          cells, "selscan3", a$dataset, a$stat, a$phasing, th,
          design_note = selscan_note
        ),
        check.names = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

#' The mean extension of an analysis, as printed in the tables
#'
#' @param tbar the mean extensions (`mean_extension.tsv`), or NULL.
#' @param dataset_id,stat_id,phasing_id the analysis.
#' @return the mean number of loci crossed by an extension in each
#'   direction, rounded and formatted, or "–".
#' @examples
#' bench_tbar(bench_read("mean_extension.tsv"), "chr19", "ihs", "phased")
bench_tbar <- function(tbar, dataset_id, stat_id, phasing_id) {
  keep <- tbar$dataset == dataset_id & tbar$stat == stat_id &
    tbar$phasing == phasing_id
  x <- tbar$mean_T_per_dir[keep]
  if (length(x)) format(round(x[1]), big.mark = ",") else "–"
}

#' Time and memory against the number of haplotypes
#'
#' @param cells the output of [bench_cells()].
#' @param sites the sites table (`sites.tsv`).
#' @return a ggplot, or a placeholder if there are no results yet.
#' @examples
#' fig_bench_scaling(bench_cells(bench_timings()), bench_read("sites.tsv"))
fig_bench_scaling <- function(cells, sites) {
  if (is.null(cells) || is.null(sites)) {
    return(placeholder_fig("Scaling with sample size", "results pending"))
  }
  d <- cells |>
    dplyr::filter(
      startsWith(dataset, "scale_"), stat == "ihs", phasing == "phased",
      tool %in% c("tidygensel", "gensel", "selscan3"),
      threads %in% c(1, bench_threads)
    ) |>
    dplyr::left_join(dplyr::select(sites, dataset, n_hap), by = "dataset") |>
    dplyr::mutate(tool = dplyr::recode(tool, selscan3 = "selscan v3.1.0"))
  if (!nrow(d)) {
    return(placeholder_fig("Scaling with sample size", "results pending"))
  }
  d |>
    tidyr::pivot_longer(c(total_s, memory_gb),
      names_to = "measure", values_to = "value"
    ) |>
    dplyr::mutate(measure = factor(measure,
      levels = c("total_s", "memory_gb"),
      labels = c("A. total time (s)", "B. allocated memory (GB)")
    )) |>
    ggplot(aes(n_hap, value,
      colour = tool,
      linetype = factor(threads)
    )) +
    geom_line() +
    geom_point(size = 1.2) +
    scale_x_log10(labels = scales::label_comma()) +
    scale_y_log10() +
    facet_wrap(~measure, scales = "free_y") +
    labs(
      x = "haplotypes (log scale)", y = NULL, colour = NULL,
      linetype = "threads"
    ) +
    theme_minimal(base_size = 9)
}

#' The extension experiment: time per core against the mean extension
#'
#' gensel and tidygensel from their latest re-timing (retime5; before it,
#' retime2s and retime4), selscan from retime3.
#'
#' @return a data frame with one row per experiment, tool and maximum
#'   extension: `mean_T_per_dir` (loci) and `us_per_core` (scan time per
#'   scored core, µs); or NULL if there are no results yet.
#' @examples
#' bench_extension()
bench_extension <- function() {
  # gensel and tidygensel from their latest re-timing, selscan from
  # retime3 (its runs of December failed)
  timings <- bench_read_retime("extension_timings.tsv")
  if (is.null(timings)) timings <- bench_read("extension_timings.tsv")
  # the mean extensions (the same in every run), from the latest run
  tbar <- NULL
  for (d in rev(retime_dirs)) {
    if (is.null(tbar)) tbar <- bench_read("extension_tbar.tsv", d)
  }
  if (is.null(tbar)) tbar <- bench_read("extension_tbar.tsv")
  if (is.null(timings) || is.null(tbar)) {
    return(NULL)
  }
  timings |>
    dplyr::filter(status == "ok") |>
    dplyr::mutate(scan_s = dplyr::if_else(
      startsWith(tool, "selscan"), inner_s - load_s, inner_s
    )) |>
    dplyr::group_by(experiment, tool, dataset, stat, max_extend) |>
    dplyr::summarise(scan_s = min(scan_s), .groups = "drop") |>
    dplyr::inner_join(
      dplyr::select(
        tbar, dataset, stat, max_extend, n_cores_scored, mean_T_per_dir
      ),
      by = c("dataset", "stat", "max_extend")
    ) |>
    dplyr::mutate(
      tool = dplyr::recode(tool, selscan3 = "selscan v3.1.0"),
      experiment = dplyr::recode(experiment,
        chr19_small_nsl = "A. nSL, chr19 (5 Mb window)",
        sim_sweep_ihs = "B. iHS, simulated sweep"
      ),
      us_per_core = 1e6 * scan_s / n_cores_scored
    )
}

#' How the time per core grows over each extension experiment
#'
#' @param d the output of [bench_extension()].
#' @return a data frame with one row per experiment and tool: `t_ratio`,
#'   the largest mean extension over the smallest, and `cost_ratio`, the
#'   time per core at the largest over that at the smallest; or NULL.
#' @examples
#' bench_extension_growth()
bench_extension_growth <- function(d = bench_extension()) {
  if (is.null(d)) {
    return(NULL)
  }
  d |>
    dplyr::group_by(experiment, tool) |>
    dplyr::summarise(
      t_ratio = max(mean_T_per_dir) / min(mean_T_per_dir),
      cost_ratio = us_per_core[which.max(mean_T_per_dir)] /
        us_per_core[which.min(mean_T_per_dir)],
      .groups = "drop"
    )
}

#' Time per core against the mean extension (the figure)
#'
#' @param d the output of [bench_extension()].
#' @return a ggplot, or a placeholder if there are no results yet.
#' @examples
#' fig_bench_extension()
fig_bench_extension <- function(d = bench_extension()) {
  if (is.null(d)) {
    return(placeholder_fig("Cost against extension", "results pending"))
  }
  ggplot(d, aes(mean_T_per_dir, us_per_core, colour = tool)) +
    geom_line() +
    geom_point(size = 1.2) +
    scale_x_log10() +
    scale_y_log10() +
    facet_wrap(~experiment, scales = "free") +
    labs(
      x = "mean extension per direction (loci)",
      y = "scan time per core (µs)", colour = NULL
    ) +
    theme_minimal(base_size = 9)
}

#' The imports of the VCF files into tidypopgen
#'
#' The first repeat is dropped when there are at least three, and the
#' fastest of the others is reported, with the largest memory, as for the
#' scans.
#'
#' @param timings the timings of the paper ([bench_timings()]).
#' @return a data frame: dataset, threads, `time_s` (s), `memory_gb` (GB).
#' @examples
#' bench_imports(bench_timings())
bench_imports <- function(timings) {
  is_import <- timings$tool == "tidygensel" & timings$stat == "build" &
    timings$status == "ok"
  if (!any(is_import)) {
    return(data.frame(
      dataset = character(0), threads = integer(0), time_s = numeric(0),
      memory_gb = numeric(0)
    ))
  }
  timings |>
    dplyr::filter(
      tool == "tidygensel", stat == "build", status == "ok"
    ) |>
    dplyr::group_by(dataset, threads) |>
    dplyr::filter(dplyr::n() < 3 | rep != min(rep)) |>
    dplyr::summarise(
      # the sampler can only miss the peak: the largest over the repeats
      time_s = min(wall_s), memory_gb = max(anon_kb) / 1024^2,
      .groups = "drop"
    )
}

#' Numbers quoted in the text of the results
#'
#' Multi-threaded numbers are at `bench_threads` (8) threads.
#'
#' @param cells the output of [bench_cells()].
#' @param timings the timings of the paper ([bench_timings()]).
#' @return a named list of formatted numbers ("–" when missing).
#' @examples
#' bench_numbers(bench_cells(bench_timings()), bench_timings())
bench_numbers <- function(cells, timings) {
  if (is.null(cells)) {
    return(list())
  }
  th <- bench_threads
  get <- function(tool_id, dataset_id, stat_id, phasing_id, th,
                  what = "scan_s") {
    keep <- cells$tool == tool_id & cells$dataset == dataset_id &
      cells$stat == stat_id & cells$phasing == phasing_id &
      cells$threads == th
    if (any(keep)) cells[[what]][keep][1] else NA_real_
  }
  times <- function(x) {
    ifelse(is.na(x), "–", ifelse(x < 10, sprintf("%.0f", x),
      formatC(signif(x, 2), format = "d", big.mark = ",")
    ))
  }
  # ratios under 10 with one decimal (whole runs can be slower than selscan)
  times1 <- function(x) {
    ifelse(is.na(x), "–", ifelse(x < 10, sprintf("%.1f", x),
      formatC(signif(x, 2), format = "d", big.mark = ",")
    ))
  }
  # the one-off import of each VCF file into a gen_tibble (tidygensel)
  k <- c("dataset", "stat", "phasing", "threads")
  # (pinned at 1 and 8 threads; the fastest repeat, as for the scans)
  imports <- bench_imports(timings)
  import_of <- function(dataset_id, th) {
    x <- imports$time_s[imports$dataset == dataset_id & imports$threads == th]
    if (length(x)) x[1] else NA_real_
  }
  # the speed summaries cover the analyses that are a real challenge: whole
  # chromosomes and samples of at least 100,000 haplotypes (the windows,
  # made so that rehh and hapbin can run, and the smaller samples of the
  # scaling series, which take selscan seconds, are in the tables only)
  headline <- c(
    "chr1", "chr6", "chr10", "chr19", "xp_chr1",
    "sim_sweep", "sim_neutral", "scale_100k", "scale_500k"
  )
  # time of selscan divided by that of a tool, over the cells both ran:
  # scan times (reading the input left out), or whole runs (total_s; for
  # tidygensel, with `import = TRUE`, plus the one-off import of the VCF
  # file into a gen_tibble)
  ratios <- function(tool_id, th, what = "scan_s", import = FALSE) {
    in_set <- cells$dataset %in% headline & cells$threads == th
    ss <- cells[cells$tool == "selscan3" & in_set, c(k, what)]
    tg <- cells[cells$tool == tool_id & in_set, c(k, what)]
    m <- merge(ss, tg, by = k, suffixes = c("_ss", "_tool"))
    tool_s <- m[[paste0(what, "_tool")]]
    if (import) {
      tool_s <- tool_s + vapply(m$dataset, import_of, 1, th = th)
    }
    stats::setNames(
      m[[paste0(what, "_ss")]] / tool_s,
      m$dataset
    )
  }
  tg_x <- ratios("tidygensel", th)
  gs_x <- ratios("gensel", th)
  tg_run <- ratios("tidygensel", th, "total_s")
  tg_once <- ratios("tidygensel", th, "total_s", import = TRUE)
  gs_run <- ratios("gensel", th, "total_s")
  # the scans of tidygensel in the speed summaries
  is_tg <- cells$tool == "tidygensel" & cells$dataset %in% headline &
    cells$threads == th
  tg_scans <- cells$scan_s[is_tg]
  # the time a tool spends outside its scan (mostly reading the VCF file)
  read_s <- function(tool_id, dataset_id, th) {
    get(tool_id, dataset_id, "ihs", "phased", th, "total_s") -
      get(tool_id, dataset_id, "ihs", "phased", th)
  }
  # every analysis of a dataset, added up (tidygensel or gensel)
  sum_of <- function(tool_id, dataset_id, th, what = "scan_s") {
    keep <- cells$tool == tool_id & cells$dataset == dataset_id &
      cells$threads == th
    if (any(keep)) sum(cells[[what]][keep]) else NA_real_
  }
  n_of <- function(tool_id, dataset_id, th) {
    keep <- cells$tool == tool_id & cells$dataset == dataset_id &
      cells$threads == th
    sum(keep)
  }
  # total time of rehh and hapbin over that of tidygensel, one thread
  small_ratio <- function(tool_id, dataset_id, stat_id) {
    get(tool_id, dataset_id, stat_id, "phased", 1, "total_s") /
      get("tidygensel", dataset_id, stat_id, "phased", 1, "total_s")
  }
  small_slow <- c(
    small_ratio("rehh", "chr19_small", "ihs"),
    small_ratio("hapbin", "chr19_small", "ihs"),
    small_ratio("rehh", "xp_chr1_small", "xpehh"),
    small_ratio("hapbin", "xp_chr1_small", "xpehh")
  )
  is_c19 <- timings$dataset == "chr19" & timings$stat == "ihs" &
    timings$phasing == "phased"
  # largest allocated memory of a tool on a dataset, in GB
  mem <- function(tool_id, dataset_id) {
    x <- cells$memory_gb[cells$tool == tool_id & cells$dataset == dataset_id]
    if (length(x)) sprintf("%.1f", max(x)) else "–"
  }
  c19 <- function(tool_id, th) get(tool_id, "chr19", "ihs", "phased", th)
  p500 <- function(tool_id, phasing_id, th, what = "scan_s") {
    bench_time(get(tool_id, "scale_500k", "ihs", phasing_id, th, what))
  }
  # total time of phased iHS (the whole run) of a tool on a dataset
  tot <- function(tool_id, dataset_id, th) {
    get(tool_id, dataset_id, "ihs", "phased", th, "total_s")
  }
  # the outputs of the re-timings, compared with those of December
  ident <- bench_read_retime("identical.tsv")
  # the speedups of the scans against the mean extension of the analysis
  # (mean_extension.tsv: loci crossed in each direction), at 8 threads
  tbar <- bench_read("mean_extension.tsv")
  in_set <- cells$dataset %in% headline & cells$threads == th
  x_tbar <- merge(
    merge(
      cells[cells$tool == "selscan3" & in_set, c(k, "scan_s")],
      cells[cells$tool == "tidygensel" & in_set, c(k, "scan_s")],
      by = k, suffixes = c("_ss", "_tg")
    ),
    tbar[, c("dataset", "stat", "phasing", "mean_T_per_dir")],
    by = c("dataset", "stat", "phasing")
  )
  # the same with the speedups of the whole runs (total times)
  x_tbar_t <- merge(
    merge(
      cells[cells$tool == "selscan3" & in_set, c(k, "total_s")],
      cells[cells$tool == "tidygensel" & in_set, c(k, "total_s")],
      by = k, suffixes = c("_ss", "_tg")
    ),
    tbar[, c("dataset", "stat", "phasing", "mean_T_per_dir")],
    by = c("dataset", "stat", "phasing")
  )
  tbar_of <- function(dataset_id, stat_id, phasing_id = "phased") {
    bench_tbar(tbar, dataset_id, stat_id, phasing_id)
  }
  # scan speedup of gensel over selscan for one analysis
  gs_x_of <- function(dataset_id, stat_id, what = "scan_s") {
    ss <- get("selscan3", dataset_id, stat_id, "phased", th, what)
    times(ss / get("gensel", dataset_id, stat_id, "phased", th, what))
  }
  list(
    c19_loci = format(max(timings$n_scored[is_c19], na.rm = TRUE),
      big.mark = ","
    ),
    c19_tg1 = bench_time(c19("tidygensel", 1)),
    c19_tg = bench_time(c19("tidygensel", th)),
    c19_ss1 = bench_time(c19("selscan3", 1)),
    c19_ss = bench_time(c19("selscan3", th)),
    c19_x1 = times(c19("selscan3", 1) / c19("tidygensel", 1)),
    c19_x = times(c19("selscan3", th) / c19("tidygensel", th)),
    n_x = length(tg_x),
    tg_min = times(min(tg_x)), tg_max = times(max(tg_x)),
    tg_med = times(stats::median(tg_x)),
    gs_min = times(min(gs_x)), gs_max = times(max(gs_x)),
    gs_med = times(stats::median(gs_x)),
    tg_scan_med = bench_time(stats::median(tg_scans)),
    sw_ss = bench_time(get("selscan3", "sim_sweep", "ihs", "phased", th)),
    sw_tg = bench_time(get("tidygensel", "sim_sweep", "ihs", "phased", th)),
    nn_tg = bench_time(get("tidygensel", "sim_neutral", "ihs", "phased", th)),
    nn_ss = bench_time(get("selscan3", "sim_neutral", "ihs", "phased", th)),
    c1_tg = bench_time(get("tidygensel", "chr1", "ihs", "phased", th)),
    c1_ss = bench_time(get("selscan3", "chr1", "ihs", "phased", th)),
    # 500,000 haplotypes with 4 and 8 threads
    p500_tg4 = p500("tidygensel", "phased", 4),
    p500_tg = p500("tidygensel", "phased", th),
    p500_gs4 = p500("gensel", "phased", 4),
    p500_gs = p500("gensel", "phased", th),
    u500_tg4 = p500("tidygensel", "unphased", 4),
    u500_tg = p500("tidygensel", "unphased", th),
    # reading the VCF file (selscan and gensel, on every run)
    c1_ss_read = bench_time(read_s("selscan3", "chr1", th)),
    c1_gs_read = bench_time(read_s("gensel", "chr1", th)),
    c1_gs_read1 = bench_time(read_s("gensel", "chr1", 1)),
    # tidygensel: the import once, then loading and scanning per analysis
    c19_build = bench_time(import_of("chr19", th)),
    c1_build = bench_time(import_of("chr1", th)),
    c1_build1 = bench_time(import_of("chr1", 1)),
    c1_load = bench_time(
      get("tidygensel", "chr1", "ihs", "phased", th, "load_s")
    ),
    c1_n = n_of("tidygensel", "chr1", th),
    c1_tg_scans1 = bench_time(sum_of("tidygensel", "chr1", 1)),
    c1_tg_scans = bench_time(sum_of("tidygensel", "chr1", th)),
    c19_tg_total = bench_time(
      get("tidygensel", "chr19", "ihs", "phased", th, "total_s")
    ),
    c19_gs_total = bench_time(
      get("gensel", "chr19", "ihs", "phased", th, "total_s")
    ),
    c19_ss_total = bench_time(
      get("selscan3", "chr19", "ihs", "phased", th, "total_s")
    ),
    # whole runs over those of selscan
    run_min = times1(min(tg_run)), run_max = times1(max(tg_run)),
    run_med = times1(stats::median(tg_run)),
    once_min = times1(min(tg_once)), once_max = times1(max(tg_once)),
    once_med = times1(stats::median(tg_once)),
    gsrun_min = times1(min(gs_run)), gsrun_max = times1(max(gs_run)),
    gsrun_med = times1(stats::median(gs_run)),
    small_min = times(min(small_slow)), small_max = times(max(small_slow)),
    mem_tg = mem("tidygensel", "chr1"), mem_ss = mem("selscan3", "chr1"),
    mem_gs = mem("gensel", "chr1"),
    nn_mem_tg = mem("tidygensel", "sim_neutral"),
    nn_mem_ss = mem("selscan3", "sim_neutral"),
    nn_mem_gs = mem("gensel", "sim_neutral"),
    # mean extensions, and their correlation with the speedups (logarithms)
    tbar_r = if (nrow(x_tbar) > 2) {
      sprintf("%.2f", stats::cor(
        log(x_tbar$mean_T_per_dir), log(x_tbar$scan_s_ss / x_tbar$scan_s_tg)
      ))
    } else {
      "–"
    },
    tbar_min = if (nrow(x_tbar)) {
      format(round(min(x_tbar$mean_T_per_dir)), big.mark = ",")
    } else {
      "–"
    },
    tbar_c19 = tbar_of("chr19", "ihs"), tbar_c1 = tbar_of("chr1", "ihs"),
    tbar_sw = tbar_of("sim_sweep", "ihs"),
    tbar_xp = tbar_of("xp_chr1", "xpehh"),
    # gensel's scans (the kernel, the genotypes in memory): XP-EHH against
    # iHS on chromosome 1
    xp_gs_x = gs_x_of("xp_chr1", "xpehh"), c1_gs_x = gs_x_of("chr1", "ihs"),
    # the same with whole runs (total times)
    xp_gs_xt = gs_x_of("xp_chr1", "xpehh", "total_s"),
    c1_gs_xt = gs_x_of("chr1", "ihs", "total_s"),
    # whole runs (total times) of phased iHS
    c19_tg_t1 = bench_time(tot("tidygensel", "chr19", 1)),
    c19_tg_t = bench_time(tot("tidygensel", "chr19", th)),
    c19_gs_t1 = bench_time(tot("gensel", "chr19", 1)),
    c19_gs_t = bench_time(tot("gensel", "chr19", th)),
    c19_ss_t1 = bench_time(tot("selscan3", "chr19", 1)),
    c19_ss_t = bench_time(tot("selscan3", "chr19", th)),
    c19_xt1 = times(tot("selscan3", "chr19", 1) / tot("tidygensel", "chr19", 1)),
    c19_xt = times(tot("selscan3", "chr19", th) / tot("tidygensel", "chr19", th)),
    sw_ss_t = bench_time(tot("selscan3", "sim_sweep", th)),
    sw_tg_t = bench_time(tot("tidygensel", "sim_sweep", th)),
    sw_gs_t = bench_time(tot("gensel", "sim_sweep", th)),
    c1_tg_t = bench_time(tot("tidygensel", "chr1", th)),
    c1_ss_t = bench_time(tot("selscan3", "chr1", th)),
    nn_tg_t = bench_time(tot("tidygensel", "sim_neutral", th)),
    nn_ss_t = bench_time(tot("selscan3", "sim_neutral", th)),
    tg_total_med = bench_time(stats::median(cells$total_s[is_tg])),
    p500t_tg4 = p500("tidygensel", "phased", 4, "total_s"),
    p500t_tg = p500("tidygensel", "phased", th, "total_s"),
    p500t_gs4 = p500("gensel", "phased", 4, "total_s"),
    p500t_gs = p500("gensel", "phased", th, "total_s"),
    u500t_tg4 = p500("tidygensel", "unphased", 4, "total_s"),
    u500t_tg = p500("tidygensel", "unphased", th, "total_s"),
    c1_tg_totals = bench_time(sum_of("tidygensel", "chr1", th, "total_s")),
    c1_tg_totals1 = bench_time(sum_of("tidygensel", "chr1", 1, "total_s")),
    tbar_r_total = if (nrow(x_tbar_t) > 2) {
      sprintf("%.2f", stats::cor(
        log(x_tbar_t$mean_T_per_dir),
        log(x_tbar_t$total_s_ss / x_tbar_t$total_s_tg)
      ))
    } else {
      "–"
    },
    ident_n = if (is.null(ident)) "–" else nrow(ident),
    ident_ok = !is.null(ident) && all(startsWith(ident$verdict, "identical"))
  )
}

#' The workflows from the VCF file (the latest run that timed them)
#'
#' @return a data frame with one row per workflow and tool (times in
#'   seconds, `peak_gb` in GB), or NULL if there are no results yet.
#' @examples
#' bench_workflows()
bench_workflows <- function() {
  # retime5: tidygensel and gensel 0.1.3 (with retime2's selscan steps);
  # retime4: tidygensel 0.1.1 with integer locus names; retime3:
  # tidygensel's import pinned (both with retime2's selscan and gensel
  # steps); before them, retime2
  paths <- file.path(
    retime_dirs[c("retime5", "retime4", "retime3", "retime2")],
    "workflows", "tables", "workflows.csv"
  )
  paths <- paths[file.exists(paths)]
  if (!length(paths)) {
    return(NULL)
  }
  utils::read.csv(paths[1], stringsAsFactors = FALSE)
}

#' The table of the workflows
#'
#' @param wf the output of [bench_workflows()].
#' @return a data frame, for knitr::kable().
#' @examples
#' bench_workflow_table(bench_workflows())
bench_workflow_table <- function(wf) {
  if (is.null(wf)) {
    return(data.frame(Workflow = "results pending"))
  }
  wf |>
    dplyr::mutate(
      Workflow = dplyr::recode(workflow,
        pop_chr19 = "iHS and nSL, each of 26 populations",
        xp_chr19 = "XP-EHH, each pair of 5 continental groups"
      ),
      Program = dplyr::recode(tool, selscan3 = "selscan v3.1.0"),
      Runs = runs,
      Preparation = dplyr::if_else(prep_s == 0, "none", bench_time(prep_s)),
      Analyses = bench_time(analysis_s),
      Total = bench_time(total_s),
      `Speed-up` = sprintf("%.0f", speedup_total),
      `Memory (GB)` = sprintf("%.2f", peak_gb)
    ) |>
    dplyr::select(
      Workflow, Program, Runs, Preparation, Analyses, Total, `Speed-up`,
      `Memory (GB)`
    )
}
