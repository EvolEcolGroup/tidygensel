# Tables and figures of the formal benchmark, built from the summary files
# that the desktop run copies into dev_notes/benchmark/desktop_2026-12/
# (paper/benchmark/, dev_notes/benchmark/run_desktop.sh). Missing results
# are shown as "–", and selscan cells left out of the design as "not run",
# so that the manuscript renders while the benchmark runs.

suppressPackageStartupMessages(library(ggplot2))

bench_dir <- file.path("..", "dev_notes", "benchmark", "desktop_2026-12")

#' Read one summary file of the benchmark
#'
#' @param file name of the file in `bench_dir`.
#' @return a data frame, or NULL if the file does not exist.
#' @examples
#' bench_read("timings.tsv")
bench_read <- function(file) {
  path <- file.path(bench_dir, file)
  if (!file.exists(path)) {
    return(NULL)
  }
  utils::read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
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
#'   and thread count: `total_s`, `scan_s` (seconds) and `memory_gb` (peak
#'   allocated memory, GB).
#' @examples
#' bench_cells(bench_read("timings.tsv"))
bench_cells <- function(timings) {
  if (is.null(timings)) {
    return(NULL)
  }
  timings |>
    dplyr::filter(
      role == "timing", status == "ok",
      !stat %in% c("build", "prepare")
    ) |>
    dplyr::mutate(scan_s = dplyr::if_else(
      startsWith(tool, "selscan"), inner_s - load_s, inner_s
    )) |>
    dplyr::group_by(tool, version, dataset, stat, phasing, threads) |>
    dplyr::filter(dplyr::n() < 3 | rep != min(rep)) |>
    dplyr::summarise(
      total_s = min(wall_s), scan_s = min(scan_s),
      memory_gb = min(anon_kb) / 1024^2, .groups = "drop"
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
#' cells <- bench_cells(bench_read("timings.tsv"))
#' bench_cell(cells, "tidygensel", "chr19", "ihs", "phased", 16)
bench_cell <- function(cells, tool_id, dataset_id, stat_id, phasing_id,
                       threads_n, design_note = "–") {
  if (is.null(cells)) {
    return("–")
  }
  r <- cells[cells$tool == tool_id & cells$dataset == dataset_id &
    cells$stat == stat_id & cells$phasing == phasing_id &
    cells$threads == threads_n, , drop = FALSE]
  if (!nrow(r)) {
    return(design_note)
  }
  sprintf(
    "%s / %s, %.2f GB", bench_time(r$scan_s[1]),
    bench_time(r$total_s[1]), r$memory_gb[1]
  )
}

# selscan runs at one thread only on chr19 and the small datasets (Andrea,
# 8 December 2026): on the others its one-thread cells are not run
selscan_one_thread <- c(
  "chr19", "chr19_small", "xp_chr1_small", "xp_chr1",
  "scale_10k", "scale_50k"
)

#' A benchmark table: one row per analysis and thread count
#'
#' @param cells the output of [bench_cells()].
#' @param analyses a data frame with columns `label`, `dataset`, `stat` and
#'   `phasing`.
#' @param threads thread counts.
#' @return a data frame, for knitr::kable().
#' @examples
#' cells <- bench_cells(bench_read("timings.tsv"))
#' bench_table(cells, data.frame(
#'   label = "chr19", dataset = "chr19", stat = "ihs", phasing = "phased"
#' ))
bench_table <- function(cells, analyses, threads = c(1, 16)) {
  rows <- list()
  for (i in seq_len(nrow(analyses))) {
    a <- analyses[i, ]
    for (th in threads) {
      selscan_note <- if (th == 1 && !a$dataset %in% selscan_one_thread) {
        "not run"
      } else {
        "–"
      }
      rows[[length(rows) + 1]] <- data.frame(
        Analysis = a$label, Threads = th,
        tidygensel = bench_cell(cells, "tidygensel", a$dataset, a$stat,
          a$phasing, th),
        gensel = bench_cell(cells, "gensel", a$dataset, a$stat, a$phasing,
          th),
        `selscan v3.1.0` = bench_cell(cells, "selscan3", a$dataset, a$stat,
          a$phasing, th,
          design_note = selscan_note
        ),
        check.names = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

#' Time and memory against the number of haplotypes
#'
#' @param cells the output of [bench_cells()].
#' @param sites the sites table (`sites.tsv`).
#' @return a ggplot, or a placeholder if there are no results yet.
#' @examples
#' fig_bench_scaling(bench_cells(bench_read("timings.tsv")),
#'   bench_read("sites.tsv"))
fig_bench_scaling <- function(cells, sites) {
  if (is.null(cells) || is.null(sites)) {
    return(placeholder_fig("Scaling with sample size", "results pending"))
  }
  d <- cells |>
    dplyr::filter(
      startsWith(dataset, "scale_"), stat == "ihs", phasing == "phased",
      tool %in% c("tidygensel", "gensel", "selscan3")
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

#' Time per core against the mean extension
#'
#' @return a ggplot, or a placeholder if there are no results yet.
#' @examples
#' fig_bench_extension()
fig_bench_extension <- function() {
  timings <- bench_read("extension_timings.tsv")
  tbar <- bench_read("extension_tbar.tsv")
  if (is.null(timings) || is.null(tbar)) {
    return(placeholder_fig("Cost against extension", "results pending"))
  }
  d <- timings |>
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
