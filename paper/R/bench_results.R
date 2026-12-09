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
# one-thread selscan cell is "not run" by design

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
      selscan_note <- if (th == 1) "not run" else "–"
      rows[[length(rows) + 1]] <- data.frame(
        Analysis = a$label, Threads = th,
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

#' Numbers quoted in the text of the results
#'
#' @param cells the output of [bench_cells()].
#' @param timings the timings table (`timings.tsv`).
#' @return a named list of formatted numbers ("–" when missing).
#' @examples
#' bench_numbers(bench_cells(bench_read("timings.tsv")),
#'   bench_read("timings.tsv"))
bench_numbers <- function(cells, timings) {
  if (is.null(cells)) {
    return(list())
  }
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
  # time of selscan divided by that of a tool, over the cells both ran:
  # scan times (reading the input left out), or whole runs (total_s; for
  # tidygensel, with `import = TRUE`, plus the one-off import of the VCF
  # file into a gen_tibble)
  k <- c("dataset", "stat", "phasing", "threads")
  is_import <- timings$tool == "tidygensel" & timings$stat == "build" &
    timings$status == "ok"
  import_s <- tapply(
    timings$wall_s[is_import], timings$dataset[is_import], min
  )
  # the speed summaries cover the analyses that are a real challenge: whole
  # chromosomes and samples of at least 100,000 haplotypes (the windows,
  # made so that rehh and hapbin can run, and the smaller samples of the
  # scaling series, which take selscan seconds, are in the tables only)
  headline <- c(
    "chr1", "chr6", "chr10", "chr19", "xp_chr1",
    "sim_sweep", "sim_neutral", "scale_100k", "scale_500k"
  )
  ratios <- function(tool_id, th, what = "scan_s", import = FALSE) {
    in_set <- cells$dataset %in% headline & cells$threads == th
    ss <- cells[cells$tool == "selscan3" & in_set, c(k, what)]
    tg <- cells[cells$tool == tool_id & in_set, c(k, what)]
    m <- merge(ss, tg, by = k, suffixes = c("_ss", "_tool"))
    tool_s <- m[[paste0(what, "_tool")]]
    if (import) {
      tool_s <- tool_s + import_s[as.character(m$dataset)]
    }
    stats::setNames(
      m[[paste0(what, "_ss")]] / tool_s,
      m$dataset
    )
  }
  speedups <- function(tool_id, th) ratios(tool_id, th)
  tg16 <- speedups("tidygensel", 16)
  gs16 <- speedups("gensel", 16)
  tg16_run <- ratios("tidygensel", 16, "total_s")
  tg16_once <- ratios("tidygensel", 16, "total_s", import = TRUE)
  gs16_run <- ratios("gensel", 16, "total_s")
  real_chr <- c("chr19", "chr10", "chr6", "chr1")
  gs16_real <- gs16_run[names(gs16_run) %in% real_chr]
  # the time a tool spends outside its scan (mostly reading the VCF file)
  read_s <- function(tool_id, dataset_id) {
    get(tool_id, dataset_id, "ihs", "phased", 16, "total_s") -
      get(tool_id, dataset_id, "ihs", "phased", 16)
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
  is_build <- timings$tool == "tidygensel" & timings$stat == "build" &
    timings$status == "ok" & timings$dataset == "chr19"
  build <- timings$wall_s[is_build]
  is_c19 <- timings$dataset == "chr19" & timings$stat == "ihs" &
    timings$phasing == "phased"
  # largest allocated memory of a tool on a dataset, in GB
  mem <- function(tool_id, dataset_id) {
    x <- cells$memory_gb[cells$tool == tool_id & cells$dataset == dataset_id]
    if (length(x)) sprintf("%.1f", max(x)) else "–"
  }
  c19 <- function(tool_id, th) get(tool_id, "chr19", "ihs", "phased", th)
  list(
    c19_loci = format(max(timings$n_scored[is_c19], na.rm = TRUE),
      big.mark = ","
    ),
    c19_tg1 = bench_time(c19("tidygensel", 1)),
    c19_tg16 = bench_time(c19("tidygensel", 16)),
    c19_ss1 = bench_time(c19("selscan3", 1)),
    c19_ss16 = bench_time(c19("selscan3", 16)),
    c19_x1 = times(c19("selscan3", 1) / c19("tidygensel", 1)),
    c19_x16 = times(c19("selscan3", 16) / c19("tidygensel", 16)),
    c19_gs16 = bench_time(c19("gensel", 16)),
    c19_gs_total = bench_time(
      get("gensel", "chr19", "ihs", "phased", 16, "total_s")
    ),
    c19_build = bench_time(if (length(build)) min(build) else NA),
    n16 = length(tg16),
    tg16_min = times(min(tg16)), tg16_max = times(max(tg16)),
    tg16_med = times(stats::median(tg16)),
    gs16_min = times(min(gs16)), gs16_max = times(max(gs16)),
    gs16_med = times(stats::median(gs16)),
    sw_ss16 = bench_time(get("selscan3", "sim_sweep", "ihs", "phased", 16)),
    sw_tg16 = bench_time(get("tidygensel", "sim_sweep", "ihs", "phased", 16)),
    small_min = times(min(small_slow)), small_max = times(max(small_slow)),
    mem_tg = mem("tidygensel", "chr1"), mem_ss = mem("selscan3", "chr1"),
    mem_gs = mem("gensel", "chr1"),
    nn_mem_tg = mem("tidygensel", "sim_neutral"),
    nn_mem_ss = mem("selscan3", "sim_neutral"),
    nn_mem_gs = mem("gensel", "sim_neutral"),
    nn_tg16 = bench_time(get("tidygensel", "sim_neutral", "ihs", "phased", 16)),
    nn_ss16 = bench_time(get("selscan3", "sim_neutral", "ihs", "phased", 16)),
    c1_tg16 = bench_time(get("tidygensel", "chr1", "ihs", "phased", 16)),
    c1_ss16 = bench_time(get("selscan3", "chr1", "ihs", "phased", 16)),
    # whole runs, with 16 threads
    run16_min = times1(min(tg16_run)), run16_max = times1(max(tg16_run)),
    run16_med = times1(stats::median(tg16_run)),
    once16_min = times1(min(tg16_once)), once16_max = times1(max(tg16_once)),
    once16_med = times1(stats::median(tg16_once)),
    once16_slower = sum(tg16_once < 1),
    once16_slower_windows = all(
      grepl("_small$", names(tg16_once)[tg16_once < 1])
    ),
    gsrun16_min = times1(min(gs16_run)), gsrun16_max = times1(max(gs16_run)),
    gsrun16_med = times1(stats::median(gs16_run)),
    n_real16 = length(gs16_real),
    gs_real_slower = sum(gs16_real < 1),
    c19_ss16_total = bench_time(
      get("selscan3", "chr19", "ihs", "phased", 16, "total_s")
    ),
    c19_tg16_total = bench_time(
      get("tidygensel", "chr19", "ihs", "phased", 16, "total_s")
    ),
    c19_ss_read = bench_time(read_s("selscan3", "chr19")),
    c19_gs_read = bench_time(read_s("gensel", "chr19")),
    c1_ss_read = bench_time(read_s("selscan3", "chr1")),
    c1_gs_read = bench_time(read_s("gensel", "chr1")),
    c1_build = bench_time(import_s[["chr1"]])
  )
}
