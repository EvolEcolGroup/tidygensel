# Figure 4 of the manuscript: total time of the five programs on the two
# small windows, the only data on which rehh and hapbin were timed.

suppressPackageStartupMessages(library(ggplot2))

# one row per panel: the analysis and the title of the panel
win_panels <- data.frame(
  dataset = c("chr19_small", "xp_chr1_small"),
  stat = c("ihs", "xpehh"),
  panel = c("A. iHS, chr19 (5 Mb window)", "B. XP-EHH, chr1 (50 Mb window)")
)

# programs from the top row to the bottom row, with the start of their
# label
win_labels <- c(tidygensel = "tidygensel", gensel = "gensel",
  selscan3 = "selscan v", hapbin = "hapbin ", rehh = "rehh ")
win_versioned <- c("selscan3", "hapbin", "rehh")

win_col <- c(gensel = "#F8766D", selscan3 = "#00BA38", tidygensel = "#619CFF",
  hapbin = "grey35", rehh = "yellow3") # colours of the programs in win_labels, in the order of win_labels"

win_breaks <- c(0.1, 1, 10, 100, 1000) # ticks of the time axis (s)

# Phased runs of the windows at the given thread counts, with the panel of
# each window and the label of each program (first program on top)
window_times_data <- function(cells, threads) {
  d <- merge(cells, win_panels, by = c("dataset", "stat"))
  d <- d[d$phasing == "phased" & d$tool %in% names(win_labels) &
    d$threads %in% threads, ]
  d$tool <- as.character(d$tool)
  d <- d[order(match(d$tool, names(win_labels))), ]
  d$panel <- factor(d$panel, levels = win_panels$panel)
  d$program <- paste0(win_labels[d$tool],
    ifelse(d$tool %in% win_versioned, as.character(d$version), ""))
  # a discrete y axis puts its first level at the bottom
  d$program <- factor(d$program, levels = rev(unique(d$program)))
  d
}

theme_windows <- function() {
  theme_minimal(base_size = 9) +
    theme(
      panel.grid.minor = element_blank(),
      panel.spacing.x = unit(1.5, "lines")
    )
}

plot_window_times <- function(cells, threads = c(1, 8)) {
  pending <- placeholder_fig("Total time on the small windows",
    "results pending")
  if (is.null(cells)) return(pending)
  d <- window_times_data(cells, threads)
  if (nrow(d) == 0) return(pending)
  ggplot(d, aes(total_s, program, colour = tool)) +
    geom_line(aes(group = program), linewidth = 0.4) +
    # a white disc hides the segment under each point
    geom_point(colour = "white", size = 1.8) +
    geom_point(aes(shape = factor(threads)), size = 1.8, stroke = 0.6) +
    # open circle for the smaller thread count, filled for the larger
    scale_shape_manual(values = setNames(c(1, 19), sort(threads))) +
    scale_colour_manual(values = win_col, guide = "none") +
    scale_x_log10(breaks = win_breaks,
      labels = prettyNum(win_breaks, big.mark = ",", scientific = FALSE),
      limits = range(c(win_breaks, d$total_s))) +
    facet_wrap(~panel) +
    labs(x = "total time (s, log scale)", y = NULL, shape = "threads") +
    theme_windows()
}
