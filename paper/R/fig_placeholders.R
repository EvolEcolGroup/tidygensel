# Placeholders for the figures of the formal benchmark (paper/benchmark/).
# They contain no data: each is a framed box describing the planned figure,
# so that the layout and numbering of the manuscript are fixed while the
# benchmark runs. Replace each call with the real figure code.

suppressPackageStartupMessages(library(ggplot2))

placeholder_fig <- function(title, lines) {
  txt <- paste(c(title, "", lines), collapse = "\n")
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1, fill = "#fbfaf7",
      colour = "#b9b8b1", linetype = "22", linewidth = 0.5) +
    annotate("text", x = 0.5, y = 0.5, label = txt, size = 3.1,
      colour = "#52514e", lineheight = 1.15) +
    annotate("text", x = 0.02, y = 0.97, label = "PLACEHOLDER: no data",
      hjust = 0, vjust = 1, size = 2.8, fontface = "bold", colour = "#e34948") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()
}
