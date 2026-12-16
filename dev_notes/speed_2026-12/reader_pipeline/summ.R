# summary of abbin.sh output: medians (min-max) by name and threads
a <- commandArgs(TRUE); d <- read.delim(a[1])
f <- function(x) sprintf("%.2f (%.2f-%.2f)", median(x), min(x), max(x))
s <- do.call(rbind, lapply(split(d, list(d$threads, d$name), drop = TRUE), function(z)
  data.frame(name = z$name[1], threads = z$threads[1], n = nrow(z), wall = f(z$wall_s),
    read = f(z$read_s), scan = sprintf("%.2f", median(z$scan_s)),
    rss_mb = round(max(z$maxrss_kb) / 1024), identical = paste(unique(z$identical), collapse = ","))))
print(s[order(s$threads, s$name), ], row.names = FALSE)
