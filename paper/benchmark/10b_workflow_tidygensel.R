# 10b - The tidygensel steps of the workflows of 10_workflows.sh, which runs
# each in its own R process under run_timed (lib/common.sh), so that the
# whole run (starting R, loading the package and the data) is timed.
#
# Usage:
#   Rscript 10b_workflow_tidygensel.R build <vcf> <map> <groups.tsv> <backing> [n_cores]
#   Rscript 10b_workflow_tidygensel.R pop <file.gt> <stat> <threads>
#   Rscript 10b_workflow_tidygensel.R xp <file.gt> <stat> <threads> "<groups>"
#
# build  imports the VCF into a phased gen_tibble (as 06_run_tidygensel.R
#        build), with the genetic map and, from <groups.tsv> (id, population,
#        continental group), the columns `population` and `continent`.
# pop    one statistic (ihs, nsl) in each population: the gen_tibble grouped
#        by population, one call.
# xp     XP-EHH (or XP-nSL) between every pair of the continental groups
#        given (space separated), one call per pair, in one R process.
#
# Each prints "RESULT\t<load_s>\t<scan_s>\t<n_scored>": the time to load the
# gen_tibble (NA for build), that of the scans (the import for build) and the
# number of scored loci over all groups or pairs (of loci for build), and,
# for pop and xp, one line "GROUP\t<group or pair>\t<scan_s>\t<n_scored>" per
# population or pair. The results stay in R: users go on from them.
#
# tidygensel must be an installed (-O2) build: set TG_LIB (see
# 06_run_tidygensel.R).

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

elapsed <- function() proc.time()[["elapsed"]]

# ------------------------------------------------------------------- import
wf_build <- function(cfg, vcf, map_file, groups_file, backingfile,
                     n_cores = NULL) {
  load_tidygensel(cfg)
  groups <- utils::read.delim(groups_file, header = FALSE,
    col.names = c("id", "population", "continent"), stringsAsFactors = FALSE)
  t0 <- elapsed()
  x <- build_phased_gt(vcf,
    backingfile = backingfile, map_file = map_file,
    populations = groups[, c("id", "population")], quiet = TRUE,
    n_cores = n_cores
  )
  # the continental group of each individual (build_phased_gt() checked that
  # every individual has a row in the table)
  x$continent <- groups$continent[match(x$id, groups$id)]
  tidypopgen::gt_save(x, quiet = TRUE)
  cat(sprintf("RESULT\tNA\t%.3f\t%d\n", elapsed() - t0,
    nrow(tidypopgen::show_loci(x))))
}

# -------------------------------------------------------------------- scans
wf_pop <- function(cfg, gt_file, stat, n_cores) {
  load_tidygensel(cfg)
  t0 <- elapsed()
  x <- tidypopgen::gt_load(gt_file)
  t_load <- elapsed() - t0
  # every population in one call: tidygensel runs one task per population
  # and chromosome on the n_cores threads, and standardises within each
  # population
  cl <- scan_call(stat, dplyr::group_by(x, .data$population), TRUE, cfg,
    n_cores)
  t1 <- elapsed()
  res <- do.call(cl$fun, cl$args)
  t_scan <- elapsed() - t1
  n <- tapply(res$status == "ok", res$group, sum)
  for (g in names(n)) cat(sprintf("GROUP\t%s\tNA\t%d\n", g, n[[g]]))
  cat(sprintf("RESULT\t%.3f\t%.3f\t%d\n", t_load, t_scan, sum(n)))
}

wf_xp <- function(cfg, gt_file, stat, n_cores, groups) {
  load_tidygensel(cfg)
  t0 <- elapsed()
  x <- tidypopgen::gt_load(gt_file)
  t_load <- elapsed() - t0
  xg <- dplyr::group_by(x, .data$continent)
  # every pair, in the order of 10_workflows.sh pairs_of()
  pairs <- utils::combn(groups, 2)
  t_scan <- 0
  n_all <- 0
  for (k in seq_len(ncol(pairs))) {
    cl <- scan_call(stat, xg, TRUE, cfg, n_cores, pops = pairs[, k])
    t1 <- elapsed()
    res <- do.call(cl$fun, cl$args)
    t_pair <- elapsed() - t1
    n <- sum(res$status == "ok")
    cat(sprintf("GROUP\t%s-%s\t%.3f\t%d\n", pairs[1, k], pairs[2, k],
      t_pair, n))
    t_scan <- t_scan + t_pair
    n_all <- n_all + n
    rm(res)
  }
  cat(sprintf("RESULT\t%.3f\t%.3f\t%d\n", t_load, t_scan, n_all))
}

# --------------------------------------------------------------------- main
args <- commandArgs(trailingOnly = TRUE)
cfg <- read_config()
if (!length(args)) {
  stop("usage: 10b_workflow_tidygensel.R build|pop|xp ...", call. = FALSE)
}
switch(args[1],
  build = wf_build(cfg, args[2], args[3], args[4], args[5],
    n_cores = if (length(args) >= 6) as.integer(args[6]) else NULL),
  pop = wf_pop(cfg, args[2], args[3], as.integer(args[4])),
  xp = wf_xp(cfg, args[2], args[3], as.integer(args[4]),
    strsplit(trimws(args[5]), "[ ,]+")[[1]]),
  stop("unknown step ", args[1], call. = FALSE)
)
