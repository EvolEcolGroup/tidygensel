# 05c - Run rehh (CRAN package, version 3.x) on the filtered datasets,
# timing every run in its own R process under `/usr/bin/time -v`, as the
# selscan 2.1 paper did ("rehh2").
#
# Usage:
#   Rscript 05c_run_rehh.R [dataset ...]
#   Rscript 05c_run_rehh.R self-test <dir with pop.unphased.vcf / xp*.vcf>
#   Rscript 05c_run_rehh.R --worker <args...>          (internal)
#
# rehh implements iHS and XP-EHH, for phased data and, with
# scan_hh(phased = FALSE), for unphased data (its own definition: EHH among
# the individuals homozygous for the core allele, which is not selscan 2.0's
# multilocus genotype statistic). No nSL, no iHH12. It runs the cells of
# GRID_rehh (default "small": the small datasets of the all-tools
# comparison; "paper": Tables 2, 4 and 5 of the paper, where rehh finished
# within 48 hours), REPS_rehh times (1), each run capped at TIME_LIMIT_rehh
# (4 hours by default; plan.md section 7.3).
#
# Each run is the whole of what a rehh user does, as in the paper (section
# S5): data2haplohh() reads the VCF (timed as `load_s`), scan_hh() integrates
# EHH, and ihh2ihs() or ies2xpehh() makes the score (together `inner_s`).
#
# Parameters, and how they map onto selscan's (plan.md section 4):
#   limehh = limehhs = P_CUTOFF            --cutoff
#   data2haplohh(min_maf = P_MAF)          --maf with --skip-low-freq: removes
#                                          low frequency sites from the
#                                          haplotypes (rehh drops MAF <= 0.05,
#                                          selscan MAF < 0.05)
#   ihh2ihs(min_maf = P_MAF)               the cores (same <= vs <)
#   scalegap = P_GAP_SCALE                 --gap-scale (rehh caps the gap at
#                                          the scale; selscan multiplies the
#                                          distance by scale/gap: the same thing)
#   maxgap = P_MAX_GAP                     --max-gap
#   discard_integration_at_border = !trunc --trunc-ok
#   lower_ehh_y_bound = 0                  selscan integrates EHH down to 0;
#   lower_ehhs_y_bound = 0                 rehh, by default, only above limehh
#   interpolate = TRUE (default)           trapezoids between markers, as selscan
#   polarized = TRUE, polarize_vcf = FALSE REF = ancestral (0), ALT = derived
#                                          (1), as selscan's 0/1
#   no equivalent of --max-extend (1 Mb):  rehh extends until EHH decays, a
#                                          gap or the chromosome end (mismatch)
#   positions: rehh has a single position column, the VCF's (bp), so it
#   always integrates over physical distance, whatever MAP_MODE is
#   (mismatch when MAP_MODE=genetic; none with MAP_MODE=physical, the
#   paper's --pmap). For XP-EHH there is no MAF filter, as for selscan.
#   data2haplohh(vcf_reader = REHH_VCF_READER): "data.table" (rehh's default)
#   or "vcfR" (the paper's); remove_multiple_markers = TRUE (the paper's).
#
# Outputs: $RES_DIR/out/rehh/<tag>.rds, a data frame with one row per scored
# marker: name, position, freq (of the ALT allele), ihh_ref and ihh_alt (iHS;
# rehh's IHH_A and IHH_D), or ies_a and ies_b (XP-EHH), rehh's unstandardised
# score (natural log, REF over ALT for iHS) and its standardised score.

bench_dir <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(dirname(f)) else getwd()
})
source(file.path(bench_dir, "lib", "bench.R"))
this_script <- file.path(bench_dir, "05c_run_rehh.R")

load_rehh <- function(cfg) {
  lib <- if (nzchar(cfg$REHH_LIB)) cfg$REHH_LIB else NULL
  suppressPackageStartupMessages(library(rehh, lib.loc = lib))
  message("rehh ", utils::packageVersion("rehh", lib.loc = lib))
}

# ---------------------------------------------------------------- the worker
read_haplohh <- function(cfg, vcf, min_maf) {
  rehh::data2haplohh(
    hap_file = vcf, polarize_vcf = FALSE, min_maf = min_maf,
    vcf_reader = cfg$REHH_VCF_READER, remove_multiple_markers = TRUE,
    verbose = FALSE
  )
}

scan <- function(cfg, hh, phased, trunc, threads) {
  rehh::scan_hh(hh,
    limehh = num(cfg$P_CUTOFF), limehhs = num(cfg$P_CUTOFF),
    phased = phased, polarized = TRUE,
    scalegap = num(cfg$P_GAP_SCALE), maxgap = num(cfg$P_MAX_GAP),
    discard_integration_at_border = !trunc,
    lower_ehh_y_bound = 0, lower_ehhs_y_bound = 0,
    interpolate = TRUE, threads = threads
  )
}

# The marker names of a scan_hh() result (rownames, or a NAME column).
marker_names <- function(s) {
  if ("NAME" %in% names(s)) as.character(s$NAME) else rownames(s)
}

worker <- function(cfg, stat, phased, threads, trunc, out_rds, vcf_a,
                   vcf_b = NA) {
  load_rehh(cfg)
  t0 <- proc.time()[["elapsed"]]
  if (stat == "ihs") {
    hh <- read_haplohh(cfg, vcf_a, num(cfg$P_MAF))
    t_load <- proc.time()[["elapsed"]] - t0
    t1 <- proc.time()[["elapsed"]]
    s <- scan(cfg, hh, phased, trunc, threads)
    std <- rehh::ihh2ihs(s, min_maf = num(cfg$P_MAF), freqbin = 0.025,
      verbose = FALSE)$ihs
    t_inner <- proc.time()[["elapsed"]] - t1
    out <- data.frame(name = marker_names(s), position = s$POSITION,
      freq = s$FREQ_D, ihh_ref = s$IHH_A, ihh_alt = s$IHH_D,
      stringsAsFactors = FALSE)
    out$score_unstd <- log(out$ihh_ref / out$ihh_alt)
    out$score_std <- std$IHS[match(out$name, marker_names(std))]
    out <- out[!is.na(out$score_std), , drop = FALSE]
  } else if (stat == "xpehh") {
    hh_a <- read_haplohh(cfg, vcf_a, NA)
    hh_b <- read_haplohh(cfg, vcf_b, NA)
    t_load <- proc.time()[["elapsed"]] - t0
    t1 <- proc.time()[["elapsed"]]
    s_a <- scan(cfg, hh_a, phased, trunc, threads)
    s_b <- scan(cfg, hh_b, phased, trunc, threads)
    xp <- rehh::ies2xpehh(s_a, s_b, popname1 = "a", popname2 = "b",
      standardize = TRUE, verbose = FALSE)
    t_inner <- proc.time()[["elapsed"]] - t1
    nm <- marker_names(s_a)
    out <- data.frame(name = nm, position = s_a$POSITION,
      ies_a = s_a$IES, ies_b = s_b$IES[match(nm, marker_names(s_b))],
      stringsAsFactors = FALSE)
    out$score_unstd <- log(out$ies_a / out$ies_b)
    out$score_std <- xp[[grep("^XPEHH", names(xp))[1]]][match(nm, marker_names(xp))]
    out <- out[is.finite(out$score_unstd), , drop = FALSE]
  } else {
    stop("rehh does not implement ", stat, call. = FALSE)
  }
  saveRDS(out, out_rds, compress = FALSE)
  cat(sprintf("RESULT\t%.3f\t%.3f\t%d\n", t_load, t_inner, nrow(out)))
}

# ---------------------------------------------------------------- the driver
driver <- function(cfg, names = NULL) {
  # every run is capped at rehh's own limit (read by lib/run_timed.sh)
  if (nzchar(cfg$TIME_LIMIT_rehh)) Sys.setenv(TIME_LIMIT_S = cfg$TIME_LIMIT_rehh)
  ds_all <- utils::read.delim(file.path(bench_dir, "datasets.tsv"),
    comment.char = "#", stringsAsFactors = FALSE)
  cells <- grid_cells("rehh", names)
  version <- pkg_version("rehh", cfg$REHH_LIB)
  dir <- out_dir_of(cfg, "rehh")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  trunc <- cfg$P_TRUNC_OK
  for (i in seq_len(nrow(cells))) {
    name <- cells$dataset[i]
    stat <- cells$stat[i]
    samples <- ds_all[ds_all[[1]] == name, 5][1]
    vcfs <- if (stat == "xpehh") {
      pops <- strsplit(samples, ",")[[1]]
      file.path(cfg$FILT_DIR, paste0(name, ".", pops, ".vcf.gz"))
    } else {
      file.path(cfg$FILT_DIR, paste0(name, ".vcf.gz"))
    }
    for (rep in seq_len(reps_of(cfg, "rehh"))) {
      tag <- run_tag(name, stat, cells$phasing[i], trunc, cells$threads[i])
      out_rds <- file.path(dir, paste0(if (rep == 1) tag else paste0("scratch.", tag), ".rds"))
      timefile <- file.path(cfg$LOG_DIR, sprintf("rehh.%s.r%d.time", tag, rep))
      message("rehh ", tag, " rep ", rep)
      res <- run_worker(cfg, this_script, tag, timefile,
        c(stat, cells$phasing[i], cells$threads[i], trunc, out_rds, vcfs))
      record_worker(cfg, "timing", "rehh", version, name, stat,
        cells$phasing[i], cells$threads[i], rep, trunc, res, timefile, out_rds)
    }
  }
}

# Self test: rehh on the small VCFs of data-raw/selscan/prepare_inputs.R
# (selscan's example data written as VCF), iHS and XP-EHH, phased.
self_test <- function(cfg, dir) {
  ph <- function(f, to) { # the unphased example VCFs, written as phased
    x <- readLines(f)
    body <- !startsWith(x, "#")
    x[body] <- gsub("/", "|", x[body], fixed = TRUE)
    writeLines(x, to)
    to
  }
  out <- file.path(dir, "rehh_selftest")
  dir.create(out, showWarnings = FALSE)
  pop <- ph(file.path(dir, "pop.unphased.vcf"), file.path(out, "pop.vcf"))
  xp1 <- ph(file.path(dir, "xp1.unphased.vcf"), file.path(out, "xp1.vcf"))
  xp2 <- ph(file.path(dir, "xp2.unphased.vcf"), file.path(out, "xp2.vcf"))
  for (phased in c(TRUE, FALSE)) {
    tag <- if (phased) "phased" else "unphased"
    worker(cfg, "ihs", phased, 1L, TRUE, file.path(out, paste0("ihs.", tag, ".rds")), pop)
    worker(cfg, "xpehh", phased, 1L, TRUE, file.path(out, paste0("xpehh.", tag, ".rds")), xp1, xp2)
  }
}

args <- commandArgs(trailingOnly = TRUE)
cfg <- read_config()
if (length(args) && args[1] == "--worker") {
  a <- args[-1]
  worker(cfg, stat = a[1], phased = a[2] == "phased",
    threads = as.integer(a[3]), trunc = a[4] == "1", out_rds = a[5],
    vcf_a = a[6], vcf_b = if (length(a) >= 7) a[7] else NA)
} else if (length(args) && args[1] == "self-test") {
  self_test(cfg, args[2])
} else {
  driver(cfg, if (length(args)) args else NULL)
}
