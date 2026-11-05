# 03 - Build the selscan map file of each filtered dataset by interpolating a
# GRCh38 genetic map onto the variant positions.
#
# Usage: Rscript 03_genetic_map.R <sites.tsv> <map dir> <chromosome> <out.map>
#        Rscript 03_genetic_map.R --all          (every dataset of the profile,
#                                                 reading config.sh)
#
# Input:
#   <sites.tsv>  three columns (chrom, position, id), one row per site of the
#                filtered VCF, in file order (written by 02_filter.sh).
#   <map dir>    $RAW_DIR/gmap_beagle (PLINK format: chr, id, cM, bp) or
#                $RAW_DIR/gmap_shapeit (SHAPEIT b38: pos, chr, cM, header).
# Output:
#   <out.map>    selscan's map format, one line per site, space separated:
#                  <chr> <locus id> <genetic position, cM> <physical position>
#                This same file is read by 06_run_tidygensel.R to fill the
#                `genetic_dist` column of the gen_tibble, so selscan and
#                tidygensel integrate over exactly the same distances.
#
# Interpolation. The public maps give cM at a few hundred thousand anchor
# positions; a variant between two anchors gets the linear interpolation of
# their cM (constant recombination rate within an interval, which is what the
# map itself assumes). Variants outside the range of the map (telomeric and
# centromeric ends) are extrapolated with the chromosome's average rate
# (total cM / span in bp) rather than held constant: a constant value would
# give consecutive loci a genetic distance of 0, and every core in that region
# an integral of 0. The result is checked to be non-decreasing, which both
# selscan (it refuses a decreasing genetic position) and tidygensel require.

suppressWarnings(suppressMessages({
  has_dt <- requireNamespace("data.table", quietly = TRUE)
}))

read_tsv <- function(path, col.names) {
  if (has_dt) {
    as.data.frame(data.table::fread(path, header = FALSE, col.names = col.names))
  } else {
    utils::read.table(path, header = FALSE, col.names = col.names,
      stringsAsFactors = FALSE)
  }
}

write_map <- function(df, path) {
  if (has_dt) {
    data.table::fwrite(df, path, sep = " ", col.names = FALSE, quote = FALSE)
  } else {
    utils::write.table(df, path, sep = " ", col.names = FALSE,
      row.names = FALSE, quote = FALSE)
  }
}

# strip a leading "chr" and return the bare chromosome name
bare_chrom <- function(x) sub("^chr", "", as.character(x))

# Find the map file of one chromosome in `dir` (either layout).
#
# plink.GRCh38.map.zip holds two copies of every chromosome, which differ only
# in how they name it: plink.chr19.GRCh38.map says "19" in column 1 and
# plink.chrchr19.GRCh38.map says "chr19". The anchors are the same, and only
# the positions and the cM are read here, so either will do; "chr<N>" preceded
# by a letter is dropped so that chromosome 19 does not match chrchr19 as well.
find_map_file <- function(dir, chrom) {
  cc <- bare_chrom(chrom)
  files <- list.files(dir, full.names = TRUE)
  # Beagle:  plink.chr<N>.GRCh38.map ; SHAPEIT: chr<N>.b38.gmap.gz
  pat <- paste0("(^|[^A-Za-z0-9])chr", cc, "([^0-9]|$)")
  hit <- files[grepl(pat, basename(files))]
  if (!length(hit)) {
    pat2 <- paste0("(^|[^A-Za-z0-9])", cc, "([^0-9]|$)")
    hit <- files[grepl(pat2, basename(files))]
  }
  if (!length(hit)) {
    stop("no genetic map file for chromosome ", chrom, " in ", dir,
      "\n  files there: ", paste(utils::head(basename(files), 5), collapse = ", "),
      call. = FALSE)
  }
  if (length(hit) > 1) {
    stop("several candidate map files for chromosome ", chrom, ": ",
      paste(basename(hit), collapse = ", "), call. = FALSE)
  }
  hit
}

# Read an anchor map as a data frame with columns bp and cM.
read_gmap <- function(path) {
  first <- readLines(path, n = 1L)
  fields <- strsplit(trimws(first), "[ \t]+")[[1]]
  if (grepl("^(pos|position|chr)$", tolower(fields[1]))) {
    # SHAPEIT b38: header "pos chr cM"
    d <- if (has_dt) {
      as.data.frame(data.table::fread(path))
    } else {
      utils::read.table(path, header = TRUE, stringsAsFactors = FALSE)
    }
    nm <- tolower(names(d))
    bp <- d[[which(nm %in% c("pos", "position"))[1]]]
    cm <- d[[which(nm %in% c("cm", "cm_pos", "gpos"))[1]]]
  } else {
    # PLINK .map: chr, id, cM, bp
    d <- read_tsv(path, c("chr", "id", "cM", "bp"))
    bp <- d$bp
    cm <- d$cM
  }
  if (is.null(bp) || is.null(cm)) {
    stop("could not find the position and cM columns in ", path, call. = FALSE)
  }
  d <- data.frame(bp = as.numeric(bp), cM = as.numeric(cm))
  d <- d[is.finite(d$bp) & is.finite(d$cM), , drop = FALSE]
  d <- d[order(d$bp), , drop = FALSE]
  # one cM per position (anchors are occasionally duplicated)
  if (anyDuplicated(d$bp)) {
    d <- stats::aggregate(cM ~ bp, data = d, FUN = max)
    d <- d[order(d$bp), , drop = FALSE]
  }
  # a map must be non-decreasing
  d$cM <- cummax(d$cM)
  d
}

interpolate_cM <- function(pos, anchors) {
  n <- nrow(anchors)
  if (n < 2) stop("the genetic map has fewer than 2 anchors", call. = FALSE)
  span <- anchors$bp[n] - anchors$bp[1]
  rate <- if (span > 0) (anchors$cM[n] - anchors$cM[1]) / span else 1e-6
  if (!is.finite(rate) || rate <= 0) rate <- 1e-6 # 1 cM per Mb
  cm <- stats::approx(anchors$bp, anchors$cM, xout = pos, rule = 1)$y
  below <- pos < anchors$bp[1]
  above <- pos > anchors$bp[n]
  cm[below] <- anchors$cM[1] - (anchors$bp[1] - pos[below]) * rate
  cm[above] <- anchors$cM[n] + (pos[above] - anchors$bp[n]) * rate
  list(cM = cm, n_below = sum(below), n_above = sum(above), rate = rate)
}

build_map <- function(sites_file, map_dir, chrom, out_file) {
  sites <- read_tsv(sites_file, c("chrom", "pos", "id"))
  sites$pos <- as.numeric(sites$pos)
  if (is.unsorted(sites$pos)) {
    stop("positions in ", sites_file, " are not sorted", call. = FALSE)
  }
  anchors <- read_gmap(find_map_file(map_dir, chrom))
  int <- interpolate_cM(sites$pos, anchors)
  cm <- cummax(int$cM) # guard against rounding in approx()
  # extrapolating before the first anchor can give negative positions; shift
  # the map so that it starts at 0 (only differences are ever used, by either
  # tool, so this changes no result)
  if (cm[1] < 0) cm <- cm - cm[1]
  out <- data.frame(
    chr = bare_chrom(sites$chrom),
    id = sites$id,
    cM = format(cm, digits = 12, scientific = FALSE, trim = TRUE),
    pos = format(sites$pos, scientific = FALSE, trim = TRUE)
  )
  write_map(out, out_file)
  message(sprintf(
    "%s: %d sites, %.4f-%.4f cM (%d before and %d after the map, extrapolated at %.3g cM/Mb)",
    basename(out_file), nrow(sites), min(cm), max(cm), int$n_below, int$n_above,
    int$rate * 1e6
  ))
  invisible(out)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 4 && args[1] != "--all") {
  build_map(args[1], args[2], args[3], args[4])
} else if (length(args) >= 1 && args[1] == "--all") {
  # driven by the Makefile: config.sh exports the directories
  filt <- Sys.getenv("FILT_DIR")
  raw <- Sys.getenv("RAW_DIR")
  src <- Sys.getenv("GMAP_SOURCE", "beagle")
  if (!nzchar(filt) || !nzchar(raw)) {
    stop("--all needs FILT_DIR and RAW_DIR in the environment", call. = FALSE)
  }
  map_dir <- file.path(raw, paste0("gmap_", src))
  todo <- Sys.getenv("BENCH_DATASETS")
  todo <- if (nzchar(todo)) strsplit(todo, "[ ,]+")[[1]] else character(0)
  for (name in todo) {
    sites <- file.path(filt, paste0(name, ".sites.tsv"))
    if (!file.exists(sites)) {
      message("no sites file for ", name, " (skipping)")
      next
    }
    chrom <- scan(sites, what = "", nmax = 1, quiet = TRUE)
    build_map(sites, map_dir, chrom, file.path(filt, paste0(name, ".map")))
  }
} else {
  stop("usage: 03_genetic_map.R <sites.tsv> <map dir> <chrom> <out.map> | --all",
    call. = FALSE)
}
