# Compare the outputs of selscan v3.2.0 (selscan32; its default --algorithm
# pbwt is tidygensel's) with those of selscan v3.1.0 (selscan3, the classic
# algorithm) on the same cells. selscan's release notes say that the scores
# are the same "except that the last printed digit can differ".
#
# Usage: Rscript compare_selscan.R <new dir> <report.tsv> <old dir> ...
#   <new dir>  the outputs of selscan32 (<tag>.<stat>.out; scratch.* left out)
#   <old dir>  directories with the outputs of selscan3, searched in order:
#              first for the same file name, then for the same cell at any
#              thread count (the results do not depend on the threads)
#
# One row per output: the old file it was compared with, whether the bytes
# are identical, the number of lines, of loci in either file only, of
# differing values, and the largest absolute and relative difference over
# the numeric columns. Lines of the two files are matched by their locus id
# and position. The script fails if a file has no counterpart, if the loci
# differ, or if a value differs by more than 1e-5 relative to the value
# (selscan prints six significant digits) and by more than 1e-6 absolute.
# The absolute bound is for scores close to zero: an XP score is the log of
# a ratio of two integrals, so its absolute precision is that of the
# integrals (about 1e-6), and a score of the order of 1e-7 (two almost
# equal integrals, e.g. unphased XP-EHH on xp_chr1) can differ by 6e-5
# relative while differing by 3e-11.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("usage: compare_selscan.R <new dir> <report.tsv> <old dir> ...",
    call. = FALSE
  )
}
new_dir <- args[1]
report_file <- args[2]
old_dirs <- args[-(1:2)]

#' Find the selscan v3.1.0 output of the same cell
#'
#' @param file The name of a selscan32 output, `<tag>.<stat>.out`.
#' @return The path of the old output, or NA if there is none.
#' @examples
#' find_old("chr19.ihs.phased.tr1.t8.ihs.out")
find_old <- function(file) {
  same <- file.path(old_dirs, file)
  if (any(file.exists(same))) {
    return(same[file.exists(same)][1])
  }
  # the same cell at any thread count
  cell_of <- function(f) sub("\\.t[0-9]+\\.", ".t*.", f)
  for (d in old_dirs) {
    hits <- list.files(d, pattern = "\\.out$")
    hits <- hits[!startsWith(hits, "scratch.") & cell_of(hits) == cell_of(file)]
    if (length(hits)) {
      return(file.path(d, hits[1]))
    }
  }
  NA_character_
}

#' Read a selscan output
#'
#' @param path The path of a `.out` file (v3 writes a header).
#' @return A data frame with a column `key` (id and position).
#' @examples
#' read_out("chr19.ihs.phased.tr1.t8.ihs.out")
read_out <- function(path) {
  x <- utils::read.delim(path, colClasses = "character", check.names = FALSE)
  key_cols <- intersect(c("id", "pos"), names(x))
  x$key <- do.call(paste, c(x[key_cols], sep = "\r"))
  x
}

#' Compare one selscan32 output with its selscan3 counterpart
#'
#' @param file The name of the selscan32 output.
#' @return A one-row data frame for the report.
#' @examples
#' compare_one("chr19.ihs.phased.tr1.t8.ihs.out")
compare_one <- function(file) {
  new_path <- file.path(new_dir, file)
  old_path <- find_old(file)
  row <- data.frame(
    output = file, old = old_path, verdict = NA_character_,
    lines = NA_integer_, only_one = NA_integer_, differing = NA_integer_,
    max_abs_diff = NA_real_, max_rel_diff = NA_real_
  )
  if (is.na(old_path)) {
    row$verdict <- "no old output"
    return(row)
  }
  if (identical(
    unname(tools::md5sum(new_path)), unname(tools::md5sum(old_path))
  )) {
    row$verdict <- "identical"
    row$lines <- length(readLines(new_path)) - 1L
    row[c("only_one", "differing")] <- 0L
    row[c("max_abs_diff", "max_rel_diff")] <- 0
    return(row)
  }
  new <- read_out(new_path)
  old <- read_out(old_path)
  row$lines <- nrow(new)
  row$only_one <- length(union(
    setdiff(new$key, old$key), setdiff(old$key, new$key)
  ))
  both <- merge(new, old, by = "key", suffixes = c(".new", ".old"))
  value_cols <- setdiff(intersect(names(new), names(old)),
    c("key", "id", "pos", "chr")
  )
  differing <- 0L
  beyond <- 0L
  max_abs <- 0
  max_rel <- 0
  for (v in value_cols) {
    a <- both[[paste0(v, ".new")]]
    b <- both[[paste0(v, ".old")]]
    differs <- a != b
    differing <- differing + sum(differs)
    na <- suppressWarnings(as.numeric(a[differs]))
    nb <- suppressWarnings(as.numeric(b[differs]))
    if (any(differs)) {
      abs_diff <- abs(na - nb)
      rel_diff <- abs_diff / pmax(abs(na), abs(nb))
      max_abs <- max(max_abs, abs_diff, na.rm = TRUE)
      max_rel <- max(max_rel, rel_diff, na.rm = TRUE)
      within <- rel_diff <= 1e-5 | abs_diff <= 1e-6
      beyond <- beyond + sum(!within | is.na(within))
    }
  }
  row$differing <- differing
  row$max_abs_diff <- max_abs
  row$max_rel_diff <- max_rel
  row$verdict <- if (row$only_one > 0) {
    "DIFFERENT LOCI"
  } else if (beyond > 0) {
    "DIFFERENT"
  } else {
    "last digit"
  }
  row
}

files <- list.files(new_dir, pattern = "\\.out$")
files <- files[!startsWith(files, "scratch.")]
if (!length(files)) {
  stop("no selscan32 outputs in ", new_dir, call. = FALSE)
}
report <- do.call(rbind, lapply(files, compare_one))
utils::write.table(report, report_file,
  sep = "\t", quote = FALSE,
  row.names = FALSE, na = "NA"
)
print(table(report$verdict))
cat(
  "largest relative difference:",
  format(max(report$max_rel_diff, na.rm = TRUE), digits = 3), "\n"
)
bad <- !report$verdict %in% c("identical", "last digit")
if (any(bad)) {
  stop(sum(bad), " outputs differ, or have no counterpart (see ",
    report_file, ")",
    call. = FALSE
  )
}
