# Check that the outputs of the re-timing (run_retime.sh) are identical to
# those of the December 2026 benchmark, after the map rerun: the faster
# kernel (tidygensel #12) and gensel's new VCF reader must not change any
# result.
#
# Usage: Rscript compare_retime.R <old out dir> <new out dir> <report.tsv>
#   (the out/ directories of the two runs, holding tidygensel/<tag>.rds and
#   gensel/<tag>.<stat>.tsv)
#
# tidygensel: the kept result of each cell (<tag>.rds, not scratch.*), as a
# data frame, must be identical() to the old one. gensel: each output file
# must have the same bytes (md5). One row per output in the report; the
# script fails if any differs or has no counterpart.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("usage: compare_retime.R <old out dir> <new out dir> <report.tsv>",
    call. = FALSE)
}
old_dir <- args[1]
new_dir <- args[2]

compare_tool <- function(tool, pattern, same) {
  new <- list.files(file.path(new_dir, tool), pattern = pattern)
  new <- new[!startsWith(new, "scratch.")]
  if (!length(new)) {
    return(NULL)
  }
  old <- file.path(old_dir, tool, new)
  verdict <- vapply(seq_along(new), function(i) {
    # the results do not depend on the number of threads: a cell at a thread
    # count the old run did not time is compared with its 1-thread output
    vs <- ""
    if (!file.exists(old[i])) {
      old[i] <- sub("\\.t[0-9]+\\.", ".t1.", old[i])
      vs <- " (vs t1)"
    }
    if (!file.exists(old[i])) {
      return("no old output")
    }
    ok <- same(old[i], file.path(new_dir, tool, new[i]))
    if (ok) paste0("identical", vs) else "DIFFERENT"
  }, character(1))
  data.frame(tool = tool, output = new, verdict = verdict)
}

# With integer locus names (retime4: names_as_int = TRUE) the `name` column
# holds the index of each locus in the VCF instead of its ID, so it is left
# out of the comparison; every other column (chromosome and position
# included, which identify the loci) must be identical.
same_rds <- function(a, b) {
  old <- as.data.frame(readRDS(a))
  new <- as.data.frame(readRDS(b))
  if ("name" %in% names(new) && is.integer(new$name) &&
        is.character(old$name)) {
    old$name <- NULL
    new$name <- NULL
  }
  identical(old, new)
}
same_bytes <- function(a, b) {
  identical(unname(tools::md5sum(a)), unname(tools::md5sum(b)))
}

report <- rbind(
  compare_tool("tidygensel", "\\.rds$", same_rds),
  compare_tool("gensel", "\\.tsv$", same_bytes)
)
utils::write.table(report, args[3], sep = "\t", quote = FALSE,
  row.names = FALSE)
print(table(report$tool, report$verdict))
if (!all(startsWith(report$verdict, "identical"))) {
  n_bad <- sum(!startsWith(report$verdict, "identical"))
  stop(n_bad, " outputs differ or have no counterpart (see ", args[3], ")",
    call. = FALSE)
}
