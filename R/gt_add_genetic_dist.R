#' Add genetic distances from a genetic map file
#'
#' Fills the `genetic_dist` column of the loci table of a `gen_tibble` from a
#' genetic map in the four-column format of PLINK `.map` files, which
#' selscan and gensel also read: chromosome, locus name, genetic position (in
#' cM) and physical position (in bp), separated by spaces or tabs, one locus
#' per line. A `gen_tibble` read from a VCF file has no genetic distances
#' (they are all 0): add them with this function before computing statistics
#' on the genetic map (the default `map = "genetic"` of [loci_ihs()],
#' [loci_ihh12()] and [loci_xpehh()]).
#'
#' @details
#' Each locus of `.x` gets the genetic position of the line of the map with
#' the same chromosome and physical position; the names of the loci are not
#' used (they often differ between files, e.g. `.` in VCF files). As in
#' PLINK, a `chr` prefix of the chromosome names is ignored (in any case),
#' so that chromosome `chr19` of a VCF file matches chromosome `19` of a
#' map. Every locus must be in the map; the map may have other loci, in any
#' order.
#'
#' The genetic positions are converted from text with the C library's
#' `strtod()`, which returns the nearest double to each number, as selscan
#' and gensel do. R's own conversion (used by `as.numeric()`, `read.table()`
#' and `data.table::fread()`) is not always correctly rounded: it converts
#' through an 80-bit `long double` and then rounds to a double, and for
#' numbers that fall almost exactly halfway between two doubles this double
#' rounding can return the farther one, one unit in the last place away
#' (on x86-64 Linux, with R 4.5 and 4.6). This happens to about 0.03%
#' of the positions of a map interpolated to 10 decimal places. The
#' difference is far below the precision of any genetic map, but where the
#' map is nearly flat it changes the last digits of the integrals, and so of
#' scores such as XP-EHH, the logarithm of a ratio close to one. With the
#' map added by `gt_add_genetic_dist()`, tidygensel uses the same genetic
#' positions as selscan and gensel. (`gen_tibble()` also reads the genetic
#' distances of `.bim`, `.map` and `.snp` files with `strtod()` in the
#' development versions of tidypopgen from December 2026.)
#'
#' Empty lines and lines starting with `#` are skipped. Files compressed
#' with gzip, bzip2 or xz are read too.
#'
#' @param .x a `gen_tibble`.
#' @param map_file the path of the genetic map file.
#' @returns `.x`, with the `genetic_dist` column of its loci table (see
#'   [tidypopgen::show_loci()]) set to the genetic positions (in cM) of the
#'   map.
#' @seealso [loci_ihs()], [loci_ihh12()] and [loci_xpehh()], which use the
#'   `genetic_dist` column of the loci table.
#' @export
#' @examples
#' # write the map of the example data to a file
#' x <- example_phased_gt()
#' loci <- tidypopgen::show_loci(x)
#' map_file <- tempfile(fileext = ".map")
#' utils::write.table(
#'   loci[, c("chromosome", "name", "genetic_dist", "position")],
#'   map_file,
#'   quote = FALSE, row.names = FALSE, col.names = FALSE
#' )
#'
#' # remove the genetic distances, then add them back from the file
#' tidypopgen::show_loci(x)$genetic_dist <- 0
#' x <- gt_add_genetic_dist(x, map_file)
#' head(tidypopgen::show_loci(x))
gt_add_genetic_dist <- function(.x, map_file) {
  if (!inherits(.x, "gen_tbl")) {
    stop("`.x` should be a gen_tibble", call. = FALSE)
  }
  map <- read_genetic_map(map_file)
  loci <- tidypopgen::show_loci(.x)
  # a chromosome and position may be listed more than once, but only with
  # the same genetic position (chromosomes are compared without a "chr"
  # prefix, as in PLINK)
  map_keys <- data.frame(
    chromosome = strip_chr_prefix(map$chromosome),
    position = map$position
  )
  dup <- vctrs::vec_duplicate_detect(map_keys)
  if (any(dup)) {
    dup_map <- vctrs::vec_unique(data.frame(
      map_keys[dup, ],
      genetic_dist = map$genetic_dist[dup]
    ))
    conflict <- vctrs::vec_duplicate_detect(dup_map[, 1:2])
    if (any(conflict)) {
      first <- dup_map[which(conflict)[1], ]
      stop(
        "the map file gives different genetic positions to chromosome ",
        first$chromosome, ", position ", first$position,
        call. = FALSE
      )
    }
  }
  # the line of the map of each locus, by chromosome and position (the
  # chromosome of the loci table is a factor)
  i <- vctrs::vec_match(
    data.frame(
      chromosome = strip_chr_prefix(as.character(loci$chromosome)),
      position = as.integer(loci$position)
    ),
    map_keys
  )
  if (anyNA(i)) {
    first <- which(is.na(i))[1]
    stop(
      sum(is.na(i)), " loci of `.x` are not in the map file (the first is ",
      "on chromosome ", as.character(loci$chromosome[first]), ", at position ",
      loci$position[first], ")",
      call. = FALSE
    )
  }
  loci$genetic_dist <- map$genetic_dist[i]
  tidypopgen::show_loci(.x) <- loci
  .x
}

# chromosome names without a "chr" prefix (in any case), as PLINK reads them
strip_chr_prefix <- function(chromosome) {
  sub("^chr", "", chromosome, ignore.case = TRUE)
}

#' Read a genetic map file
#'
#' Reads a genetic map in the four-column format of PLINK `.map` files
#' (chromosome, locus name, genetic position in cM, physical position in bp),
#' converting the genetic positions with `strtod()` (see
#' [gt_add_genetic_dist()]). Empty lines and lines starting with `#` are
#' skipped; files compressed with gzip, bzip2 or xz are read too.
#'
#' @param file the path of the map file.
#' @returns a tibble with one row per locus of the file, in the order of the
#'   file, and the columns `chromosome` (character), `name` (character),
#'   `genetic_dist` (double, in cM) and `position` (integer, in bp), named as
#'   in the loci table of a `gen_tibble`.
#' @keywords internal
#' @noRd
read_genetic_map <- function(file) {
  # a single path to an existing file
  if (!is.character(file) || length(file) != 1 || is.na(file)) {
    stop("`map_file` should be the path of a map file", call. = FALSE)
  }
  if (!file.exists(file)) {
    stop("the map file ", file, " does not exist", call. = FALSE)
  }
  # the bytes of the file, decompressed if needed (gzfile() also reads
  # uncompressed files, and files compressed with bzip2 or xz), read in
  # chunks since the size of a compressed file's content is not known
  con <- gzfile(file, "rb")
  on.exit(close(con))
  chunks <- list()
  repeat {
    chunk <- readBin(con, "raw", n = 64 * 1024^2)
    if (length(chunk) == 0) break
    chunks[[length(chunks) + 1]] <- chunk
  }
  bytes <- if (length(chunks) == 0) {
    raw(0)
  } else {
    unlist(chunks, use.names = FALSE)
  }
  # the numbers are converted by strtod() in parse_genetic_map_cpp(), not
  # by R
  map <- parse_genetic_map_cpp(bytes, file)
  tibble::as_tibble(map)
}
