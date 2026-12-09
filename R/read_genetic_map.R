#' Read a genetic map file
#'
#' Reads a genetic map in the four-column format of PLINK `.map` files, which
#' selscan and gensel also read: chromosome, locus name, genetic position (in
#' cM) and physical position (in bp), separated by spaces or tabs, one locus
#' per line.
#'
#' @details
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
#' map read by `read_genetic_map()`, tidygensel uses the same genetic
#' positions as selscan and gensel.
#'
#' Empty lines and lines starting with `#` are skipped. Files compressed
#' with gzip, bzip2 or xz are read too.
#'
#' @param file the path of the map file.
#' @returns a tibble with one row per locus of the file, in the order of the
#'   file, and the columns `chromosome` (character), `name` (character),
#'   `genetic_dist` (double, in cM) and `position` (integer, in bp), named as
#'   in the loci table of a `gen_tibble` (see the example).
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
#' # read it back
#' map <- read_genetic_map(map_file)
#' map
#'
#' # fill the genetic positions of the gen_tibble from the map, matching
#' # loci by chromosome and position
#' i <- match(
#'   paste(loci$chromosome, loci$position),
#'   paste(map$chromosome, map$position)
#' )
#' loci$genetic_dist <- map$genetic_dist[i]
#' tidypopgen::show_loci(x) <- loci
read_genetic_map <- function(file) {
  # a single path to an existing file
  if (!is.character(file) || length(file) != 1 || is.na(file)) {
    stop("`file` should be the path of a map file", call. = FALSE)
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
