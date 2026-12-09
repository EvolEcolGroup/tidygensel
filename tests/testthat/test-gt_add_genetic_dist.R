test_that("read_genetic_map() converts numbers as strtod() does", {
  # both genetic positions lie almost halfway between two doubles: strtod()
  # returns the nearest (written here in hexadecimal, which R converts
  # exactly), where R's own conversion returns the other one
  map_file <- tempfile(fileext = ".map")
  on.exit(unlink(map_file))
  writeLines(c(
    "# chromosome name cM bp",
    "",
    "1 rs1 21.7304266492 10022456",
    "1\trs2\t26.4488183523\t+12588850\r",
    "  2 rs3 0 1  "
  ), map_file)
  map <- read_genetic_map(map_file)
  expect_s3_class(map, "tbl_df")
  expect_identical(map$chromosome, c("1", "1", "2"))
  expect_identical(map$name, c("rs1", "rs2", "rs3"))
  expect_identical(
    map$genetic_dist,
    c(as.numeric("0x1.5bafd3daa70ddp+4"), as.numeric("0x1.a72e5c270f91dp+4"), 0)
  )
  expect_identical(map$position, c(10022456L, 12588850L, 1L))
  # the same from a compressed file
  gz_file <- tempfile(fileext = ".map.gz")
  on.exit(unlink(gz_file), add = TRUE)
  con <- gzfile(gz_file, "w")
  writeLines(readLines(map_file), con)
  close(con)
  expect_identical(read_genetic_map(gz_file), map)
  # without a newline at the end of the last line
  cat("1 rs1 21.7304266492 10022456\n1 rs2 26.4488183523 12588850",
    file = map_file
  )
  expect_identical(
    read_genetic_map(map_file)$genetic_dist,
    map$genetic_dist[1:2]
  )
  # no loci
  writeLines("# no loci", map_file)
  expect_identical(nrow(read_genetic_map(map_file)), 0L)
})

test_that("read_genetic_map() checks its input", {
  map_file <- tempfile(fileext = ".map")
  on.exit(unlink(map_file))
  expect_error(read_genetic_map(c("a", "b")), "path of a map file")
  expect_error(read_genetic_map(map_file), "does not exist")
  writeLines(c("1 rs1 0.1 100", "1 rs2 0.2"), map_file)
  expect_error(read_genetic_map(map_file), "line 2: expected 4 columns")
  writeLines(c("1 rs1 0.1 100", "1 rs2 nan 200"), map_file)
  expect_error(read_genetic_map(map_file), "line 2: invalid genetic position")
  writeLines(c("1 rs1 0.1 100", "1 rs2 0.2 -200"), map_file)
  expect_error(read_genetic_map(map_file), "line 2: invalid physical position")
  writeLines(c("1 rs1 0.1 100", "1 rs2 0.2 3e9"), map_file)
  expect_error(read_genetic_map(map_file), "line 2: invalid physical position")
})

test_that("gt_add_genetic_dist() matches loci by chromosome and position", {
  x <- example_phased_gt()
  loci <- tidypopgen::show_loci(x)
  n <- nrow(loci)
  # the first two genetic positions lie almost halfway between two doubles
  # (strtod() returns the nearest, written here in hexadecimal); the others
  # are exact in binary
  cm_text <- c(
    "21.7304266492", "26.4488183523",
    sprintf("%.2f", 30 + seq_len(n - 2) / 4)
  )
  exact <- c(
    as.numeric(c("0x1.5bafd3daa70ddp+4", "0x1.a72e5c270f91dp+4")),
    30 + seq_len(n - 2) / 4
  )
  # the map lists the loci in reverse order, with names that differ (and
  # some chromosome names with a "chr" prefix), a locus that is not in .x,
  # and a locus listed twice
  map_chr <- rep(c("1", "chr1", "CHR1"), length.out = n)
  map_lines <- paste(map_chr, paste0("m", seq_len(n)), cm_text, loci$position)
  map_lines <- c(rev(map_lines), "2 extra 1.5 100", map_lines[3])
  map_file <- tempfile(fileext = ".map")
  on.exit(unlink(map_file))
  writeLines(map_lines, map_file)
  tidypopgen::show_loci(x)$genetic_dist <- 0
  y <- gt_add_genetic_dist(x, map_file)
  loci_y <- tidypopgen::show_loci(y)
  expect_identical(loci_y$genetic_dist, exact)
  # nothing else changes
  expect_identical(loci_y[names(loci_y) != "genetic_dist"],
    loci[names(loci) != "genetic_dist"]
  )
  expect_identical(
    tidypopgen::show_genotypes(y), tidypopgen::show_genotypes(x)
  )
  # a locus missing from the map
  writeLines(map_lines[-1], map_file)
  expect_error(
    gt_add_genetic_dist(x, map_file),
    paste0(
      "1 loci of `.x` are not in the map file \\(the first is on ",
      "chromosome 1, at position ", loci$position[n], "\\)"
    )
  )
  # a locus listed twice with different genetic positions
  writeLines(
    c(map_lines, paste("1 dup 99.5", loci$position[2])),
    map_file
  )
  expect_error(
    gt_add_genetic_dist(x, map_file),
    paste0(
      "different genetic positions to chromosome 1, position ",
      loci$position[2]
    )
  )
  expect_error(gt_add_genetic_dist(loci, map_file), "should be a gen_tibble")
})
