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
