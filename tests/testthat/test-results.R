# The rules shared with gensel (src/ehh_results.cpp), through their R
# wrappers, against R implementations of the same rules

test_that("statuses of the two directions are combined as in selscan", {
  # the R implementation used before the rules moved to C++
  combine_ref <- function(status, ok_values) {
    labels <- c("not_core", "ok", "edge", "gap", "hets")
    down <- status[, 1]
    up <- status[, 2]
    out <- rep("not_core", length(down))
    core <- down != 0 | up != 0
    reason <- rep(1L, length(down))
    reason[up > 1] <- up[up > 1]
    reason[down > 1] <- down[down > 1]
    out[core] <- labels[reason[core] + 1]
    out[core & out == "ok" & !ok_values] <- "zero_ihh"
    out
  }
  g <- expand.grid(down = 0:4, up = 0:4, ok = c(TRUE, FALSE))
  status <- cbind(g$down, g$up)
  storage.mode(status) <- "integer"
  expect_identical(
    .combine_status(status, g$ok),
    combine_ref(status, g$ok)
  )
  expect_identical(
    ehh_status_labels_cpp(),
    c("not_core", "ok", "edge", "gap", "hets", "zero_ihh")
  )
  # downstream first
  expect_identical(.combine_status(matrix(c(3L, 2L), 1), TRUE), "gap")
  expect_identical(.combine_status(matrix(c(1L, 4L), 1), FALSE), "hets")
  expect_identical(.combine_status(matrix(c(1L, 1L), 1), FALSE), "zero_ihh")
})
