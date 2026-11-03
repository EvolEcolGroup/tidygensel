# Build a checkout at -O2 and run its test suite on that build.
#
# Usage: Rscript benchmarks/run_tests.R [path=.] [clean=1]
#
# The DLL is built with pkgbuild::compile_dll(debug = FALSE) (after
# pkgbuild::clean_dll() if clean = 1), then the package is loaded with
# pkgload::load_all(compile = FALSE), so that the same -O2 build can be
# benchmarked with TG_SRC (see bench.R) without being recompiled at -O0.

args <- commandArgs(trailingOnly = TRUE)
path <- if (length(args) >= 1) args[1] else "."
clean <- if (length(args) >= 2) args[2] == "1" else TRUE
if (clean) pkgbuild::clean_dll(path)
pkgbuild::compile_dll(path, debug = FALSE, quiet = TRUE)
pkgload::load_all(path, compile = FALSE, quiet = TRUE)
res <- testthat::test_dir(file.path(path, "tests", "testthat"),
  load_package = "none", reporter = "summary", stop_on_failure = FALSE
)
df <- as.data.frame(res)
cat("\nFAILED:", sum(df$failed), " ERRORS:", sum(df$error),
  " WARNINGS:", sum(df$warning), " SKIPPED:", sum(df$skipped),
  " PASSED:", sum(df$passed), "\n")
if (sum(df$failed) + sum(df$error) > 0) quit(status = 1)
