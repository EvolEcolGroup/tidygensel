# Whether the compiled code of tidygensel was built with OpenMP. Without
# OpenMP, n_cores is ignored and no sweep is split into chunks, so that a
# comparison of results across numbers of threads passes trivially. The
# package has no function to ask, so this looks in its shared library for
# the entry point of the OpenMP runtime that `#pragma omp parallel` calls:
# GOMP_parallel (GCC's libgomp) or __kmpc_fork_call (LLVM's libomp, e.g.
# clang on macOS). The names are in the table of imported symbols, and
# nowhere in a library built without OpenMP.
tidygensel_has_openmp <- function() {
  dll <- getLoadedDLLs()[["tidygensel"]]
  if (is.null(dll)) {
    return(FALSE)
  }
  path <- dll[["path"]]
  bytes <- readBin(path, "raw", file.size(path))
  any(vapply(c("GOMP_parallel", "__kmpc_fork_call"), function(s) {
    length(grepRaw(s, bytes, fixed = TRUE)) > 0
  }, logical(1)))
}
