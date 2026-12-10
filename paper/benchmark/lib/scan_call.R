# Loading tidygensel, and the call of a tidygensel scan with the parameters
# of config.sh (the selscan defaults), shared by 06_run_tidygensel.R and
# 10b_workflow_tidygensel.R. `flag()` and `num()` are in lib/bench.R.

load_tidygensel <- function(cfg) {
  if (requireNamespace("pkgload", quietly = TRUE) &&
    isTRUE(try(pkgload::is_dev_package("tidygensel"), silent = TRUE))) {
    stop("tidygensel is loaded as a dev package (pkgload::load_all), which ",
      "compiles the C++ at -O0: never benchmark that build. Install it and ",
      "set TG_LIB.", call. = FALSE)
  }
  if (nzchar(cfg$TG_LIB)) {
    # on .libPaths(), not just lib.loc=: lib.loc says where to find tidygensel
    # but not where to find what it imports, and the tidypopgen it needs (the
    # one that reads a phased VCF) is usually installed in TG_LIB beside it,
    # not in the default library
    .libPaths(c(cfg$TG_LIB, .libPaths()))
    library(tidygensel, lib.loc = cfg$TG_LIB)
  } else {
    library(tidygensel)
  }
  message("tidygensel ", utils::packageVersion("tidygensel"), " from ",
    dirname(system.file(package = "tidygensel")),
    "; tidypopgen ", utils::packageVersion("tidypopgen"), " from ",
    dirname(system.file(package = "tidypopgen")))
}

# The arguments of each statistic, from the selscan defaults in config.sh.
scan_call <- function(stat, x, phased, cfg, n_cores, pops = NULL,
                      trunc_ok = flag(cfg$P_TRUNC_OK)) {
  map <- cfg$MAP_MODE
  common <- list(
    gap_scale = num(cfg$P_GAP_SCALE), max_gap = num(cfg$P_MAX_GAP),
    trunc_ok = trunc_ok, n_cores = n_cores
  )
  args <- switch(stat,
    ihs = c(list(x,
      maf = num(cfg$P_MAF), cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map, phased = phased
    ), common),
    nsl = c(list(x,
      maf = num(cfg$P_MAF), max_extend = num(cfg$P_MAX_EXTEND_NSL),
      phased = phased
    ), common),
    ihh12 = c(list(x,
      maf = num(cfg$P_MAF), cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map
    ), common),
    xpehh = c(list(x,
      pop_a = pops[1], pop_b = pops[2], cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND), map = map, phased = phased
    ), common),
    xpnsl = c(list(x,
      pop_a = pops[1], pop_b = pops[2], cutoff = num(cfg$P_CUTOFF),
      max_extend = num(cfg$P_MAX_EXTEND_NSL), phased = phased
    ), common),
    stop("unknown statistic ", stat, call. = FALSE)
  )
  fun <- switch(stat,
    ihs = tidygensel::loci_ihs, nsl = tidygensel::loci_nsl,
    ihh12 = tidygensel::loci_ihh12, xpehh = tidygensel::loci_xpehh,
    xpnsl = tidygensel::loci_xpnsl
  )
  list(fun = fun, args = args)
}
