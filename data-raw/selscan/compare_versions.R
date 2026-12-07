# Compare tidygensel with the selscan outputs written by run_selscan.sh, for
# every statistic, phased and unphased, and every selscan version present.
# Prints one row per statistic and version: loci scored by each program,
# loci scored by both, how many of these are identical to the precision
# printed by selscan (relative difference below 1e-4 in the two integrals and
# the score), and the correlation of the scores.
# Usage: Rscript compare_versions.R <dir with inputs and outputs> [labels]
# e.g. Rscript compare_versions.R run v2 v3 v31
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
labels <- if (length(args) > 1) args[-1] else c("v2", "v3", "v31")
inp <- readRDS(file.path(dir, "inputs.rds"))

loci_tbl <- function(map) {
  data.frame(
    name = map$id, chromosome = map$chr, position = as.integer(map$pos),
    genetic_dist = map$gpos, allele_ref = "A", allele_alt = "T"
  )
}
pop_gt <- tidypopgen::gen_tibble(inp$pop$h,
  data.frame(id = paste0("i", seq_len(nrow(inp$pop$h) / 2))),
  loci_tbl(inp$pop$map),
  phased = TRUE, quiet = TRUE
)
xp_gt <- local({
  h <- rbind(inp$xp$h1, inp$xp$h2)
  n <- nrow(h) / 4
  x <- tidypopgen::gen_tibble(h,
    data.frame(
      id = paste0("i", seq_len(2 * n)),
      population = rep(c("a", "b"), each = n)
    ),
    loci_tbl(inp$xp$map),
    phased = TRUE, quiet = TRUE
  )
  dplyr::group_by(x, population)
})

# tidygensel results and the columns compared with selscan's
ours <- list()
for (phased in c(TRUE, FALSE)) {
  tag <- if (phased) "phased" else "unphased"
  ours[[paste0("ihs_", tag)]] <- list(
    res = tidygensel::loci_ihs(pop_gt, phased = phased),
    cols = if (phased) c("ihh1", "ihh0", "ihs") else c("lr2", "lr0", "ihs")
  )
  ours[[paste0("nsl_", tag)]] <- list(
    res = tidygensel::loci_nsl(pop_gt, phased = phased),
    cols = if (phased) c("sl1", "sl0", "nsl") else c("lr2", "lr0", "nsl")
  )
  ours[[paste0("xpehh_", tag)]] <- list(
    res = tidygensel::loci_xpehh(xp_gt, "a", "b", phased = phased),
    cols = c("ihh_a", "ihh_b", "xpehh")
  )
  ours[[paste0("xpnsl_", tag)]] <- list(
    res = tidygensel::loci_xpnsl(xp_gt, "a", "b", phased = phased),
    cols = c("sl_a", "sl_b", "xpnsl")
  )
}
ours$ihh12_phased <- list(
  res = tidygensel::loci_ihh12(pop_gt), cols = "ihh12"
)

read_selscan <- function(v, stat, phased) {
  xp <- stat %in% c("xpehh", "xpnsl")
  f <- file.path(dir, v, paste0(
    if (xp) "xp" else "pop", if (!phased) ".unphased", ".", stat, ".out"
  ))
  if (!file.exists(f) || file.size(f) == 0) {
    return(NULL)
  }
  header <- v != "v2" || xp || stat == "ihh12"
  d <- as.data.frame(data.table::fread(f, header = header))
  if (v != "v2") d <- d[, -1] # chromosome column
  if (stat == "ihh12") {
    return(data.frame(id = d[[1]], score = d[[4]]))
  }
  if (xp) d <- d[, c(1, 5, 7, 8)] else d <- d[, c(1, 4, 5, 6)]
  names(d) <- c("id", "a", "b", "score")
  d
}

rows <- list()
for (key in names(ours)) {
  stat <- sub("_.*", "", key)
  phased <- grepl("_phased", key)
  res <- ours[[key]]$res
  cols <- ours[[key]]$cols
  ids <- if (stat %in% c("xpehh", "xpnsl")) inp$xp$map$id else inp$pop$map$id
  ok <- which(res$status == "ok")
  for (v in labels) {
    d <- read_selscan(v, stat, phased)
    if (is.null(d)) next
    idx <- match(d$id, ids)
    both <- intersect(ok, idx)
    theirs <- as.matrix(d[match(both, idx), setdiff(names(d), "id"), drop = FALSE])
    mine <- as.matrix(as.data.frame(res)[both, cols, drop = FALSE])
    close <- abs(mine - theirs) <= pmax(1e-4 * abs(theirs), 2e-6)
    same <- apply(close, 1, all)
    sc <- ncol(theirs)
    only_sel <- setdiff(idx, ok)
    rows[[length(rows) + 1]] <- data.frame(
      stat = key, version = v, tidygensel = length(ok), selscan = length(idx),
      both = length(both), identical = sum(same),
      r = if (length(both) > 2) round(cor(mine[, sc], theirs[, sc]), 4) else NA,
      only_selscan = length(only_sel), only_tidygensel = length(setdiff(ok, idx)),
      only_selscan_status = paste(
        names(table(as.character(res$status[only_sel]))),
        table(as.character(res$status[only_sel])),
        sep = ":", collapse = " "
      )
    )
  }
}
out <- do.call(rbind, rows)
print(out, row.names = FALSE)
saveRDS(list(summary = out, ours = ours), file.path(dir, "compare_versions.rds"))
