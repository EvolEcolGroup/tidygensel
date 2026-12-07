# Slow, independent reference implementation of iHH12 (Torres et al. 2018):
# EHH12 of all haplotypes, with the two most common haplotypes pooled,
# integrated while EHH12 is above the cutoff, with the same rules as
# selscan's --ihh12 (v3.1.0; earlier versions stopped when the homozygosity
# of all haplotypes, EHH1, reached the cutoff).

ref_soft <- function(groups, alt = FALSE) {
  tab <- tabulate(groups)
  tab <- tab[tab > 0]
  n <- sum(tab)
  z <- choose(n, 2)
  h1 <- sum(choose(tab, 2)) / z
  s <- sort(tab, decreasing = TRUE)
  first <- s[1]
  second <- if (length(s) > 1) s[2] else 0
  p1 <- choose(first, 2) / z
  p2 <- choose(second, 2) / z
  p12 <- choose(first + second, 2) / z
  c(h1 = h1, h12 = h1 - p1 - p2 + p12)
}

ref_ihh12_direction <- function(H, core, dir, pos, gpos, p) {
  n <- ncol(H)
  grp <- H[, core] + 1L
  res <- ref_soft(grp)
  e12 <- res[["h12"]]
  ihh12 <- 0
  cur <- core
  nxt <- core + dir
  me <- if (p$max_extend <= 0) pos[n] - pos[1] else p$max_extend
  while (e12 > p$cutoff) {
    if (nxt < 1 || nxt > n) {
      if (!p$trunc_ok) {
        return("edge")
      }
      break
    }
    gap <- abs(pos[nxt] - pos[cur])
    if (gap > p$max_gap) {
      return("gap")
    }
    scale <- min(1, p$gap_scale / gap)
    d <- abs(gpos[nxt] - gpos[cur])
    cur <- nxt
    nxt <- nxt + dir
    key <- grp * 3L + H[, cur]
    grp <- match(key, unique(key))
    res <- ref_soft(grp)
    ihh12 <- ihh12 + 0.5 * scale * d * (res[["h12"]] + e12)
    e12 <- res[["h12"]]
    if (abs(pos[cur] - pos[core]) >= me) break
  }
  ihh12
}

# iHH12 of phased haplotypes H (rows = haplotypes), with the same locus
# filters as iHS
ref_ihh12 <- function(H, pos, gpos, maf = 0.05, cutoff = 0.05,
                      max_extend = 1e6, gap_scale = 20000, max_gap = 2e5,
                      keep_low_freq = FALSE, trunc_ok = FALSE) {
  p <- list(
    cutoff = cutoff, max_extend = max_extend, gap_scale = gap_scale,
    max_gap = max_gap, trunc_ok = trunc_ok
  )
  freq <- colMeans(H)
  flt <- ref_filter(colSums(H), nrow(H), maf, keep_low_freq)
  keep <- which(flt$retained)
  Hk <- H[, keep, drop = FALSE]
  out <- rep(NA_real_, length(freq))
  status <- rep("not_core", length(freq))
  for (ci in which(flt$core)) {
    a <- Hk[, ci]
    if (all(a == a[1])) next
    tot <- 0
    skip <- NULL
    for (dir in c(-1, 1)) {
      r <- ref_ihh12_direction(Hk, ci, dir, pos[keep], gpos[keep], p)
      if (is.character(r)) {
        skip <- r
        break
      }
      tot <- tot + r
    }
    status[keep[ci]] <- if (is.null(skip)) "ok" else skip
    if (is.null(skip)) out[keep[ci]] <- tot
  }
  list(freq = freq, ihh12 = out, status = status)
}
