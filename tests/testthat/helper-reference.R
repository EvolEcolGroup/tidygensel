# A slow but transparent, independent R implementation of the rules of the
# selscan statistics (as described in the selscan documentation and papers:
# haplotypes extended one locus at a time from the core, EHH recomputed from
# the counts of each distinct haplotype, trapezoid integration with selscan's
# cutoff, gap, extension and truncation rules), used to test the PBWT-based
# C++ code.

# EHH (homozygosity) of the haplotypes in `members`, given their group labels
ref_homozygosity <- function(groups, members, alt) {
  m <- sum(members)
  if (m == 0) {
    return(0)
  }
  tab <- tabulate(groups[members])
  tab <- tab[tab > 0]
  if (alt) {
    # exact rational value (selscan sums floating point squared frequencies,
    # which only matters for ties with the cutoff)
    sum(tab^2) / m^2
  } else {
    if (m < 2) 0 else sum(choose(tab, 2)) / choose(m, 2)
  }
}

# one direction of the extension from `core`.
# H: alleles (rows = haplotypes or individuals, cols = loci)
# sets: list of logical vectors (members of each curve)
# start: EHH of each curve at the core
# freeze: whether each curve stops being integrated once below the cutoff
# stop_sets: indices of the curves that keep the loop going while > cutoff
# returns the integrals, or a character string with the reason to skip
ref_direction <- function(H, core, dir, pos, gpos, sets, start, freeze,
                          stop_sets, p) {
  n <- ncol(H)
  grp <- H[, core] + 1L
  E <- start
  I <- rep(0, length(sets))
  cur <- core
  nxt <- core + dir
  me <- p$max_extend
  if (p$stat == "ihs" && me <= 0) me <- pos[n] - pos[1]
  if (p$stat == "nsl" && me <= 0) me <- Inf
  repeat {
    if (!any(E[stop_sets] > p$cutoff)) break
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
    d <- if (p$stat == "nsl") 1 else abs(gpos[nxt] - gpos[cur])
    cur <- nxt
    nxt <- nxt + dir
    key <- grp * 3L + H[, cur]
    grp <- match(key, unique(key))
    for (j in seq_along(sets)) {
      if (freeze[j] && E[j] <= p$cutoff) next
      new_e <- ref_homozygosity(grp, sets[[j]], p$alt)
      I[j] <- I[j] + 0.5 * scale * d * (new_e + E[j])
      E[j] <- new_e
    }
    # with alt, iHS and nSL also stop once all haplotypes (individuals) are
    # distinct, where EHH is 1 / m > 0 (selscan v3.1.0)
    if (isTRUE(p$stop_distinct) && max(grp) == nrow(H)) break
    ext <- if (p$stat == "nsl") abs(cur - core) else abs(pos[cur] - pos[core])
    if (ext >= me) break
  }
  I
}

# loci retained and cores (as in selscan)
# (from the counts of alternate alleles and of all alleles: as in selscan v3
# and its manual, loci with a minor allele frequency below maf are removed)
ref_filter <- function(n_alt, n, maf, keep_low_freq) {
  maf_obs <- pmin(n_alt, n - n_alt) / n
  retained <- if (keep_low_freq) {
    rep(TRUE, length(n_alt))
  } else {
    maf_obs >= maf
  }
  core <- maf_obs >= maf
  list(retained = retained, core = core[retained])
}

# iHS / nSL for a single population.
# H: haplotypes (phased, values 0/1) or genotypes (unphased, 0/1/2), with
# one row per haplotype (individual) and one column per locus
ref_single <- function(H, pos, gpos, phased, stat = "ihs", maf = 0.05,
                       cutoff = 0.05,
                       max_extend = if (stat == "ihs") 1e6 else 100,
                       gap_scale = 20000,
                       max_gap = 2e5, keep_low_freq = FALSE, trunc_ok = FALSE,
                       alt = FALSE) {
  if (stat == "nsl") cutoff <- 0
  p <- list(
    stat = stat, cutoff = cutoff, max_extend = max_extend,
    gap_scale = gap_scale, max_gap = max_gap, trunc_ok = trunc_ok, alt = alt,
    stop_distinct = alt
  )
  freq_all <- if (phased) colMeans(H) else colMeans(H) / 2
  n_all <- nrow(H) * if (phased) 1 else 2
  flt <- ref_filter(colSums(H), n_all, maf, keep_low_freq)
  keep <- which(flt$retained)
  Hk <- H[, keep, drop = FALSE]
  pos_k <- pos[keep]
  gpos_k <- gpos[keep]
  n_val <- if (phased) 2 else 4
  vals <- matrix(NA_real_, length(freq_all), n_val)
  status <- rep("not_core", length(freq_all))
  # EHH (C(n_h, 2) / C(n_c, 2)) is undefined for a class with fewer than 2
  # members (1 with alt): such cores are skipped ("too_few"; selscan scores
  # them, as it sets EHH to 1 at the core)
  k_min <- if (alt) 1 else 2
  for (ci in which(flt$core)) {
    a <- Hk[, ci]
    if (phased) {
      if (all(a == 0) || all(a == 1)) {
        status[keep[ci]] <- "mono"
        next
      }
      if (sum(a == 1) < k_min || sum(a == 0) < k_min) {
        status[keep[ci]] <- "too_few"
        next
      }
      sets <- list(a == 1, a == 0)
      freeze <- c(TRUE, TRUE)
    } else {
      if (mean(a == 1) > 1 - maf) {
        status[keep[ci]] <- "hets"
        next
      }
      # (both homozygous classes are needed, Rahman et al. 2026, Eq. 9)
      if (sum(a == 2) < k_min || sum(a == 0) < k_min) {
        status[keep[ci]] <- "too_few"
        next
      }
      sets <- list(a == 2, a == 0, a != 2, a != 0)
      freeze <- c(TRUE, TRUE, FALSE, FALSE)
    }
    start <- rep(1, length(sets))
    tot <- rep(0, length(sets))
    skip <- NULL
    for (dir in c(-1, 1)) {
      # unphased nSL has no cutoff: the complementary curves keep the
      # extension going until their own EHH is 0 (all individuals distinct;
      # selscan v3)
      stop_sets <- if (!phased && stat == "nsl") 1:4 else 1:2
      r <- ref_direction(Hk, ci, dir, pos_k, gpos_k, sets, start, freeze,
        stop_sets = stop_sets, p = p
      )
      if (is.character(r)) {
        skip <- r
        break
      }
      tot <- tot + r
    }
    if (!is.null(skip)) {
      status[keep[ci]] <- skip
      next
    }
    status[keep[ci]] <- "ok"
    vals[keep[ci], ] <- tot
  }
  list(freq = freq_all, vals = vals, status = status)
}

# XP-EHH / XP-nSL. Ha and Hb: haplotypes (or genotypes) of each population,
# on the same loci
ref_xp <- function(Ha, Hb, pos, gpos, phased, stat = "xpehh", cutoff = 0.05,
                   max_extend = if (stat == "xpehh") 1e6 else 100,
                   gap_scale = 20000, max_gap = 2e5,
                   trunc_ok = FALSE, alt = FALSE) {
  p <- list(
    stat = if (stat == "xpehh") "ihs" else "nsl", cutoff = cutoff,
    max_extend = max_extend, gap_scale = gap_scale, max_gap = max_gap,
    trunc_ok = trunc_ok, alt = alt
  )
  H <- rbind(Ha, Hb)
  in_a <- rep(c(TRUE, FALSE), c(nrow(Ha), nrow(Hb)))
  # the loci that segregate in the pooled sample build haplotypes, and are
  # the cores (selscan v3.1.0)
  keep <- which(apply(H, 2, function(x) length(unique(x)) > 1))
  Hk <- H[, keep, drop = FALSE]
  is_core <- rep(TRUE, length(keep))
  vals <- matrix(NA_real_, ncol(H), 2)
  status <- rep("not_core", ncol(H))
  sets <- list(in_a, !in_a, rep(TRUE, nrow(H)))
  # a population with fewer than 2 haplotypes (1 with alt) has no EHH:
  # every core is skipped ("too_few")
  too_few <- min(nrow(Ha), nrow(Hb)) < if (alt) 1 else 2
  for (ci in which(is_core)) {
    if (too_few) {
      status[keep[ci]] <- "too_few"
      next
    }
    grp <- Hk[, ci] + 1L
    start <- vapply(sets, function(s) ref_homozygosity(grp, s, alt), 0)
    tot <- c(0, 0, 0)
    skip <- NULL
    for (dir in c(-1, 1)) {
      r <- ref_direction(Hk, ci, dir, pos[keep], gpos[keep], sets, start,
        freeze = c(FALSE, FALSE, FALSE), stop_sets = 3, p = p
      )
      if (is.character(r)) {
        skip <- r
        break
      }
      tot <- tot + r
    }
    if (!is.null(skip)) {
      status[keep[ci]] <- skip
      next
    }
    status[keep[ci]] <- "ok"
    vals[keep[ci], ] <- tot[1:2]
  }
  list(vals = vals, status = status)
}

# simulate haplotypes with linkage disequilibrium decaying with distance:
# each haplotype is a mosaic of a few founder haplotypes, with a switch
# probability between consecutive loci proportional to their distance, plus
# some mutations
sim_haplotypes <- function(n_hap, n_loci, n_founders = 6, switch_rate = 0.05,
                           mut_rate = 0.01, seed = 1) {
  set.seed(seed)
  freq <- stats::runif(n_loci, 0.05, 0.95)
  founders <- t(vapply(seq_len(n_founders), function(i) {
    as.integer(stats::runif(n_loci) < freq)
  }, integer(n_loci)))
  H <- matrix(0L, n_hap, n_loci)
  for (h in seq_len(n_hap)) {
    f <- sample.int(n_founders, 1)
    for (l in seq_len(n_loci)) {
      if (stats::runif(1) < switch_rate) f <- sample.int(n_founders, 1)
      H[h, l] <- founders[f, l]
    }
  }
  mut <- matrix(stats::runif(n_hap * n_loci) < mut_rate, n_hap, n_loci)
  H[mut] <- 1L - H[mut]
  H
}

# loci table for simulated data
sim_loci <- function(n_loci, n_chrom = 1, seed = 1, big_gaps = 0) {
  set.seed(seed)
  chrom <- rep(seq_len(n_chrom), length.out = n_loci)
  chrom <- sort(chrom)
  pos <- unlist(lapply(split(seq_len(n_loci), chrom), function(i) {
    steps <- stats::rpois(length(i), 3000) + 1
    if (big_gaps > 0) {
      steps[sample.int(length(i), big_gaps)] <- 250000
    }
    cumsum(steps)
  }))
  data.frame(
    name = paste0("l", seq_len(n_loci)),
    chromosome = chrom,
    position = as.integer(pos),
    genetic_dist = pos / 1e6,
    allele_ref = "A",
    allele_alt = "T"
  )
}

# build a phased gen_tibble from simulated haplotypes
sim_phased_gt <- function(H, loci, pops = NULL) {
  n_ind <- nrow(H) / 2
  indiv <- data.frame(
    id = paste0("ind", seq_len(n_ind)),
    population = if (is.null(pops)) "pop1" else pops
  )
  tidypopgen::gen_tibble(H,
    indiv_meta = indiv, loci = loci, phased = TRUE, quiet = TRUE
  )
}

# genotypes of individuals from haplotypes (rows 2i-1 and 2i)
haps_to_genotypes <- function(H) {
  n_ind <- nrow(H) / 2
  H[seq(1, by = 2, length.out = n_ind), , drop = FALSE] +
    H[seq(2, by = 2, length.out = n_ind), , drop = FALSE]
}
