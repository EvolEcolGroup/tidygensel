# Figure 1 of the manuscript: from the PBWT at a core locus to the EHH curves.
#
# Everything is computed from a toy haplotype matrix with a plain R version
# of the algorithm used by tidygensel's kernel (src/ehh_scan.cpp):
#   1. a PBWT sweep (Durbin 2014, algorithm 2) up to the core locus;
#   2. the adjacent match lengths l_u = q - d_q[u] at the core;
#   3. the attribution of pairs to edges with a monotone stack,
#      w_u = (u - p_u) (r_u - u);
#   4. the EHH step function of each core allele.
# Each step is checked against a brute force computation (stopifnot), so the
# figure can not silently drift from the method it illustrates.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# colours: categorical slots 1 and 2 of the reference palette for the two
# core alleles, greys for alleles and ink
col_der <- "#2a78d6"   # derived (1) core allele
col_anc <- "#eb6834"   # ancestral (0) core allele
ink <- "#0b0b0b"
ink2 <- "#52514e"
ink3 <- "#8a8984"
tile0 <- "#f1f0ec"
tile1 <- "#b9b8b1"

# Toy haplotypes, written as read from the core outwards: character 1 is the
# core allele, character t + 1 the allele t loci away from the core (in the
# direction of the extension). In a forward sweep this is the genome read
# from the core towards lower positions.
toy_sequences <- function() {
  s <- c(
    h1 = "101101001", h2 = "101101010", h3 = "101101100",
    h4 = "101100110", h5 = "101011001", h6 = "110010110",
    h7 = "010011010", h8 = "011001011", h9 = "001100101",
    h10 = "010110010"
  )
  S <- do.call(rbind, lapply(strsplit(s, ""), as.integer))
  rownames(S) <- names(s)
  S
}

# PBWT sweep over the columns of H (haplotypes x loci, in sweep order);
# returns the order a (haplotype indices) and the divergence array d
# (0-based steps) after the last column, as Pbwt::update() in the kernel
pbwt_sweep <- function(H) {
  M <- nrow(H)
  a <- seq_len(M)
  d <- rep(0L, M)
  for (k in seq_len(ncol(H)) - 1L) {
    x <- H[, k + 1L]
    a0 <- a1 <- d0 <- d1 <- integer(0)
    p0 <- p1 <- k + 1L
    for (i in seq_len(M)) {
      h <- a[i]
      p0 <- max(p0, d[i])
      p1 <- max(p1, d[i])
      if (x[h] == 0L) {
        a0 <- c(a0, h); d0 <- c(d0, p0); p0 <- 0L
      } else {
        a1 <- c(a1, h); d1 <- c(d1, p1); p1 <- 0L
      }
    }
    a <- c(a0, a1)
    d <- c(d0, d1)
  }
  list(a = a, d = d)
}

# Monotone stack attribution (edge_events() in the kernel). len has one
# value per item of a block (len[1], for item 0, is not used); edge u
# (1 <= u < m) joins items u - 1 and u (0-based). Returns, for each edge,
# its bounds p (previous strictly smaller edge, 0 if none) and r (next
# smaller or equal edge, m if none) and its number of pairs w.
attribute_pairs <- function(len) {
  m <- length(len)
  st_idx <- 0L
  st_len <- -Inf
  out <- data.frame(u = integer(0), len = integer(0), p = integer(0),
    r = integer(0), w = integer(0))
  for (k in seq_len(m)) {
    lk <- if (k < m) len[k + 1L] else -1e9
    while (st_len[length(st_len)] >= lk) {
      j <- st_idx[length(st_idx)]
      lj <- st_len[length(st_len)]
      st_idx <- st_idx[-length(st_idx)]
      st_len <- st_len[-length(st_len)]
      p <- st_idx[length(st_idx)]
      out[nrow(out) + 1L, ] <- list(j, lj, p, k, (j - p) * (k - j))
    }
    if (k < m) {
      st_idx <- c(st_idx, k)
      st_len <- c(st_len, lk)
    }
  }
  out[order(out$u), ]
}

# number of loci beyond the core over which two sequences (read from the
# core outwards) agree; -1 if they differ at the core
match_length <- function(x, y) {
  diff <- which(x != y)
  if (length(diff) == 0) length(x) - 1L else diff[1] - 2L
}

schematic_data <- function() {
  S <- toy_sequences()
  M <- nrow(S)
  n_off <- ncol(S) # offsets 0 .. n_off - 1
  q <- n_off - 1L  # the core is the last step of the sweep
  H <- S[, rev(seq_len(n_off))] # sweep order: step k is offset q - k
  pb <- pbwt_sweep(H)
  ord <- pb$a
  len <- q - pb$d
  len[1] <- -1L
  # check: the order sorts the sequences read from the core outwards
  keys <- apply(S, 1, paste, collapse = "")
  stopifnot(identical(unname(keys[ord]), sort(unname(keys), method = "radix")))
  # check: adjacent match lengths, and the minimum property for every pair
  for (i in 2:M) {
    stopifnot(len[i] == match_length(S[ord[i - 1], ], S[ord[i], ]))
  }
  pairs <- expand.grid(i = 0:(M - 1), j = 0:(M - 1))
  pairs <- pairs[pairs$i < pairs$j, ]
  pairs$ml <- mapply(function(i, j) match_length(S[ord[i + 1], ], S[ord[j + 1], ]),
    pairs$i, pairs$j)
  pairs$min_adj <- mapply(function(i, j) min(len[(i + 2):(j + 1)]), pairs$i, pairs$j)
  stopifnot(all(pairs$ml == pairs$min_adj))

  # blocks of the two core alleles
  core <- S[ord, 1]
  edges <- list()
  curves <- list()
  for (allele in c(0L, 1L)) {
    items <- which(core == allele) - 1L # 0-based positions in the order
    stopifnot(all(diff(items) == 1L))   # contiguous block
    start <- items[1]
    m <- length(items)
    att <- attribute_pairs(len[start + seq_len(m)])
    att$u <- att$u + start
    att$p <- att$p + start
    att$r <- att$r + start
    att$allele <- allele
    stopifnot(sum(att$w) == choose(m, 2))
    # EHH step function: P(t) = sum of w over edges with len >= t
    t <- 0:(n_off - 1)
    P <- vapply(t, function(tt) sum(att$w[att$len >= tt]), numeric(1))
    # brute force: pairs within the block matching over offsets 0..t
    blk <- pairs[pairs$i %in% items & pairs$j %in% items, ]
    P_bf <- vapply(t, function(tt) sum(blk$ml >= tt), numeric(1))
    stopifnot(all(P == P_bf))
    # each pair is in the rectangle of the edge it is attributed to
    for (e in seq_len(nrow(att))) {
      in_rect <- blk$i >= att$p[e] & blk$i <= att$u[e] - 1 &
        blk$j >= att$u[e] & blk$j <= att$r[e] - 1
      stopifnot(sum(in_rect) == att$w[e], all(blk$ml[in_rect] == att$len[e]))
    }
    edges[[length(edges) + 1]] <- att
    curves[[length(curves) + 1]] <- data.frame(allele = allele, t = t, P = P,
      ehh = P / choose(m, 2), m = m)
  }
  list(
    S = S, ord = ord, len = len, core = core, pairs = pairs,
    edges = do.call(rbind, edges), curves = do.call(rbind, curves),
    n_off = n_off, M = M
  )
}

allele_lab <- c("0" = "ancestral (0)", "1" = "derived (1)")
allele_col <- c("0" = col_anc, "1" = col_der)

theme_schematic <- function() {
  theme_minimal(base_size = 8.5) +
    theme(
      panel.grid = element_blank(),
      axis.text = element_text(colour = ink2),
      axis.title = element_text(colour = ink2),
      plot.title = element_text(colour = ink, face = "bold", size = 9),
      plot.subtitle = element_text(colour = ink2, size = 7.5),
      legend.position = "none",
      plot.margin = margin(4, 6, 4, 6)
    )
}

# Panel A: haplotypes in PBWT order at the core, with adjacent match lengths
panel_order <- function(sd) {
  M <- sd$M
  n_off <- sd$n_off
  cells <- expand.grid(row = 0:(M - 1), t = 0:(n_off - 1))
  cells$allele <- mapply(function(r, t) sd$S[sd$ord[r + 1], t + 1], cells$row, cells$t)
  rows <- data.frame(row = 0:(M - 1), id = rownames(sd$S)[sd$ord],
    allele = as.character(sd$core))
  bnd <- data.frame(u = 1:(M - 1), len = sd$len[-1])
  bnd$lab <- ifelse(bnd$len < 0, "ℓ = −1", paste0("ℓ = ", bnd$len))
  ggplot() +
    geom_tile(data = cells, aes(t, row, fill = factor(allele)),
      colour = "white", linewidth = 0.4, width = 1, height = 1) +
    geom_text(data = cells, aes(t, row, label = allele), size = 2.4,
      colour = ink2) +
    # the core column
    annotate("rect", xmin = -0.5, xmax = 0.5, ymin = -0.5, ymax = M - 0.5,
      fill = NA, colour = ink, linewidth = 0.6) +
    # matching segments of adjacent haplotypes (offsets 0 .. len)
    geom_segment(data = bnd[bnd$len >= 0, ],
      aes(x = -0.5, xend = len + 0.5, y = u - 0.5, yend = u - 0.5),
      colour = ink, linewidth = 1.1, lineend = "butt") +
    geom_segment(data = bnd[bnd$len < 0, ],
      aes(x = -0.5, xend = n_off - 0.5, y = u - 0.5, yend = u - 0.5),
      colour = ink2, linewidth = 0.5, linetype = "22") +
    geom_text(data = bnd, aes(x = n_off - 0.2, y = u - 0.5, label = lab),
      hjust = 0, size = 2.4, colour = ink) +
    # haplotype labels, with a marker of the core allele
    geom_point(data = rows, aes(x = -1.05, y = row, colour = allele),
      shape = 15, size = 2.2) +
    geom_text(data = rows, aes(x = -1.4, y = row, label = id), hjust = 1,
      size = 2.4, colour = ink) +
    scale_fill_manual(values = c("0" = tile0, "1" = tile1)) +
    scale_colour_manual(values = allele_col) +
    scale_y_reverse(expand = expansion(add = 0.3)) +
    scale_x_continuous(breaks = 0:(n_off - 1), position = "top",
      expand = expansion(add = c(0.4, 0.1))) +
    coord_cartesian(xlim = c(-2.6, n_off + 1.6), clip = "off") +
    labs(x = "offset t from the core (loci)", y = NULL,
      title = "A  PBWT order at the core",
      subtitle = "sorted from the core outwards; bars: match with row above") +
    theme_schematic() +
    theme(axis.text.y = element_blank())
}

# Panel B: match length of every pair (minimum of the adjacent lengths
# between them) and the rectangles of pairs attributed to each edge
panel_pairs <- function(sd) {
  M <- sd$M
  pr <- sd$pairs
  pr$same <- sd$core[pr$i + 1] == sd$core[pr$j + 1]
  e <- sd$edges
  e$allele <- as.character(e$allele)
  ids <- rownames(sd$S)[sd$ord]
  ggplot() +
    geom_tile(data = pr[!pr$same, ], aes(j, i), fill = "#f7f6f3",
      colour = "white", linewidth = 0.4) +
    geom_tile(data = pr[pr$same, ], aes(j, i), fill = tile0,
      colour = "white", linewidth = 0.4) +
    geom_text(data = pr[pr$same, ], aes(j, i, label = ml), size = 2.4,
      colour = ink) +
    # pairs attributed to edge u: i in [p, u-1], j in [u, r-1]
    geom_rect(data = e, aes(xmin = u - 0.5, xmax = r - 0.5,
      ymin = p - 0.5, ymax = u - 0.5, colour = allele),
      fill = NA, linewidth = 0.7) +
    # w of each edge, below the corner cell of its rectangle (the pair of
    # adjacent haplotypes u - 1 and u)
    geom_text(data = e, aes(x = u - 1, y = u, label = paste0("w=", w),
      colour = allele), size = 2.1, fontface = "bold") +
    scale_colour_manual(values = allele_col) +
    scale_y_reverse(breaks = 0:(M - 1), labels = ids,
      expand = expansion(add = 0.55)) +
    scale_x_continuous(breaks = 0:(M - 1), labels = ids,
      position = "top", expand = expansion(add = 0.55)) +
    coord_fixed(clip = "off") +
    labs(x = NULL, y = NULL,
      title = "B  Match length of every pair",
      subtitle = "minimum of the adjacent \u2113 between the two haplotypes") +
    theme_schematic() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 0))
}

# Panel C: groups of identical haplotypes as a function of the offset: each
# edge splits its group at offset len + 1 into its left and right parts
panel_splits <- function(sd) {
  e <- sd$edges
  e$tau <- e$len + 1
  x_end <- sd$n_off - 0.5
  mid <- function(lo, hi) (lo + hi) / 2
  # groups: roots (one per block) and the two children of each edge
  roots <- do.call(rbind, lapply(split(e, e$allele), function(b) {
    data.frame(lo = min(b$p), hi = max(b$r) - 1, birth = -0.3,
      allele = b$allele[1])
  }))
  kids <- rbind(
    data.frame(lo = e$p, hi = e$u - 1, birth = e$tau, allele = e$allele),
    data.frame(lo = e$u, hi = e$r - 1, birth = e$tau, allele = e$allele)
  )
  groups <- rbind(roots, kids)
  # a group of two or more items is split by the edge with the same bounds
  groups$death <- mapply(function(lo, hi) {
    k <- which(e$p == lo & e$r == hi + 1)
    if (length(k) == 1) e$tau[k] else x_end
  }, groups$lo, groups$hi)
  groups$y <- mid(groups$lo, groups$hi)
  groups$allele <- as.character(groups$allele)
  vert <- data.frame(x = e$tau, y = mid(e$p, e$u - 1), yend = mid(e$u, e$r - 1),
    allele = as.character(e$allele), lab = paste0(e$u - e$p, "×", e$r - e$u),
    yl = e$u - 0.5)
  ggplot() +
    geom_segment(data = groups, aes(x = birth, xend = death, y = y, yend = y,
      colour = allele), linewidth = 0.7) +
    geom_segment(data = vert, aes(x = x, xend = x, y = y, yend = yend,
      colour = allele), linewidth = 0.7) +
    geom_text(data = vert, aes(x = x + 0.12, y = yl, label = lab),
      hjust = 0, size = 2.2, colour = ink) +
    scale_colour_manual(values = allele_col) +
    scale_y_reverse(limits = c(sd$M - 0.5, -0.5), expand = expansion(add = 0.3)) +
    scale_x_continuous(breaks = 0:(sd$n_off - 1), position = "top",
      expand = expansion(add = c(0.4, 0.1))) +
    coord_cartesian(xlim = c(-0.4, sd$n_off - 0.4)) +
    labs(x = "offset t", y = NULL,
      title = "C  Groups of identical haplotypes",
      subtitle = "edge u splits a group at t = ℓ + 1 into (u − p) | (r − u)") +
    theme_schematic() +
    theme(axis.text.y = element_blank())
}

# Panel D: EHH of each core allele, a step function of the offset
panel_ehh <- function(sd) {
  cv <- sd$curves
  cv$allele <- as.character(cv$allele)
  lab <- data.frame(allele = c("1", "0"), t = c(2.15, 2.25),
    ehh = c(0.75, 0.17))
  lab$text <- paste0(allele_lab[lab$allele], ", m = ",
    c(sum(sd$core == 1), sum(sd$core == 0)))
  ggplot(cv, aes(t, ehh, colour = allele)) +
    geom_area(data = cv[cv$allele == "1", ], fill = "#dde9f8", colour = NA) +
    geom_area(data = cv[cv$allele == "0", ], fill = "#fbe2d8", colour = NA) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.6) +
    geom_text(data = lab, aes(label = text), hjust = 0, size = 2.4,
      colour = ink) +
    scale_colour_manual(values = allele_col) +
    scale_x_continuous(breaks = 0:(sd$n_off - 1),
      expand = expansion(add = c(0.4, 0.1))) +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25),
      expand = expansion(add = c(0.03, 0.02))) +
    coord_cartesian(xlim = c(-0.4, sd$n_off - 0.4)) +
    labs(x = "offset t", y = "EHH(t)",
      title = "D  EHH, a step function of the offset",
      subtitle = "drops by w / C(m, 2) at t = \u2113 + 1; shaded area: iHH") +
    theme_schematic() +
    theme(panel.grid.major.y = element_line(colour = "#ecebe7", linewidth = 0.3))
}

fig_schematic <- function() {
  sd <- schematic_data()
  panel_order(sd) + panel_splits(sd) + panel_pairs(sd) + panel_ehh(sd) +
    plot_layout(ncol = 2, heights = c(1, 1.05))
}
