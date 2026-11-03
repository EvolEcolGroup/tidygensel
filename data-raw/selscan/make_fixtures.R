# Build the test fixtures (tests/testthat/fixtures/selscan.rds) from the
# inputs written by prepare_inputs.R and the selscan outputs written by
# run_selscan.sh. Haplotypes are bit-packed; for each selscan output we keep
# the set of loci with a score and the values of a sample of them.
# Usage: Rscript make_fixtures.R <dir with inputs and outputs> <output file>
args <- commandArgs(trailingOnly = TRUE)
dir <- args[1]
inp <- readRDS(file.path(dir, "inputs.rds"))
pack <- function(h) list(bits = packBits(as.logical(t(h))), nrow = nrow(h), ncol = ncol(h))
read_out <- function(f, v, xp) {
  d <- as.data.frame(data.table::fread(f, header = (v == 3 || xp)))
  if (v == 3) d <- d[, -1]
  if (xp) d[, c(1, 5, 7, 8)] else d[, c(1, 4, 5, 6)]
}
set.seed(1)
outputs <- list()
specs <- expand.grid(
  stat = c("ihs", "nsl", "xpehh", "xpnsl"), phased = c(TRUE, FALSE),
  v = 2:3, stringsAsFactors = FALSE
)
for (i in seq_len(nrow(specs))) {
  s <- specs[i, ]
  xp <- s$stat %in% c("xpehh", "xpnsl")
  f <- file.path(dir, paste0("v", s$v), paste0(
    if (xp) "xp" else "pop", if (!s$phased) ".unphased", ".", s$stat, ".out"
  ))
  d <- read_out(f, s$v, xp)
  ids <- if (xp) inp$xp$map$id else inp$pop$map$id
  idx <- match(d[[1]], ids)
  smp <- sort(sample.int(nrow(d), min(600, nrow(d))))
  outputs[[paste(s$stat, if (s$phased) "phased" else "unphased", paste0("v", s$v), sep = "_")]] <-
    list(
      scored = sort(idx),
      sample = data.frame(
        locus = idx[smp], a = d[[2]][smp], b = d[[3]][smp], score = d[[4]][smp]
      )
    )
}
# iHH12 (phased only): v2 columns id, pos, p1, ihh12; v3 chr, id, pos,
# freq, ihh12
for (v in 2:3) {
  d <- as.data.frame(data.table::fread(
    file.path(dir, paste0("v", v), "pop.ihh12.out")
  ))
  if (v == 3) d <- d[, -1]
  idx <- match(d[[1]], inp$pop$map$id)
  smp <- sort(sample.int(nrow(d), min(600, nrow(d))))
  outputs[[paste0("ihh12_phased_v", v)]] <- list(
    scored = sort(idx),
    sample = data.frame(locus = idx[smp], ihh12 = d[[4]][smp])
  )
}
fix <- list(
  pop = list(haps = pack(inp$pop$h), map = inp$pop$map),
  xp = list(haps1 = pack(inp$xp$h1), haps2 = pack(inp$xp$h2), map = inp$xp$map),
  outputs = outputs
)
saveRDS(fix, args[2], compress = "xz")
