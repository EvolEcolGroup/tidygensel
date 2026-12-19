# Several EHH-based statistics in one pass over the genotypes

`loci_ehh_stats()` computes several statistics (or one statistic with
several sets of parameters) on the same data in one call. Statistics
that use the same loci decode the genotypes and update the positional
Burrows-Wheeler transform of each chromosome once for all of them (the
larger part of the work of a scan); each statistic then scores the cores
itself. Each element of the result is identical to what the
corresponding function
([`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md),
[`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md),
[`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md))
returns with the same arguments.

## Usage

``` r
loci_ehh_stats(
  .x,
  ...,
  maf = 0.05,
  keep_low_freq = FALSE,
  phased = NULL,
  pop_a = NULL,
  pop_b = NULL,
  n_cores = 1
)

stat_ihs(
  maf = NULL,
  cutoff = 0.05,
  max_extend = 1e+06,
  gap_scale = 20000,
  max_gap = 2e+05,
  keep_low_freq = NULL,
  trunc_ok = FALSE,
  alt = FALSE,
  map = c("genetic", "physical"),
  n_bins = 100,
  detailed = FALSE
)

stat_nsl(
  maf = NULL,
  max_extend = 100,
  gap_scale = 20000,
  max_gap = 2e+05,
  keep_low_freq = NULL,
  trunc_ok = FALSE,
  alt = FALSE,
  n_bins = 100,
  detailed = FALSE
)

stat_ihh12(
  maf = NULL,
  cutoff = 0.05,
  max_extend = 1e+06,
  gap_scale = 20000,
  max_gap = 2e+05,
  keep_low_freq = NULL,
  trunc_ok = FALSE,
  map = c("genetic", "physical")
)

stat_xpehh(
  cutoff = 0.05,
  max_extend = 1e+06,
  gap_scale = 20000,
  max_gap = 2e+05,
  trunc_ok = FALSE,
  alt = FALSE,
  map = c("genetic", "physical")
)

stat_xpnsl(
  cutoff = 0.05,
  max_extend = 100,
  gap_scale = 20000,
  max_gap = 2e+05,
  trunc_ok = FALSE,
  alt = FALSE
)
```

## Arguments

- .x:

  a
  [`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
  possibly grouped by population (as for
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md));
  for cross-population statistics, grouped by population (as for
  [`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)).

- ...:

  the statistics, each made by `stat_ihs()`, `stat_nsl()`,
  `stat_ihh12()`, `stat_xpehh()` or `stat_xpnsl()`, with a unique name.

- maf, keep_low_freq:

  the values used by the single-population statistics that do not set
  their own (see
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)).

- phased:

  `NULL` (the default) to use the phased statistics if the data are
  phased, as for
  [`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md).
  iHH12 needs phased data.

- pop_a, pop_b:

  for cross-population statistics, the group of interest and the
  reference group (see
  [`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)).

- n_cores:

  number of threads.

- cutoff, max_extend, gap_scale, max_gap, trunc_ok, alt, map, n_bins,
  detailed:

  the parameters of the statistic, as for the corresponding function
  ([`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
  [`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
  [`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md),
  [`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)
  or
  [`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)),
  with the same defaults. For single-population statistics, `maf` and
  `keep_low_freq` (by default those of the call of `loci_ehh_stats()`)
  too.

## Value

a named list, with one element per statistic (in the order of the
arguments): the tibble that the corresponding function returns.

`stat_ihs()` and the other `stat_*()` functions return a statistic and
its parameters, for `loci_ehh_stats()`.

## Details

Each statistic is given as an argument made by `stat_ihs()`,
`stat_nsl()`, `stat_ihh12()`, `stat_xpehh()` or `stat_xpnsl()`, whose
arguments (and their defaults) are those of the corresponding function.
The name of the argument is the name of its element in the result, so
the same statistic can be given several times, e.g.
`ihs = stat_ihs(), ihs_10 = stat_ihs(cutoff = 0.1)`.

The statistics share a pass over the genotypes when they use the same
haplotypes and the same loci: the same groups (or pair of populations),
the same `phased`, and, for single-population statistics, the same `maf`
and `keep_low_freq` (which decide the loci used to build haplotypes and
the cores) and, if they use genetic distances, the same `map` (nSL and
XP-nSL use none). The statistics are split into such sets, and each set
is computed in one pass; the allele frequencies are counted once for
all. The statistics of a call are either all single-population
statistics (iHS, nSL, iHH12) or all cross-population statistics (XP-EHH,
XP-nSL): make two calls for both.

Within a pass, iHS and nSL also share the EHH curves of each core (as do
XP-EHH and XP-nSL): the curves do not depend on the statistic, so each
is built once, as far as the statistic that needs it furthest. Such a
pair then takes little more time than its slower statistic alone. For
example, with 8000 haplotypes and 100,000 loci, iHS and nSL took 1.6 s
in one call and 3.1 s in two, and XP-EHH and XP-nSL 4.5 s in one call
and 8.7 s in two (laptop, one thread). iHH12 shares only the pass, which
saves from a fifth of the time of its scan to most of it with many
haplotypes.

## See also

[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md),
[`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md),
[`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)

## Examples

``` r
x <- example_phased_gt()
res <- loci_ehh_stats(x,
  ihs = stat_ihs(), nsl = stat_nsl(), ihh12 = stat_ihh12(),
  ihs_10 = stat_ihs(cutoff = 0.1)
)
names(res)
#> [1] "ihs"    "nsl"    "ihh12"  "ihs_10"
identical(res$ihs, loci_ihs(x))
#> [1] TRUE

xg <- dplyr::group_by(x, population)
xp <- loci_ehh_stats(xg,
  xpehh = stat_xpehh(), xpnsl = stat_xpnsl(),
  pop_a = "pop1", pop_b = "pop2"
)
```
