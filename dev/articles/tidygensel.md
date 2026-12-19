# Scans for positive selection with tidygensel

`tidygensel` computes haplotype-based statistics to detect positive
selection on `gen_tibble` objects from `tidypopgen`:

- the decay of extended haplotype homozygosity (EHH) around a locus
  ([`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/dev/reference/ehh_decay.md));
- the integrated haplotype score, iHS
  ([`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)),
  and the number of segregating sites by length, nSL
  ([`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)),
  within a population;
- the cross-population EHH, XP-EHH
  ([`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)),
  and XP-nSL
  ([`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)),
  between two populations;
- iHH12
  ([`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md)),
  which is sensitive to soft sweeps;
- several of these statistics in one faster call
  ([`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md));
- windows enriched in extreme scores
  ([`windows_extreme_scores()`](https://evolecolgroup.github.io/tidygensel/dev/reference/windows_extreme_scores.md)).

For advice on how to choose statistics and parameters, prepare the data
and interpret the results, see
[`vignette("good_practice")`](https://evolecolgroup.github.io/tidygensel/dev/articles/good_practice.md).

All statistics are available for phased haplotypes, and all except iHH12
(which has no unphased version) for unphased genotypes, following
selscan 2.0 (Szpiech 2024). Their definitions and rules follow selscan
(Szpiech & Hernandez 2014) in its current version, v3.1.0, whose results
they reproduce at every locus where EHH is defined (the only difference:
cores with fewer than two haplotypes, or homozygous individuals,
carrying one of the alleles, which selscan scores; see
[`vignette("good_practice")`](https://evolecolgroup.github.io/tidygensel/dev/articles/good_practice.md));
Rahman, Smith & Szpiech (2026) give a comprehensive description of these
statistics, of their normalisation and of downstream analyses, on which
much of this package’s documentation is based.

``` r

library(tidygensel)
```

## Phased data

Phased genotypes are stored in the same file backed matrix as unphased
ones, with one byte per genotype:

``` r

data.frame(
  byte = 0:4,
  genotype = c("0|0", "0|1", "1|1", "missing", "1|0"),
  dosage = code_phased[1:5]
)
#>   byte genotype dosage
#> 1    0      0|0      0
#> 2    1      0|1      1
#> 3    2      1|1      2
#> 4    3  missing     NA
#> 5    4      1|0      1
```

The translation of bytes into dosages (`code_phased`) is what identifies
a `gen_tibble` as phased
([`is_phased()`](https://evolecolgroup.github.io/tidypopgen/reference/is_phased.html)),
and lets all `tidypopgen` functions use phased data as ordinary
genotypes. Phased VCF files are read by
[`tidypopgen::gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html)
with `phased = TRUE` (see “Reading VCF files” below); here we use a
small example dataset, simulated with msprime: two populations of 50
individuals, typed at 14,922 loci of a chromosome of 4 Mb, with a
selective sweep in `pop1` at 2 Mb (see
[`?example_phased_gt`](https://evolecolgroup.github.io/tidygensel/dev/reference/example_phased_gt.md)):

``` r

x <- example_phased_gt()
x
#> # A gen_tibble: 14922 loci
#> # A tibble:     100 × 3
#>    id    population  genotypes
#>    <chr> <chr>      <vctr_SNP>
#>  1 p1_1  pop1        [0,0,...]
#>  2 p1_2  pop1        [0,0,...]
#>  3 p1_3  pop1        [0,1,...]
#>  4 p1_4  pop1        [0,1,...]
#>  5 p1_5  pop1        [0,0,...]
#>  6 p1_6  pop1        [0,1,...]
#>  7 p1_7  pop1        [0,1,...]
#>  8 p1_8  pop1        [1,1,...]
#>  9 p1_9  pop1        [0,1,...]
#> 10 p1_10 pop1        [0,0,...]
#> # ℹ 90 more rows
is_phased(x)
#> [1] TRUE
# allele frequencies, as for any gen_tibble
head(tidypopgen::loci_alt_freq(x))
#> [1] 0.225 0.125 0.775 0.225 0.025 0.125
```

[`show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/reference/show_haplotypes.html)
returns the haplotypes of a subset of individuals and loci:

``` r

show_haplotypes(x, indiv_indices = 1:3, loci_indices = 1:8)
#>        1_3 1_70 1_401 1_445 1_492 1_1383 1_1913 1_1985
#> p1_1_1   0    0     1     0     0      0      0      0
#> p1_1_2   0    0     1     0     0      0      0      0
#> p1_2_1   0    0     1     0     0      0      0      0
#> p1_2_2   0    0     1     0     0      0      0      0
#> p1_3_1   0    1     1     0     0      1      0      0
#> p1_3_2   0    0     1     0     0      0      0      0
```

## Reading VCF files

Real data usually come as a phased VCF file, read with
[`tidypopgen::gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html)
and `phased = TRUE`. For whole chromosomes, also use
`names_as_int = TRUE`: the names of the loci are then stored as
integers, with the original names in a small text file next to the
backing file. Names stored as text are by far the largest part of the
loci table (about 100 MB for the 1.4 million loci of a human chromosome
19, against 5 MB as integers), and they slow down loading the
`gen_tibble` and every operation on its loci table. The scans are the
same either way.

As an example, we write the example data to a VCF file, and read it
back:

``` r

vcf_file <- tidypopgen::gt_as_vcf(x, file = tempfile(fileext = ".vcf"))
x_vcf <- tidypopgen::gen_tibble(vcf_file,
  phased = TRUE, names_as_int = TRUE,
  backingfile = tempfile("example_"), quiet = TRUE
)
head(tidypopgen::show_loci(x_vcf))
#> # A tibble: 6 × 7
#>   big_index  name chromosome position genetic_dist allele_ref allele_alt
#>       <int> <int> <fct>         <int>        <dbl> <chr>      <chr>     
#> 1         1     1 1                 3            0 A          T         
#> 2         2     2 1                70            0 A          T         
#> 3         3     3 1               401            0 A          G         
#> 4         4     4 1               445            0 C          G         
#> 5         5     5 1               492            0 A          G         
#> 6         6     6 1              1383            0 G          A
```

VCF files hold no information on populations or genetic distances. The
populations are added as a column of the `gen_tibble`, and the genetic
distances with
[`gt_add_genetic_dist()`](https://evolecolgroup.github.io/tidygensel/dev/reference/gt_add_genetic_dist.md),
from a genetic map in the format of PLINK `.map` files (here written
from the example data):

``` r

x_vcf$population <- x$population
map_file <- tempfile(fileext = ".map")
utils::write.table(
  tidypopgen::show_loci(x)[
    , c("chromosome", "name", "genetic_dist", "position")
  ],
  map_file,
  quote = FALSE, row.names = FALSE, col.names = FALSE
)
x_vcf <- gt_add_genetic_dist(x_vcf, map_file)
```

The results of a scan have the integer names. Once the loci of interest
are chosen,
[`tidypopgen::gt_lookup_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
gets their original names back (only the lines of those loci are read
from the file of names):

``` r

nsl_vcf <- loci_nsl(dplyr::group_by(x_vcf, population))
top <- nsl_vcf[order(-abs(nsl_vcf$nsl_std))[1:5], ]
top[, c("group", "name", "position", "nsl_std")]
#> # A tibble: 5 × 4
#>   group  name position nsl_std
#>   <chr> <int>    <int>   <dbl>
#> 1 pop1   8227  2150501   -4.39
#> 2 pop1   7559  1969891   -4.17
#> 3 pop1   7560  1970366   -4.14
#> 4 pop1   8251  2156564    4.13
#> 5 pop1   7713  2009830   -4.03
tidypopgen::gt_lookup_loci(x_vcf, top)[
  , c("group", "name", "position", "nsl_std")
]
#> # A tibble: 5 × 4
#>   group name      position nsl_std
#>   <chr> <chr>        <int>   <dbl>
#> 1 pop1  1_2150501  2150501   -4.39
#> 2 pop1  1_1969891  1969891   -4.17
#> 3 pop1  1_1970366  1970366   -4.14
#> 4 pop1  1_2156564  2156564    4.13
#> 5 pop1  1_2009830  2009830   -4.03
```

Functions that take the name of a locus, such as
[`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/dev/reference/ehh_decay.md),
take its integer name, and their results can be looked up in the same
way:

``` r

decay_vcf <- ehh_decay(x_vcf, locus = top$name[1], window = 1e5)
head(tidypopgen::gt_lookup_loci(x_vcf, decay_vcf))
#> # A tibble: 6 × 8
#>   name      chromosome position distance genetic_distance   ehh1  ehh0    ehh
#>   <chr>     <fct>         <int>    <int>            <dbl>  <dbl> <dbl>  <dbl>
#> 1 1_2051607 1           2051607   -98894          -0.0989 0.0338 0.234 0.0857
#> 2 1_2052250 1           2052250   -98251          -0.0983 0.0338 0.234 0.0857
#> 3 1_2054026 1           2054026   -96475          -0.0965 0.0338 0.234 0.0857
#> 4 1_2054390 1           2054390   -96111          -0.0961 0.0338 0.234 0.0857
#> 5 1_2054768 1           2054768   -95733          -0.0957 0.0338 0.234 0.0857
#> 6 1_2058879 1           2058879   -91622          -0.0916 0.0338 0.234 0.0857
```

[`tidypopgen::gt_restore_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
puts the original names back into the `gen_tibble`, e.g. once it has
been reduced to a region of interest. See
[`?tidypopgen::gt_lookup_loci`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
for details.

## EHH decay

EHH around a focal locus, for haplotypes carrying the alternate (`ehh1`)
and reference (`ehh0`) allele, and for all haplotypes (`ehh`). The focal
locus here is 30 kb from the selected site of `pop1`:

``` r

x_grouped <- dplyr::group_by(x, population)
decay <- ehh_decay(x_grouped, locus = "1_1970366", window = 3e5)
head(decay)
#> # A tibble: 6 × 9
#>   group name    chromosome position distance genetic_distance   ehh1  ehh0   ehh
#>   <chr> <chr>   <fct>         <int>    <int>            <dbl>  <dbl> <dbl> <dbl>
#> 1 pop1  1_1670… 1           1670825  -299541           -0.300 0.0128 0.182 0.138
#> 2 pop1  1_1677… 1           1677569  -292797           -0.293 0.0128 0.182 0.138
#> 3 pop1  1_1684… 1           1684603  -285763           -0.286 0.0128 0.182 0.138
#> 4 pop1  1_1685… 1           1685723  -284643           -0.285 0.0128 0.182 0.138
#> 5 pop1  1_1686… 1           1686055  -284311           -0.284 0.0128 0.182 0.138
#> 6 pop1  1_1687… 1           1687400  -282966           -0.283 0.0128 0.182 0.138
```

``` r

library(ggplot2)
decay_long <- tidyr::pivot_longer(decay, c(ehh1, ehh0),
  names_to = "allele", values_to = "EHH"
)
ggplot(decay_long, aes(distance / 1000, EHH, colour = allele)) +
  geom_step() +
  facet_wrap(~group) +
  labs(x = "distance from the focal locus (kb)") +
  theme_minimal()
```

![](tidygensel_files/figure-html/unnamed-chunk-11-1.png)

In `pop1`, the haplotypes carrying the reference allele, which rose in
frequency with the beneficial allele, remain long (EHH is still about
0.5 100 kb away); in `pop2`, where there was no sweep, EHH decays within
a few tens of kb.

## iHS and nSL

[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)
returns one row per locus (and per group for grouped `gen_tibble`s),
with the integrated EHH of each allele, the unstandardised score, the
score standardised in bins of allele frequency (as selscan’s `norm`),
and a `status` column explaining why loci have no score:

``` r

ihs <- loci_ihs(x_grouped)
ihs
#> # A tibble: 29,844 × 10
#>    group name   chromosome position  freq  ihh1  ihh0   ihs ihs_std status  
#>    <chr> <chr>  <fct>         <int> <dbl> <dbl> <dbl> <dbl>   <dbl> <fct>   
#>  1 pop1  1_3    1                 3  0.12    NA    NA    NA      NA edge    
#>  2 pop1  1_70   1                70  0.21    NA    NA    NA      NA edge    
#>  3 pop1  1_401  1               401  0.88    NA    NA    NA      NA edge    
#>  4 pop1  1_445  1               445  0.12    NA    NA    NA      NA edge    
#>  5 pop1  1_492  1               492  0.05    NA    NA    NA      NA edge    
#>  6 pop1  1_1383 1              1383  0.21    NA    NA    NA      NA edge    
#>  7 pop1  1_1913 1              1913  0       NA    NA    NA      NA not_core
#>  8 pop1  1_1985 1              1985  0       NA    NA    NA      NA not_core
#>  9 pop1  1_2152 1              2152  0       NA    NA    NA      NA not_core
#> 10 pop1  1_2464 1              2464  0.02    NA    NA    NA      NA not_core
#> # ℹ 29,834 more rows
table(ihs$group, ihs$status)
#>       
#>        not_core   ok edge  gap hets too_few zero_ihh
#>   pop1     9424 4317 1181    0    0       0        0
#>   pop2     9010 4908 1004    0    0       0        0
```

Loci with a minor allele frequency below 5% are not used (`maf`), and
the extension of a core stops when EHH decays below `cutoff` for both
alleles, or after `max_extend` bp. A core is skipped if its extension
reaches the end of the chromosome before stopping (unless
`trunc_ok = TRUE`), or a gap between loci longer than `max_gap`. By
default distances come from the genetic map in the `genetic_dist` column
of the loci table; use `map = "physical"` to use physical distances
instead.

nSL measures the extension in number of loci, and does not need a
genetic map. It has no EHH cutoff: each curve is integrated until all
its haplotypes are distinct, up to `max_extend` loci (100 by default):

``` r

nsl <- loci_nsl(x_grouped)
summary(nsl$nsl_std)
#>     Min.  1st Qu.   Median     Mean  3rd Qu.     Max.      NAs 
#> -4.38907 -0.62413  0.06616  0.00000  0.68992  4.12951    19113
```

``` r

library(ggplot2)
ggplot(ihs[!is.na(ihs$ihs_std), ], aes(position / 1e6, abs(ihs_std))) +
  geom_point(size = 0.5) +
  geom_vline(xintercept = 2, colour = "red", alpha = 0.5) +
  facet_wrap(~group, ncol = 1) +
  labs(x = "position (Mb)", y = "|standardised iHS|") +
  theme_minimal()
```

![](tidygensel_files/figure-html/unnamed-chunk-14-1.png)

Extreme scores cluster around the sweep of `pop1` (red line), while
`pop2` shows only the scattered extreme scores expected under
neutrality.

When scans are run separately (e.g. per chromosome), the scores should
be standardised again across the whole genome with
[`standardise_by_freq()`](https://evolecolgroup.github.io/tidygensel/dev/reference/standardise_by_freq.md).

## XP-EHH and XP-nSL

Cross-population statistics compare a population (`pop_a`) with a
reference (`pop_b`); positive scores indicate longer haplotypes in
`pop_a`. They use the loci that segregate in the two populations pooled
(at any frequency), and extend each core until the EHH of the pooled
sample decays to the cutoff:

``` r

xpehh <- loci_xpehh(x_grouped, pop_a = "pop1", pop_b = "pop2")
xpehh[xpehh$status == "ok", ]
#> # A tibble: 14,801 × 10
#>    name    chromosome position freq_a freq_b   ihh_a   ihh_b  xpehh xpehh_std
#>    <chr>   <fct>         <int>  <dbl>  <dbl>   <dbl>   <dbl>  <dbl>     <dbl>
#>  1 1_15834 1             15834   0.67   0.44 0.00502 0.00418 0.0793    -0.179
#>  2 1_16673 1             16673   0.02   0    0.00595 0.00515 0.0629    -0.236
#>  3 1_17142 1             17142   0      0.06 0.00613 0.00487 0.0999    -0.107
#>  4 1_17315 1             17315   0      0.01 0.00631 0.00517 0.0868    -0.153
#>  5 1_17373 1             17373   0.43   0.14 0.00524 0.00471 0.0461    -0.295
#>  6 1_17617 1             17617   0.06   0.12 0.00549 0.00470 0.0673    -0.221
#>  7 1_17689 1             17689   0      0.01 0.00600 0.00496 0.0829    -0.166
#>  8 1_17778 1             17778   0      0.01 0.00600 0.00497 0.0820    -0.169
#>  9 1_17948 1             17948   0.17   0.06 0.00561 0.00458 0.0881    -0.148
#> 10 1_18060 1             18060   0      0.01 0.00577 0.00460 0.0982    -0.113
#> # ℹ 14,791 more rows
#> # ℹ 1 more variable: status <fct>
```

## iHH12

iHH12 integrates the homozygosity of all haplotypes after pooling the
two most frequent ones (EHH12) until it decays to the cutoff, which
makes it sensitive to soft sweeps:

``` r

ihh12 <- loci_ihh12(x_grouped)
ihh12[ihh12$status == "ok", ]
#> # A tibble: 11,063 × 8
#>    group name    chromosome position  freq  ihh12 ihh12_std status
#>    <chr> <chr>   <fct>         <int> <dbl>  <dbl>     <dbl> <fct> 
#>  1 pop1  1_42147 1             42147  0.21 0.0178    -0.636 ok    
#>  2 pop1  1_42815 1             42815  0.09 0.0180    -0.634 ok    
#>  3 pop1  1_43443 1             43443  0.13 0.0179    -0.634 ok    
#>  4 pop1  1_43614 1             43614  0.22 0.0174    -0.640 ok    
#>  5 pop1  1_43914 1             43914  0.31 0.0167    -0.650 ok    
#>  6 pop1  1_44775 1             44775  0.5  0.0173    -0.642 ok    
#>  7 pop1  1_45548 1             45548  0.18 0.0170    -0.646 ok    
#>  8 pop1  1_45633 1             45633  0.28 0.0176    -0.639 ok    
#>  9 pop1  1_45707 1             45707  0.22 0.0175    -0.640 ok    
#> 10 pop1  1_45901 1             45901  0.28 0.0185    -0.627 ok    
#> # ℹ 11,053 more rows
```

## Unphased data

For unphased data (or with `phased = FALSE`), each individual’s
multilocus genotype is treated as a haplotype, as in selscan 2.0. The
unphased scores compare individuals homozygous for each allele at the
core with the other individuals (for nSL, the curves of the other
individuals are integrated until all individuals are distinct, as in
selscan v3):

``` r

ihs_unphased <- loci_ihs(x_grouped, phased = FALSE)
ihs_unphased[ihs_unphased$status == "ok", c(
  "group", "name", "freq", "lr2", "lr0", "ihs", "ihs_std"
)]
#> # A tibble: 5,432 × 7
#>    group name     freq      lr2    lr0    ihs ihs_std
#>    <chr> <chr>   <dbl>    <dbl>  <dbl>  <dbl>   <dbl>
#>  1 pop1  1_35378  0.62  0.162   0.788  -0.788  NA    
#>  2 pop1  1_35544  0.52  0.408   0.239   0.408   0.197
#>  3 pop1  1_36350  0.52  0.411   0.242   0.411   0.202
#>  4 pop1  1_36858  0.22  0.424   0.0210  0.424  -0.376
#>  5 pop1  1_37836  0.25  0.421   0.0943  0.421  -0.277
#>  6 pop1  1_38103  0.25  0.458   0.107   0.458  -0.218
#>  7 pop1  1_38178  0.61  0.290   0.375  -0.375  -0.738
#>  8 pop1  1_39098  0.61  0.284   0.364  -0.364  -0.721
#>  9 pop1  1_39943  0.75 -0.00121 0.533  -0.533  -0.564
#> 10 pop1  1_40585  0.58  0.193   0.600  -0.600  -0.733
#> # ℹ 5,422 more rows
```

## Several statistics at once

Most of the time of a scan goes into sorting the haplotypes along the
chromosome (see “How it works” below), which is the same for every
statistic, and iHS and nSL (or XP-EHH and XP-nSL) also use the same EHH
curves.
[`loci_ehh_stats()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
computes several statistics in one pass, so that iHS and nSL together
take little more time than iHS alone: each statistic is given as a named
argument, built with
[`stat_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
[`stat_nsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
[`stat_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
[`stat_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md)
or
[`stat_xpnsl()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ehh_stats.md),
which take the same arguments, with the same defaults, as the matching
`loci_*()` function:

``` r

res <- loci_ehh_stats(
  x_grouped,
  ihs = stat_ihs(),
  nsl = stat_nsl(max_extend = 200),
  ihh12 = stat_ihh12()
)
names(res)
#> [1] "ihs"   "nsl"   "ihh12"
res$nsl[res$nsl$status == "ok", ]
#> # A tibble: 10,610 × 10
#>    group name     chromosome position  freq   sl1   sl0     nsl nsl_std status
#>    <chr> <chr>    <fct>         <int> <dbl> <dbl> <dbl>   <dbl>   <dbl> <fct> 
#>  1 pop1  1_133188 1            133188  0.05 173.   26.3  0.818   0.354  ok    
#>  2 pop1  1_133265 1            133265  0.08 284.   23.8  1.08    1.36   ok    
#>  3 pop1  1_133344 1            133344  0.17 193.   23.9  0.907   1.88   ok    
#>  4 pop1  1_134188 1            134188  0.32  74.5  29.9  0.397   0.440  ok    
#>  5 pop1  1_135333 1            135333  0.05 336.   26.3  1.11    1.05   ok    
#>  6 pop1  1_135866 1            135866  0.15 132.   29.3  0.652   0.462  ok    
#>  7 pop1  1_136171 1            136171  0.1  109.   28.3  0.584   0.0457 ok    
#>  8 pop1  1_136438 1            136438  0.48  47.4  42.7  0.0453 -0.256  ok    
#>  9 pop1  1_136982 1            136982  0.58  37.0  56.3 -0.182  NA      ok    
#> 10 pop1  1_138715 1            138715  0.15 131.   28.8  0.659   0.479  ok    
#> # ℹ 10,600 more rows
```

The result is a list with one tibble per argument, named after it; each
is identical to that of the separate call, e.g. `res$nsl` to
`loci_nsl(x_grouped, max_extend = 200)`:

``` r

identical(res$ihs, loci_ihs(x_grouped))
#> [1] TRUE
```

The arguments of the call (`maf`, `keep_low_freq`, `phased`, `n_cores`)
apply to all statistics; `maf` and `keep_low_freq` are only defaults,
which a statistic can override (`stat_ihs(maf = 0.1)`). The same
statistic can be given several times with different parameters, e.g.
`ihs = stat_ihs(), ihs_c10 = stat_ihs(cutoff = 0.1)`. Statistics that
use the same loci (the same `maf` and `keep_low_freq`, and the same map)
share one pass; the others get a pass of their own, still in the same
call.

The two cross-population statistics are computed together in the same
way, with `pop_a` and `pop_b` given in the call:

``` r

xp <- loci_ehh_stats(
  x_grouped,
  xpehh = stat_xpehh(),
  xpnsl = stat_xpnsl(),
  pop_a = "pop1", pop_b = "pop2"
)
xp$xpnsl[xp$xpnsl$status == "ok", ]
#> # A tibble: 14,801 × 10
#>    name    chromosome position freq_a freq_b  sl_a  sl_b  xpnsl xpnsl_std status
#>    <chr>   <fct>         <int>  <dbl>  <dbl> <dbl> <dbl>  <dbl>     <dbl> <fct> 
#>  1 1_15834 1             15834   0.67   0.44  23.7  19.9 0.0760  -0.0833  ok    
#>  2 1_16673 1             16673   0.02   0     27.1  23.8 0.0577  -0.170   ok    
#>  3 1_17142 1             17142   0      0.06  28.0  22.6 0.0932  -0.00112 ok    
#>  4 1_17315 1             17315   0      0.01  28.6  24.1 0.0743  -0.0911  ok    
#>  5 1_17373 1             17373   0.43   0.14  24.7  22.4 0.0418  -0.246   ok    
#>  6 1_17617 1             17617   0.06   0.12  26.7  22.4 0.0757  -0.0844  ok    
#>  7 1_17689 1             17689   0      0.01  29.3  24.2 0.0832  -0.0487  ok    
#>  8 1_17778 1             17778   0      0.01  29.3  24.2 0.0816  -0.0563  ok    
#>  9 1_17948 1             17948   0.17   0.06  27.4  22.5 0.0859  -0.0362  ok    
#> 10 1_18060 1             18060   0      0.01  28.3  22.6 0.0975   0.0194  ok    
#> # ℹ 14,791 more rows
```

Within-population and cross-population statistics need separate calls.
The command-line program gensel offers the same with a list of
statistics (e.g. `gensel ihs,nsl,xpehh`), and also mixes the two kinds
in one run.

## How it works

selscan extends haplotypes outwards from each core locus until EHH
decays. `tidygensel` instead sweeps each chromosome once in each
direction with a positional Burrows-Wheeler transform (Durbin 2014),
which keeps the haplotypes sorted so that, at each core, the length of
the shared haplotype of every pair is known. EHH is then a step function
of the distance from the core, which is integrated exactly with
selscan’s rules. Genotypes are read directly from the file backed
matrix, and are never copied into memory.

## References

Durbin R (2014) Efficient haplotype matching and storage using the
positional Burrows-Wheeler transform (PBWT). Bioinformatics 30:
1266-1272.

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream
analysis with selscan. Human Population Genetics and Genomics 6(2):
0005. <https://doi.org/10.47248/hpgg2606020005>

Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded
program to perform EHH-based scans for positive selection. Molecular
Biology and Evolution 31: 2824-2827.

Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
Bioinformatics 40: btae006.

Voight BF, Kudaravalli S, Wen X, Pritchard JK (2006) A map of recent
positive selection in the human genome. PLoS Biology 4: e72.
