# Scans for positive selection with tidygensel

`tidygensel` computes haplotype-based statistics to detect positive
selection on `gen_tibble` objects from `tidypopgen`:

- the decay of extended haplotype homozygosity (EHH) around a locus
  ([`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/reference/ehh_decay.md));
- the integrated haplotype score, iHS
  ([`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md)),
  and the number of segregating sites by length, nSL
  ([`loci_nsl()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md)),
  within a population;
- the cross-population EHH, XP-EHH
  ([`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/reference/loci_xpehh.md)),
  and XP-nSL
  ([`loci_xpnsl()`](https://evolecolgroup.github.io/tidygensel/reference/loci_xpehh.md)),
  between two populations;
- iHH12
  ([`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihh12.md)),
  which is sensitive to soft sweeps;
- windows enriched in extreme scores
  ([`windows_extreme_scores()`](https://evolecolgroup.github.io/tidygensel/reference/windows_extreme_scores.md)).

For advice on how to choose statistics and parameters, prepare the data
and interpret the results, see
[`vignette("good_practice")`](https://evolecolgroup.github.io/tidygensel/articles/good_practice.md).

All statistics are available for phased haplotypes, and all except iHH12
(which has no unphased version) for unphased genotypes, following
selscan 2.0 (Szpiech 2024). Their definitions and rules follow selscan
(Szpiech & Hernandez 2014) in its current version, v3.1.0, whose results
they reproduce at every locus where EHH is defined (the only difference:
cores with fewer than two haplotypes, or homozygous individuals,
carrying one of the alleles, which selscan scores; see
[`vignette("good_practice")`](https://evolecolgroup.github.io/tidygensel/articles/good_practice.md));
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
small example dataset (two populations of 62 individuals, 2000 loci; the
example data of selscan):

``` r

x <- example_phased_gt()
x
#> # A gen_tibble: 2000 loci
#> # A tibble:     124 × 3
#>    id    population  genotypes
#>    <chr> <chr>      <vctr_SNP>
#>  1 p1_1  pop1        [0,0,...]
#>  2 p1_2  pop1        [0,0,...]
#>  3 p1_3  pop1        [0,1,...]
#>  4 p1_4  pop1        [0,1,...]
#>  5 p1_5  pop1        [0,0,...]
#>  6 p1_6  pop1        [0,0,...]
#>  7 p1_7  pop1        [0,0,...]
#>  8 p1_8  pop1        [0,0,...]
#>  9 p1_9  pop1        [0,0,...]
#> 10 p1_10 pop1        [0,0,...]
#> # ℹ 114 more rows
is_phased(x)
#> [1] TRUE
# allele frequencies, as for any gen_tibble
head(tidypopgen::loci_alt_freq(x))
#> [1] 0.004032258 0.177419355 0.004032258 0.004032258 0.375000000 0.012096774
```

[`show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/reference/show_haplotypes.html)
returns the haplotypes of a subset of individuals and loci:

``` r

show_haplotypes(x, indiv_indices = 1:3, loci_indices = 1:8)
#>        Locus0 Locus1 Locus2 Locus3 Locus4 Locus5 Locus6 Locus7
#> p1_1_1      0      0      0      0      0      0      0      0
#> p1_1_2      0      0      0      0      1      0      0      0
#> p1_2_1      0      0      0      0      0      0      0      0
#> p1_2_2      0      0      0      0      0      0      0      0
#> p1_3_1      0      0      0      0      1      0      0      0
#> p1_3_2      0      1      0      0      0      0      0      0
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
#> 1         1     1 1               400            0 A          T         
#> 2         2     2 1               401            0 A          T         
#> 3         3     3 1               402            0 A          T         
#> 4         4     4 1               800            0 A          T         
#> 5         5     5 1               801            0 A          T         
#> 6         6     6 1               802            0 A          T
```

VCF files hold no information on populations or genetic distances. The
populations are added as a column of the `gen_tibble`, and the genetic
distances with
[`gt_add_genetic_dist()`](https://evolecolgroup.github.io/tidygensel/reference/gt_add_genetic_dist.md),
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
#> 1 pop2    449   120800   -2.84
#> 2 pop1    643   180000   -2.22
#> 3 pop1    722   211601   -2.20
#> 4 pop1   1706   528400   -2.14
#> 5 pop1   1421   428000    2.09
tidypopgen::gt_lookup_loci(x_vcf, top)[
  , c("group", "name", "position", "nsl_std")
]
#> # A tibble: 5 × 4
#>   group name      position nsl_std
#>   <chr> <chr>        <int>   <dbl>
#> 1 pop2  Locus448    120800   -2.84
#> 2 pop1  Locus642    180000   -2.22
#> 3 pop1  Locus721    211601   -2.20
#> 4 pop1  Locus1705   528400   -2.14
#> 5 pop1  Locus1420   428000    2.09
```

Functions that take the name of a locus, such as
[`ehh_decay()`](https://evolecolgroup.github.io/tidygensel/reference/ehh_decay.md),
take its integer name (e.g. `locus = top$name[1]`).
[`tidypopgen::gt_restore_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
puts the original names back into the `gen_tibble`, e.g. once it has
been reduced to a region of interest. See
[`?tidypopgen::gt_lookup_loci`](https://evolecolgroup.github.io/tidypopgen/reference/gt_lookup_loci.html)
for details.

## EHH decay

EHH around a focal locus, for haplotypes carrying the alternate (`ehh1`)
and reference (`ehh0`) allele, and for all haplotypes (`ehh`):

``` r

x_grouped <- dplyr::group_by(x, population)
decay <- ehh_decay(x_grouped, locus = "Locus1000", window = 50000)
head(decay)
#> # A tibble: 6 × 8
#>   group name     position distance genetic_distance  ehh1   ehh0    ehh
#>   <chr> <chr>       <int>    <int>            <dbl> <dbl>  <dbl>  <dbl>
#> 1 pop1  Locus867   255601   -48000          -0.0480 0.228 0.0400 0.0338
#> 2 pop1  Locus869   256000   -47601          -0.0476 0.228 0.0400 0.0338
#> 3 pop1  Locus877   258402   -45199          -0.0452 0.228 0.0400 0.0338
#> 4 pop1  Locus878   258799   -44802          -0.0448 0.228 0.0400 0.0338
#> 5 pop1  Locus879   259200   -44401          -0.0444 0.228 0.0400 0.0338
#> 6 pop1  Locus880   260000   -43601          -0.0436 0.228 0.0400 0.0338
```

``` r

library(ggplot2)
decay_long <- tidyr::pivot_longer(decay, c(ehh1, ehh0),
  names_to = "allele", values_to = "EHH"
)
ggplot(decay_long, aes(distance / 1000, EHH, colour = allele)) +
  geom_step() +
  facet_wrap(~group) +
  labs(x = "distance from the focal locus (kb)")
```

![](tidygensel_files/figure-html/unnamed-chunk-10-1.png)

## iHS and nSL

[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/reference/loci_ihs.md)
returns one row per locus (and per group for grouped `gen_tibble`s),
with the integrated EHH of each allele, the unstandardised score, the
score standardised in bins of allele frequency (as selscan’s `norm`),
and a `status` column explaining why loci have no score:

``` r

ihs <- loci_ihs(x_grouped)
ihs
#> # A tibble: 4,000 × 10
#>    group name   chromosome position   freq  ihh1  ihh0   ihs ihs_std status  
#>    <chr> <chr>  <fct>         <int>  <dbl> <dbl> <dbl> <dbl>   <dbl> <fct>   
#>  1 pop1  Locus0 1               400 0         NA    NA    NA      NA not_core
#>  2 pop1  Locus1 1               401 0.0726    NA    NA    NA      NA edge    
#>  3 pop1  Locus2 1               402 0         NA    NA    NA      NA not_core
#>  4 pop1  Locus3 1               800 0         NA    NA    NA      NA not_core
#>  5 pop1  Locus4 1               801 0.419     NA    NA    NA      NA edge    
#>  6 pop1  Locus5 1               802 0.0242    NA    NA    NA      NA not_core
#>  7 pop1  Locus6 1              1200 0.105     NA    NA    NA      NA edge    
#>  8 pop1  Locus7 1              1600 0.0323    NA    NA    NA      NA not_core
#>  9 pop1  Locus8 1              1601 0         NA    NA    NA      NA not_core
#> 10 pop1  Locus9 1              1602 0         NA    NA    NA      NA not_core
#> # ℹ 3,990 more rows
table(ihs$group, ihs$status)
#>       
#>        not_core   ok edge  gap hets too_few zero_ihh
#>   pop1     1215  200  585    0    0       0        0
#>   pop2     1278  238  484    0    0       0        0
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
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max.     NAs 
#> -2.8390 -0.7193  0.1534  0.0000  0.7779  2.0869    3667
```

``` r

library(ggplot2)
ggplot(ihs[ihs$status == "ok", ], aes(position / 1e6, abs(ihs_std))) +
  geom_point(size = 0.5) +
  facet_wrap(~group, ncol = 1) +
  labs(x = "position (Mb)", y = "|standardised iHS|")
#> Warning: Removed 438 rows containing missing values or values outside the scale range
#> (`geom_point()`).
```

![](tidygensel_files/figure-html/unnamed-chunk-13-1.png)

When scans are run separately (e.g. per chromosome), the scores should
be standardised again across the whole genome with
[`standardise_by_freq()`](https://evolecolgroup.github.io/tidygensel/reference/standardise_by_freq.md).

## XP-EHH and XP-nSL

Cross-population statistics compare a population (`pop_a`) with a
reference (`pop_b`); positive scores indicate longer haplotypes in
`pop_a`. They use the loci that segregate in the two populations pooled
(at any frequency), and extend each core until the EHH of the pooled
sample decays to the cutoff:

``` r

xpehh <- loci_xpehh(x_grouped, pop_a = "pop1", pop_b = "pop2")
xpehh[xpehh$status == "ok", ]
#> # A tibble: 1,894 × 10
#>    name    chromosome position  freq_a freq_b   ihh_a   ihh_b    xpehh xpehh_std
#>    <chr>   <fct>         <int>   <dbl>  <dbl>   <dbl>   <dbl>    <dbl>     <dbl>
#>  1 Locus52 1             13200 0       0.0887 0.00475 0.00421  0.0526     0.716 
#>  2 Locus53 1             13201 0       0.137  0.00475 0.00418  0.0551     0.739 
#>  3 Locus54 1             13600 0.226   0.0161 0.00476 0.00483 -0.00713    0.148 
#>  4 Locus55 1             13601 0.589   0.556  0.00432 0.00421  0.0118     0.328 
#>  5 Locus56 1             14000 0.589   0.556  0.00432 0.00421  0.0118     0.328 
#>  6 Locus57 1             14001 0.315   0.387  0.00418 0.00414  0.00455    0.259 
#>  7 Locus58 1             14400 0.00806 0      0.00438 0.00443 -0.00462    0.172 
#>  8 Locus59 1             14800 0.274   0.169  0.00424 0.00429 -0.00506    0.168 
#>  9 Locus60 1             14801 0.0645  0.0161 0.00439 0.00455 -0.0151     0.0719
#> 10 Locus61 1             15200 0.411   0.444  0.00447 0.00435  0.0120     0.330 
#> # ℹ 1,884 more rows
#> # ℹ 1 more variable: status <fct>
```

## iHH12

iHH12 integrates the homozygosity of all haplotypes after pooling the
two most frequent ones (EHH12) until it decays to the cutoff, which
makes it sensitive to soft sweeps:

``` r

ihh12 <- loci_ihh12(x_grouped)
ihh12[ihh12$status == "ok", ]
#> # A tibble: 1,152 × 8
#>    group name     chromosome position   freq   ihh12 ihh12_std status
#>    <chr> <chr>    <fct>         <int>  <dbl>   <dbl>     <dbl> <fct> 
#>  1 pop1  Locus167 1             38803 0.0968 0.00978     -2.10 ok    
#>  2 pop1  Locus168 1             39200 0.185  0.00944     -2.17 ok    
#>  3 pop1  Locus170 1             39202 0.484  0.00989     -2.08 ok    
#>  4 pop1  Locus171 1             39600 0.339  0.0103      -1.99 ok    
#>  5 pop1  Locus176 1             40003 0.0565 0.0103      -1.99 ok    
#>  6 pop1  Locus179 1             40402 0.0887 0.0103      -1.99 ok    
#>  7 pop1  Locus180 1             40403 0.339  0.0104      -1.97 ok    
#>  8 pop1  Locus181 1             41200 0.339  0.0104      -1.97 ok    
#>  9 pop1  Locus185 1             42000 0.621  0.0102      -2.01 ok    
#> 10 pop1  Locus186 1             42001 0.274  0.00948     -2.16 ok    
#> # ℹ 1,142 more rows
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
#> # A tibble: 731 × 7
#>    group name      freq     lr2    lr0    ihs ihs_std
#>    <chr> <chr>    <dbl>   <dbl>  <dbl>  <dbl>   <dbl>
#>  1 pop1  Locus55  0.589  0.191  0.466  -0.466      NA
#>  2 pop1  Locus56  0.589  0.191  0.466  -0.466      NA
#>  3 pop1  Locus61  0.411  0.483  0.195   0.483      NA
#>  4 pop1  Locus62  0.694 -0.0768 0.693  -0.693      NA
#>  5 pop1  Locus75  0.323  0.644  0.153   0.644      NA
#>  6 pop1  Locus93  0.419  0.531  0.0521  0.531      NA
#>  7 pop1  Locus109 0.548  0.355  0.307   0.355      NA
#>  8 pop1  Locus112 0.274  0.782  0.0215  0.782      NA
#>  9 pop1  Locus122 0.290  0.445  0.0349  0.445      NA
#> 10 pop1  Locus123 0.637 -0.0290 0.592  -0.592      NA
#> # ℹ 721 more rows
```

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
