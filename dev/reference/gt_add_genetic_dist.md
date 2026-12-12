# Add genetic distances from a genetic map file

Fills the `genetic_dist` column of the loci table of a `gen_tibble` from
a genetic map in the four-column format of PLINK `.map` files, which
selscan and gensel also read: chromosome, locus name, genetic position
(in cM) and physical position (in bp), separated by spaces or tabs, one
locus per line. A `gen_tibble` read from a VCF file has no genetic
distances (they are all 0): add them with this function before computing
statistics on the genetic map (the default `map = "genetic"` of
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md)
and
[`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md)).

## Usage

``` r
gt_add_genetic_dist(.x, map_file)
```

## Arguments

- .x:

  a `gen_tibble`.

- map_file:

  the path of the genetic map file.

## Value

`.x`, with the `genetic_dist` column of its loci table (see
[`tidypopgen::show_loci()`](https://evolecolgroup.github.io/tidypopgen/reference/show_loci.html))
set to the genetic positions (in cM) of the map.

## Details

Each locus of `.x` gets the genetic position of the line of the map with
the same chromosome and physical position; the names of the loci are not
used (they often differ between files, e.g. `.` in VCF files). As in
PLINK, a `chr` prefix of the chromosome names is ignored (in any case),
so that chromosome `chr19` of a VCF file matches chromosome `19` of a
map. Every locus must be in the map; the map may have other loci, in any
order.

The genetic positions are converted from text with the C library's
`strtod()`, which returns the nearest double to each number, as selscan
and gensel do. R's own conversion (used by
[`as.numeric()`](https://rdrr.io/r/base/numeric.html),
[`read.table()`](https://rdrr.io/r/utils/read.table.html) and
[`data.table::fread()`](https://rdrr.io/pkg/data.table/man/fread.html))
is not always correctly rounded: it converts through an 80-bit
`long double` and then rounds to a double, and for numbers that fall
almost exactly halfway between two doubles this double rounding can
return the farther one, one unit in the last place away (on x86-64
Linux, with R 4.5 and 4.6). This happens to about 0.03% of the positions
of a map interpolated to 10 decimal places. The difference is far below
the precision of any genetic map, but where the map is nearly flat it
changes the last digits of the integrals, and so of scores such as
XP-EHH, the logarithm of a ratio close to one. With the map added by
`gt_add_genetic_dist()`, tidygensel uses the same genetic positions as
selscan and gensel. (`gen_tibble()` also reads the genetic distances of
`.bim`, `.map` and `.snp` files with `strtod()` in the development
versions of tidypopgen from December 2026.)

Empty lines and lines starting with `#` are skipped. Files compressed
with gzip, bzip2 or xz are read too.

## See also

[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md),
[`loci_ihh12()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihh12.md)
and
[`loci_xpehh()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_xpehh.md),
which use the `genetic_dist` column of the loci table.

## Examples

``` r
# write the map of the example data to a file
x <- example_phased_gt()
loci <- tidypopgen::show_loci(x)
map_file <- tempfile(fileext = ".map")
utils::write.table(
  loci[, c("chromosome", "name", "genetic_dist", "position")],
  map_file,
  quote = FALSE, row.names = FALSE, col.names = FALSE
)

# remove the genetic distances, then add them back from the file
tidypopgen::show_loci(x)$genetic_dist <- 0
x <- gt_add_genetic_dist(x, map_file)
head(tidypopgen::show_loci(x))
#> # A tibble: 6 × 7
#>   big_index name   chromosome position genetic_dist allele_ref allele_alt
#>       <int> <chr>  <fct>         <int>        <dbl> <chr>      <chr>     
#> 1         1 1_3    1                 3     0.000003 A          T         
#> 2         2 1_70   1                70     0.00007  A          T         
#> 3         3 1_401  1               401     0.000401 A          G         
#> 4         4 1_445  1               445     0.000445 C          G         
#> 5         5 1_492  1               492     0.000492 A          G         
#> 6         6 1_1383 1              1383     0.00138  G          A         
```
