# Example phased data

A small phased
[`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
with 62 diploid individuals from each of two populations (`pop1` and
`pop2`) typed at 2000 loci of a single chromosome, with a genetic map.
These are the first 2000 loci of the two-population example distributed
with selscan (Szpiech & Hernandez 2014), keeping 124 haplotypes per
population. The backing files are written to a temporary directory.

## Usage

``` r
example_phased_gt(backingfile = NULL)
```

## Arguments

- backingfile:

  the path, without extension, of the backing files to create. If `NULL`
  (the default), a temporary file is used.

## Value

a phased `gen_tibble`.

## Examples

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
```
