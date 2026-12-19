# Example phased data

A small phased
[`tidypopgen::gen_tibble`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
with 50 diploid individuals from each of two populations (`pop1` and
`pop2`) typed at 14,922 biallelic loci of a chromosome of 4 Mb, with a
genetic map. The data were simulated with msprime (Baumdicker et al.
2022): the two populations (each of 10,000 diploid individuals) split
2,000 generations ago, and in `pop1` a new beneficial allele at 2 Mb
(selection coefficient 0.05) has since swept to a frequency of 0.8 (an
incomplete hard sweep); `pop2` is neutral. The recombination rate is
1e-8 per bp (1 cM per Mb, the genetic map), and the mutation rate
1.25e-8 per bp. The reference allele is the ancestral one. The loci are
named `1_<position>`. The script that simulated them is in the
`data-raw/` folder of the package's source. The backing files are
written to a temporary directory.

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

## References

Baumdicker F, Bisschop G, Goldstein D, et al. (2022) Efficient ancestry
and mutation simulation with msprime 1.0. Genetics 220: iyab229.

## Examples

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
```
