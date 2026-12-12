# Phased `gen_tibble`s

These are re-exported from tidypopgen, where phased `gen_tibble`s are
defined:

## Details

- [`tidypopgen::gen_tibble()`](https://evolecolgroup.github.io/tidypopgen/reference/gen_tibble.html),
  with `phased = TRUE`, builds one, from a phased VCF file or from a
  matrix of haplotypes;

- [`tidypopgen::is_phased()`](https://evolecolgroup.github.io/tidypopgen/reference/is_phased.html)
  tests whether a `gen_tibble` holds phased genotypes;

- [`tidypopgen::show_haplotypes()`](https://evolecolgroup.github.io/tidypopgen/reference/show_haplotypes.html)
  returns the haplotypes as a matrix;

- [tidypopgen::code_phased](https://evolecolgroup.github.io/tidypopgen/reference/phased_encoding.html)
  and
  [tidypopgen::phased_bytes](https://evolecolgroup.github.io/tidypopgen/reference/phased_encoding.html)
  describe the one byte per genotype encoding they are stored in.

Every statistic in this package works on phased and on unphased
`gen_tibble`s; see
[`loci_ihs()`](https://evolecolgroup.github.io/tidygensel/dev/reference/loci_ihs.md)
for how the choice is made.
