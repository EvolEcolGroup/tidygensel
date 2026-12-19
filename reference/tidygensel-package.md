# tidygensel: Tidy Scans for Positive Selection

Haplotype-based statistics to detect positive selection (EHH, iHS, nSL,
XP-EHH, XP-nSL and, for phased data only, iHH12), computed on phased or
unphased genotypes stored in 'gen_tibble' objects from the 'tidypopgen'
package. The statistics follow the definitions and conventions of
'selscan' (Szpiech and Hernandez 2014
[doi:10.1093/molbev/msu211](https://doi.org/10.1093/molbev/msu211) ;
Szpiech 2024
[doi:10.1093/bioinformatics/btae006](https://doi.org/10.1093/bioinformatics/btae006)
; Rahman, Smith and Szpiech 2026
[doi:10.47248/hpgg2606020005](https://doi.org/10.47248/hpgg2606020005)
), but are computed with a positional Burrows-Wheeler transform that
streams the genotypes from the file backed matrix, so that all core loci
are scanned in a time that grows with the number of haplotypes times the
number of loci, and depends little on how far haplotype homozygosity
extends.

## See also

Useful links:

- <https://evolecolgroup.github.io/tidygensel/>

- <https://github.com/EvolEcolGroup/tidygensel>

- Report bugs at <https://github.com/EvolEcolGroup/tidygensel/issues>

## Author

**Maintainer**: Andrea Manica <am315@cam.ac.uk>
([ORCID](https://orcid.org/0000-0003-1895-450X)) \[copyright holder\]

Authors:

- Jia-Xu Han ([ORCID](https://orcid.org/0000-0002-6230-2325))

- Andrea Manica <am315@cam.ac.uk>
  ([ORCID](https://orcid.org/0000-0003-1895-450X)) \[copyright holder\]
