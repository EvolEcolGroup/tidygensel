### Agreement between gensel and tidygensel

| dataset | stat | phasing | threads | loci gensel | loci tidygensel | values differing | max relative difference | verdict |
|---|---|---|---|---|---|---|---|---|
| chr1 | ihh12 | phased |  1 |  524222 |  524222 |  0 | 1.6e-09 | OK (identical: same 524222 loci, 3 columns, max rel. diff. 1.6e-09) |
| chr1 | ihh12 | phased | 16 |  524222 |  524222 |  0 | 1.6e-09 | OK (identical: same 524222 loci, 3 columns, max rel. diff. 1.6e-09) |
| chr1 | ihs | phased |  1 |  523524 |  523524 |  3 | 1.5e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 3 values differ; worst ihs_std 1.47e-08) |
| chr1 | ihs | phased | 16 |  523524 |  523524 |  3 | 1.5e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 3 values differ; worst ihs_std 1.47e-08) |
| chr1 | ihs | unphased |  1 |  520379 |  520379 |  7 | 8.6e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 7 values differ; worst lr0 8.65e-08) |
| chr1 | ihs | unphased | 16 |  520379 |  520379 |  7 | 8.6e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 7 values differ; worst lr0 8.65e-08) |
| chr1 | nsl | phased |  1 |  523968 |  523968 |  0 | 5e-10 | OK (identical: same 523968 loci, 5 columns, max rel. diff. 5e-10) |
| chr1 | nsl | phased | 16 |  523968 |  523968 |  0 | 5e-10 | OK (identical: same 523968 loci, 5 columns, max rel. diff. 5e-10) |
| chr1 | nsl | unphased |  1 |  520639 |  520639 |  0 | 5e-10 | OK (identical: same 520639 loci, 9 columns, max rel. diff. 5e-10) |
| chr1 | nsl | unphased | 16 |  520639 |  520639 |  0 | 5e-10 | OK (identical: same 520639 loci, 9 columns, max rel. diff. 5e-10) |
| chr10 | ihh12 | phased |  1 |  350496 |  350496 |  0 | 5e-10 | OK (identical: same 350496 loci, 3 columns, max rel. diff. 5e-10) |
| chr10 | ihh12 | phased | 16 |  350496 |  350496 |  0 | 5e-10 | OK (identical: same 350496 loci, 3 columns, max rel. diff. 5e-10) |
| chr10 | ihs | phased |  1 |  349237 |  349237 |  0 | 5e-10 | OK (identical: same 349237 loci, 5 columns, max rel. diff. 5e-10) |
| chr10 | ihs | phased | 16 |  349237 |  349237 |  0 | 5e-10 | OK (identical: same 349237 loci, 5 columns, max rel. diff. 5e-10) |
| chr10 | ihs | unphased |  1 |  346890 |  346890 |  0 | 1e-09 | OK (identical: same 346890 loci, 9 columns, max rel. diff. 1e-09) |
| chr10 | ihs | unphased | 16 |  346890 |  346890 |  0 | 1e-09 | OK (identical: same 346890 loci, 9 columns, max rel. diff. 1e-09) |
| chr10 | nsl | phased |  1 |  350510 |  350510 |  0 | 5e-10 | OK (identical: same 350510 loci, 5 columns, max rel. diff. 5e-10) |
| chr10 | nsl | phased | 16 |  350510 |  350510 |  0 | 5e-10 | OK (identical: same 350510 loci, 5 columns, max rel. diff. 5e-10) |
| chr10 | nsl | unphased |  1 |  348145 |  348145 |  0 | 5e-10 | OK (identical: same 348145 loci, 9 columns, max rel. diff. 5e-10) |
| chr10 | nsl | unphased | 16 |  348145 |  348145 |  0 | 5e-10 | OK (identical: same 348145 loci, 9 columns, max rel. diff. 5e-10) |
| chr19 | ihh12 | phased |  1 |  161992 |  161992 |  0 | 5e-10 | OK (identical: same 161992 loci, 3 columns, max rel. diff. 5e-10) |
| chr19 | ihh12 | phased | 16 |  161992 |  161992 |  0 | 5e-10 | OK (identical: same 161992 loci, 3 columns, max rel. diff. 5e-10) |
| chr19 | ihs | phased |  1 |  161871 |  161871 |  0 | 5e-10 | OK (identical: same 161871 loci, 5 columns, max rel. diff. 5e-10) |
| chr19 | ihs | phased | 16 |  161871 |  161871 |  0 | 5e-10 | OK (identical: same 161871 loci, 5 columns, max rel. diff. 5e-10) |
| chr19 | ihs | unphased |  1 |  161106 |  161106 |  0 | 5e-10 | OK (identical: same 161106 loci, 9 columns, max rel. diff. 5e-10) |
| chr19 | ihs | unphased | 16 |  161106 |  161106 |  0 | 5e-10 | OK (identical: same 161106 loci, 9 columns, max rel. diff. 5e-10) |
| chr19 | nsl | phased |  1 |  162283 |  162283 |  0 | 5e-10 | OK (identical: same 162283 loci, 5 columns, max rel. diff. 5e-10) |
| chr19 | nsl | phased | 16 |  162283 |  162283 |  0 | 5e-10 | OK (identical: same 162283 loci, 5 columns, max rel. diff. 5e-10) |
| chr19 | nsl | unphased |  1 |  161296 |  161296 |  0 | 5e-10 | OK (identical: same 161296 loci, 9 columns, max rel. diff. 5e-10) |
| chr19 | nsl | unphased | 16 |  161296 |  161296 |  0 | 5e-10 | OK (identical: same 161296 loci, 9 columns, max rel. diff. 5e-10) |
| chr19_small | ihh12 | phased |  1 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 3 columns, max rel. diff. 5e-10) |
| chr19_small | ihh12 | phased | 16 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 3 columns, max rel. diff. 5e-10) |
| chr19_small | ihs | phased |  1 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 5 columns, max rel. diff. 5e-10) |
| chr19_small | ihs | phased | 16 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 5 columns, max rel. diff. 5e-10) |
| chr19_small | ihs | unphased |  1 |   12111 |   12111 |  0 | 5e-10 | OK (identical: same 12111 loci, 9 columns, max rel. diff. 5e-10) |
| chr19_small | ihs | unphased | 16 |   12111 |   12111 |  0 | 5e-10 | OK (identical: same 12111 loci, 9 columns, max rel. diff. 5e-10) |
| chr19_small | nsl | phased |  1 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 5 columns, max rel. diff. 5e-10) |
| chr19_small | nsl | phased | 16 |   12123 |   12123 |  0 | 5e-10 | OK (identical: same 12123 loci, 5 columns, max rel. diff. 5e-10) |
| chr19_small | nsl | unphased |  1 |   12111 |   12111 |  0 | 5e-10 | OK (identical: same 12111 loci, 9 columns, max rel. diff. 5e-10) |
| chr19_small | nsl | unphased | 16 |   12111 |   12111 |  0 | 5e-10 | OK (identical: same 12111 loci, 9 columns, max rel. diff. 5e-10) |
| chr6 | ihh12 | phased |  1 |  461333 |  461333 |  0 | 5e-10 | OK (identical: same 461333 loci, 3 columns, max rel. diff. 5e-10) |
| chr6 | ihh12 | phased | 16 |  461333 |  461333 |  0 | 5e-10 | OK (identical: same 461333 loci, 3 columns, max rel. diff. 5e-10) |
| chr6 | ihs | phased |  1 |  461292 |  461292 |  0 | 5e-10 | OK (identical: same 461292 loci, 5 columns, max rel. diff. 5e-10) |
| chr6 | ihs | phased | 16 |  461292 |  461292 |  0 | 5e-10 | OK (identical: same 461292 loci, 5 columns, max rel. diff. 5e-10) |
| chr6 | ihs | unphased |  1 |  458362 |  458362 |  0 | 5e-10 | OK (identical: same 458362 loci, 9 columns, max rel. diff. 5e-10) |
| chr6 | ihs | unphased | 16 |  458362 |  458362 |  0 | 5e-10 | OK (identical: same 458362 loci, 9 columns, max rel. diff. 5e-10) |
| chr6 | nsl | phased |  1 |  461237 |  461237 |  0 | 5e-10 | OK (identical: same 461237 loci, 5 columns, max rel. diff. 5e-10) |
| chr6 | nsl | phased | 16 |  461237 |  461237 |  0 | 5e-10 | OK (identical: same 461237 loci, 5 columns, max rel. diff. 5e-10) |
| chr6 | nsl | unphased |  1 |  458249 |  458249 |  0 | 5e-10 | OK (identical: same 458249 loci, 9 columns, max rel. diff. 5e-10) |
| chr6 | nsl | unphased | 16 |  458249 |  458249 |  0 | 5e-10 | OK (identical: same 458249 loci, 9 columns, max rel. diff. 5e-10) |
| scale_100k | ihs | phased |  1 |   11832 |   11832 |  0 | 4.9e-10 | OK (identical: same 11832 loci, 5 columns, max rel. diff. 4.9e-10) |
| scale_100k | ihs | phased | 16 |   11832 |   11832 |  0 | 4.9e-10 | OK (identical: same 11832 loci, 5 columns, max rel. diff. 4.9e-10) |
| scale_100k | ihs | unphased |  1 |   11832 |   11832 |  0 | 5e-10 | OK (identical: same 11832 loci, 9 columns, max rel. diff. 5e-10) |
| scale_100k | ihs | unphased | 16 |   11832 |   11832 |  0 | 5e-10 | OK (identical: same 11832 loci, 9 columns, max rel. diff. 5e-10) |
| scale_10k | ihs | phased |  1 |   11986 |   11986 |  0 | 5e-10 | OK (identical: same 11986 loci, 5 columns, max rel. diff. 5e-10) |
| scale_10k | ihs | phased | 16 |   11986 |   11986 |  0 | 5e-10 | OK (identical: same 11986 loci, 5 columns, max rel. diff. 5e-10) |
| scale_10k | ihs | unphased |  1 |   11986 |   11986 |  0 | 5e-10 | OK (identical: same 11986 loci, 9 columns, max rel. diff. 5e-10) |
| scale_10k | ihs | unphased | 16 |   11986 |   11986 |  0 | 5e-10 | OK (identical: same 11986 loci, 9 columns, max rel. diff. 5e-10) |
| scale_500k | ihs | phased |  1 |   11136 |   11136 |  0 | 5e-10 | OK (identical: same 11136 loci, 5 columns, max rel. diff. 5e-10) |
| scale_500k | ihs | phased | 16 |   11136 |   11136 |  0 | 5e-10 | OK (identical: same 11136 loci, 5 columns, max rel. diff. 5e-10) |
| scale_500k | ihs | unphased |  1 |   11136 |   11136 |  0 | 5e-10 | OK (identical: same 11136 loci, 9 columns, max rel. diff. 5e-10) |
| scale_500k | ihs | unphased | 16 |   11136 |   11136 |  0 | 5e-10 | OK (identical: same 11136 loci, 9 columns, max rel. diff. 5e-10) |
| scale_50k | ihs | phased |  1 |   11963 |   11963 |  0 | 5e-10 | OK (identical: same 11963 loci, 5 columns, max rel. diff. 5e-10) |
| scale_50k | ihs | phased | 16 |   11963 |   11963 |  0 | 5e-10 | OK (identical: same 11963 loci, 5 columns, max rel. diff. 5e-10) |
| scale_50k | ihs | unphased |  1 |   11963 |   11963 |  0 | 5e-10 | OK (identical: same 11963 loci, 9 columns, max rel. diff. 5e-10) |
| scale_50k | ihs | unphased | 16 |   11963 |   11963 |  0 | 5e-10 | OK (identical: same 11963 loci, 9 columns, max rel. diff. 5e-10) |
| sim_neutral | ihh12 | phased |  1 | 1171923 | 1171923 |  5 | 1.2e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 5 values differ; worst ihh12_std 1.22e-07) |
| sim_neutral | ihh12 | phased | 16 | 1171923 | 1171923 |  5 | 1.2e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 5 values differ; worst ihh12_std 1.22e-07) |
| sim_neutral | ihs | phased |  1 | 1171923 | 1171923 |  3 | 1.6e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 3 values differ; worst ihs_std 1.62e-08) |
| sim_neutral | ihs | phased | 16 | 1171923 | 1171923 |  3 | 1.6e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 3 values differ; worst ihs_std 1.62e-08) |
| sim_neutral | ihs | unphased |  1 | 1171923 | 1171923 |  2 | 2.1e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 2 values differ; worst ihs_std 2.12e-08) |
| sim_neutral | ihs | unphased | 16 | 1171923 | 1171923 |  2 | 2.1e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 2 values differ; worst ihs_std 2.12e-08) |
| sim_neutral | nsl | phased |  1 | 1171923 | 1171923 |  0 | 5e-10 | OK (identical: same 1171923 loci, 5 columns, max rel. diff. 5e-10) |
| sim_neutral | nsl | phased | 16 | 1171923 | 1171923 |  0 | 5e-10 | OK (identical: same 1171923 loci, 5 columns, max rel. diff. 5e-10) |
| sim_neutral | nsl | unphased |  1 | 1171923 | 1171923 |  0 | 5e-10 | OK (identical: same 1171923 loci, 9 columns, max rel. diff. 5e-10) |
| sim_neutral | nsl | unphased | 16 | 1171923 | 1171923 |  0 | 5e-10 | OK (identical: same 1171923 loci, 9 columns, max rel. diff. 5e-10) |
| sim_sweep | ihh12 | phased |  1 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 3 columns, max rel. diff. 5e-10) |
| sim_sweep | ihh12 | phased | 16 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 3 columns, max rel. diff. 5e-10) |
| sim_sweep | ihs | phased |  1 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 5 columns, max rel. diff. 5e-10) |
| sim_sweep | ihs | phased | 16 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 5 columns, max rel. diff. 5e-10) |
| sim_sweep | ihs | unphased |  1 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 9 columns, max rel. diff. 5e-10) |
| sim_sweep | ihs | unphased | 16 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 9 columns, max rel. diff. 5e-10) |
| sim_sweep | nsl | phased |  1 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 5 columns, max rel. diff. 5e-10) |
| sim_sweep | nsl | phased | 16 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 5 columns, max rel. diff. 5e-10) |
| sim_sweep | nsl | unphased |  1 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 9 columns, max rel. diff. 5e-10) |
| sim_sweep | nsl | unphased | 16 |   54454 |   54454 |  0 | 5e-10 | OK (identical: same 54454 loci, 9 columns, max rel. diff. 5e-10) |
| xp_chr1 | xpehh | phased |  1 | 1326408 | 1326408 | 12 | 1.2e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 12 values differ; worst xpehh 1.18e-07) |
| xp_chr1 | xpehh | phased | 16 | 1326408 | 1326408 | 12 | 1.2e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 12 values differ; worst xpehh 1.18e-07) |
| xp_chr1 | xpehh | unphased |  1 | 1326556 | 1326556 | 80 | 2.3e-06 | FAILURE (0 only in gensel, 0 only in tidygensel, 80 values differ; worst xpehh_std 2.31e-06) |
| xp_chr1 | xpehh | unphased | 16 | 1326556 | 1326556 | 80 | 2.3e-06 | FAILURE (0 only in gensel, 0 only in tidygensel, 80 values differ; worst xpehh_std 2.31e-06) |
| xp_chr1 | xpnsl | phased |  1 | 1328142 | 1328142 |  0 | 5e-10 | OK (identical: same 1328142 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1 | xpnsl | phased | 16 | 1328142 | 1328142 |  0 | 5e-10 | OK (identical: same 1328142 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1 | xpnsl | unphased |  1 | 1328508 | 1328508 |  0 | 5e-10 | OK (identical: same 1328508 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1 | xpnsl | unphased | 16 | 1328508 | 1328508 |  0 | 5e-10 | OK (identical: same 1328508 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1_small | xpehh | phased |  1 |  294251 |  294251 |  2 | 2.3e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 2 values differ; worst xpehh 2.34e-08) |
| xp_chr1_small | xpehh | phased | 16 |  294251 |  294251 |  2 | 2.3e-08 | FAILURE (0 only in gensel, 0 only in tidygensel, 2 values differ; worst xpehh 2.34e-08) |
| xp_chr1_small | xpehh | unphased |  1 |  294250 |  294250 | 10 | 1.4e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 10 values differ; worst xpehh 1.35e-07) |
| xp_chr1_small | xpehh | unphased | 16 |  294250 |  294250 | 10 | 1.4e-07 | FAILURE (0 only in gensel, 0 only in tidygensel, 10 values differ; worst xpehh 1.35e-07) |
| xp_chr1_small | xpnsl | phased |  1 |  294251 |  294251 |  0 | 5e-10 | OK (identical: same 294251 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1_small | xpnsl | phased | 16 |  294251 |  294251 |  0 | 5e-10 | OK (identical: same 294251 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1_small | xpnsl | unphased |  1 |  294250 |  294250 |  0 | 5e-10 | OK (identical: same 294250 loci, 6 columns, max rel. diff. 5e-10) |
| xp_chr1_small | xpnsl | unphased | 16 |  294250 |  294250 |  0 | 5e-10 | OK (identical: same 294250 loci, 6 columns, max rel. diff. 5e-10) |

<sub>gensel's outputs (its timing runs, one per thread count) against tidygensel's on the same cell: the scored loci, and every value column (frequencies, integrals, scores, standardised scores) to a relative difference of 1e-8 (gensel prints 10 significant digits).</sub>


