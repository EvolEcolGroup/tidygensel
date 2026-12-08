### All tools on the small datasets: total time relative to gensel's

| dataset | stat | phasing | threads | gensel total | selscan v3.1.0 | tidygensel | rehh | hapbin |
|---|---|---|---|---|---|---|---|---|
| chr19_small | ihh12 | phased |  1 | 3.83s | 5.78 | 0.337 | - | - |
| chr19_small | ihh12 | phased | 16 | 3.50s | 0.766 | 0.257 | - | - |
| chr19_small | ihs | phased |  1 | 3.80s | 7.55 | 0.342 | 141 | 25.5 |
| chr19_small | ihs | phased | 16 | 3.49s | 0.903 | 0.255 | 88 | 2.7 |
| chr19_small | ihs | unphased |  1 | 3.77s | 5.63 | 0.337 | 87.5 | - |
| chr19_small | ihs | unphased | 16 | 3.47s | 0.729 | 0.259 | 85.5 | - |
| chr19_small | nsl | phased |  1 | 3.63s | 4.14 | 0.311 | - | - |
| chr19_small | nsl | phased | 16 | 3.44s | 0.587 | 0.259 | - | - |
| chr19_small | nsl | unphased |  1 | 3.66s | 5.25 | 0.32 | - | - |
| chr19_small | nsl | unphased | 16 | 3.45s | 0.699 | 0.258 | - | - |
| xp_chr1_small | xpehh | phased |  1 | 1.94s | 19.9 | 1.13 | 215 | 16.7 |
| xp_chr1_small | xpehh | phased | 16 | 1.00s | 3.8 | 1.24 | 349 | 3.28 |
| xp_chr1_small | xpehh | unphased |  1 | 1.52s | 12 | 1.18 | 178 | - |
| xp_chr1_small | xpehh | unphased | 16 | 0.95s | 2.13 | 1.28 | 363 | - |
| xp_chr1_small | xpnsl | phased |  1 | 1.63s | 14.2 | 1.2 | - | - |
| xp_chr1_small | xpnsl | phased | 16 | 0.92s | 2.37 | 1.33 | - | - |
| xp_chr1_small | xpnsl | unphased |  1 | 1.42s | 12 | 1.25 | - | - |
| xp_chr1_small | xpnsl | unphased | 16 | 0.87s | 2.08 | 1.38 | - | - |

<sub>Each tool's total time divided by gensel's in the same cell (both read the same VCF file); > n: stopped at the time cap. tidygensel's total includes starting R and loading its packages (about a second), which dominates on the smallest data; its scan time is in table_alltools. Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>


