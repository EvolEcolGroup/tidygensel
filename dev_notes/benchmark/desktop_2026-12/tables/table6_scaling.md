### Table 6: scaling with the number of haplotypes (cf. Table 6)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| scale_100k | ihs | phased |  1 | - | - | - | - | 4.30s | 3.55s | 0.14 | 2.42 | 24.52s | 3.09s | 0.57 | 0.57 |
| scale_100k | ihs | phased | 16 | 52.16s | 45.64s | 0.17 | 0.17 | 2.00s | 1.24s | 0.17 | 2.45 | 22.67s | 1.24s | 0.59 | 0.60 |
| scale_10k | ihs | phased |  1 | - | - | - | - | 1.11s | 0.42s | 0.13 | 0.33 | 2.17s | 0.37s | 0.07 | 0.07 |
| scale_10k | ihs | phased | 16 | 5.45s | 4.91s | 0.02 | 0.03 | 0.83s | 0.14s | 0.14 | 0.34 | 1.93s | 0.13s | 0.07 | 0.07 |
| scale_500k | ihs | phased |  1 | - | - | - | - | 18.21s | 17.18s | 0.18 | 12.77 | 2:11.2 | 14.83s | 2.63 | 2.64 |
| scale_500k | ihs | phased | 16 | 4:44.2 | 4:07.6 | 0.78 | 0.78 | 9.24s | 8.14s | 0.28 | 12.87 | 2:03.7 | 7.13s | 2.76 | 2.76 |
| scale_50k | ihs | phased |  1 | - | - | - | - | 2.47s | 1.76s | 0.14 | 1.22 | 11.71s | 1.54s | 0.29 | 0.30 |
| scale_50k | ihs | phased | 16 | 25.51s | 22.43s | 0.09 | 0.09 | 1.32s | 0.61s | 0.15 | 1.23 | 10.78s | 0.59s | 0.31 | 0.31 |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


