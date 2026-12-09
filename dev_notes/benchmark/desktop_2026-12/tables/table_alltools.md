### All tools on the small datasets (the all-tools comparison)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB | rehh 3.2.3 total | rehh 3.2.3 scan | rehh 3.2.3 allocated GB | rehh 3.2.3 peak RSS GB | hapbin 1.3.0 total | hapbin 1.3.0 scan | hapbin 1.3.0 allocated GB | hapbin 1.3.0 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr19_small | ihh12 | phased |  1 | 22.12s | 20.06s | 0.01 | 0.02 | 1.29s | 0.56s | 0.15 | 0.52 | 3.83s | 0.45s | 0.05 | 0.06 | - | - | - | - | - | - | - | - |
| chr19_small | ihh12 | phased | 16 | 2.68s | 1.61s | 0.02 | 0.02 | 0.90s | 0.16s | 0.15 | 0.52 | 3.50s | 0.12s | 0.06 | 0.06 | - | - | - | - | - | - | - | - |
| chr19_small | ihs | phased |  1 | 28.69s | 26.62s | 0.01 | 0.02 | 1.30s | 0.55s | 0.15 | 0.53 | 3.80s | 0.41s | 0.05 | 0.06 | 8:56.8 | 4:18.9 | 20.55 | 20.83 | 1:36.8 | 1:36.6 | 0.02 | 0.02 |
| chr19_small | ihs | phased | 16 | 3.15s | 2.10s | 0.02 | 0.02 | 0.89s | 0.16s | 0.15 | 0.53 | 3.49s | 0.10s | 0.06 | 0.06 | 5:07.3 | 28.25s | 20.81 | 20.83 | 9.43s | 9.17s | 0.11 | 0.11 |
| chr19_small | ihs | unphased |  1 | 21.24s | 19.21s | 0.02 | 0.02 | 1.27s | 0.53s | 0.15 | 0.53 | 3.77s | 0.39s | 0.05 | 0.06 | 5:29.8 | 51.34s | 20.81 | 20.83 | - | - | - | - |
| chr19_small | ihs | unphased | 16 | 2.53s | 1.51s | 0.02 | 0.02 | 0.90s | 0.14s | 0.15 | 0.53 | 3.47s | 0.08s | 0.05 | 0.06 | 4:56.8 | 8.44s | 20.81 | 20.83 | - | - | - | - |
| chr19_small | nsl | phased |  1 | 15.04s | 13.01s | 0.02 | 0.02 | 1.13s | 0.39s | 0.15 | 0.53 | 3.63s | 0.28s | 0.05 | 0.06 | - | - | - | - | - | - | - | - |
| chr19_small | nsl | phased | 16 | 2.02s | 1.00s | 0.02 | 0.02 | 0.89s | 0.14s | 0.15 | 0.53 | 3.44s | 0.09s | 0.05 | 0.06 | - | - | - | - | - | - | - | - |
| chr19_small | nsl | unphased |  1 | 19.21s | 17.21s | 0.02 | 0.02 | 1.17s | 0.43s | 0.15 | 0.53 | 3.66s | 0.30s | 0.05 | 0.06 | - | - | - | - | - | - | - | - |
| chr19_small | nsl | unphased | 16 | 2.41s | 1.40s | 0.02 | 0.02 | 0.89s | 0.14s | 0.15 | 0.53 | 3.45s | 0.09s | 0.05 | 0.06 | - | - | - | - | - | - | - | - |
| xp_chr1_small | xpehh | phased |  1 | 38.55s | 37.93s | 0.12 | 0.12 | 2.19s | 1.29s | 0.20 | 0.27 | 1.94s | 1.17s | 0.13 | 0.13 | 6:56.6 | 6:02.3 | 2.27 | 2.32 | 32.46s | 31.80s | 0.11 | 0.11 |
| xp_chr1_small | xpehh | phased | 16 | 3.80s | 3.39s | 0.16 | 0.16 | 1.24s | 0.31s | 0.21 | 0.28 | 1.00s | 0.23s | 0.14 | 0.15 | 5:49.1 | 4:54.9 | 2.32 | 2.33 | 3.28s | 2.60s | 0.11 | 0.11 |
| xp_chr1_small | xpehh | unphased |  1 | 18.26s | 17.59s | 0.15 | 0.15 | 1.79s | 0.88s | 0.20 | 0.27 | 1.52s | 0.76s | 0.13 | 0.14 | 4:30.2 | 3:36.1 | 2.31 | 2.33 | - | - | - | - |
| xp_chr1_small | xpehh | unphased | 16 | 2.02s | 1.57s | 0.19 | 0.19 | 1.22s | 0.29s | 0.21 | 0.28 | 0.95s | 0.18s | 0.14 | 0.15 | 5:45.0 | 4:50.7 | 2.32 | 2.33 | - | - | - | - |
| xp_chr1_small | xpnsl | phased |  1 | 23.10s | 22.61s | 0.12 | 0.12 | 1.96s | 1.05s | 0.20 | 0.27 | 1.63s | 0.94s | 0.12 | 0.13 | - | - | - | - | - | - | - | - |
| xp_chr1_small | xpnsl | phased | 16 | 2.18s | 1.91s | 0.16 | 0.16 | 1.22s | 0.30s | 0.21 | 0.28 | 0.92s | 0.23s | 0.13 | 0.14 | - | - | - | - | - | - | - | - |
| xp_chr1_small | xpnsl | unphased |  1 | 17.00s | 16.47s | 0.15 | 0.15 | 1.78s | 0.86s | 0.20 | 0.27 | 1.42s | 0.74s | 0.12 | 0.13 | - | - | - | - | - | - | - | - |
| xp_chr1_small | xpnsl | unphased | 16 | 1.81s | 1.49s | 0.19 | 0.19 | 1.20s | 0.28s | 0.21 | 0.28 | 0.87s | 0.18s | 0.13 | 0.13 | - | - | - | - | - | - | - | - |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


