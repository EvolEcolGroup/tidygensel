### Table S1: nSL and iHH12 (cf. Table S1; XP-nSL is in Table 5)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr19 | ihh12 | phased |  1 | - | - | - | - | 9.33s | 7.21s | 0.40 | 4.59 | 46.49s | 5.83s | 0.63 | 0.64 |
| chr19 | ihh12 | phased | 16 | 36.85s | 24.17s | 0.19 | 0.19 | 3.82s | 1.68s | 0.41 | 4.59 | 41.77s | 1.08s | 0.64 | 0.64 |
| sim_sweep | ihh12 | phased |  1 | - | - | - | - | 5.95s | 4.63s | 0.28 | 7.52 | 1:06.6 | 2.88s | 0.58 | 0.58 |
| sim_sweep | ihh12 | phased | 16 | 3:52.1 | 3:31.2 | 0.16 | 0.16 | 2.92s | 1.57s | 0.29 | 7.53 | 1:04.8 | 0.99s | 0.59 | 0.59 |
| chr19 | nsl | phased |  1 | - | - | - | - | 7.43s | 5.38s | 0.44 | 4.63 | 44.11s | 3.76s | 0.58 | 0.59 |
| chr19 | nsl | phased | 16 | 25.95s | 13.62s | 0.20 | 0.20 | 3.85s | 1.75s | 0.45 | 4.63 | 41.41s | 1.09s | 0.59 | 0.60 |
| chr19 | nsl | unphased |  1 | - | - | - | - | 8.06s | 5.97s | 0.49 | 4.67 | 44.28s | 4.05s | 0.59 | 0.59 |
| chr19 | nsl | unphased | 16 | 31.14s | 19.12s | 0.21 | 0.21 | 3.96s | 1.76s | 0.49 | 4.67 | 41.11s | 0.82s | 0.59 | 0.60 |
| sim_sweep | nsl | phased |  1 | - | - | - | - | 5.60s | 4.28s | 0.28 | 7.52 | 1:06.1 | 2.54s | 0.56 | 0.56 |
| sim_sweep | nsl | phased | 16 | 29.18s | 8.31s | 0.16 | 0.16 | 2.88s | 1.54s | 0.29 | 7.53 | 1:04.6 | 1.00s | 0.57 | 0.57 |
| sim_sweep | nsl | unphased |  1 | - | - | - | - | 4.88s | 3.53s | 0.31 | 7.55 | 1:05.3 | 1.68s | 0.56 | 0.56 |
| sim_sweep | nsl | unphased | 16 | 29.71s | 10.31s | 0.16 | 0.16 | 2.82s | 1.40s | 0.32 | 7.56 | 1:04.3 | 0.61s | 0.56 | 0.57 |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


