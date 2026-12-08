### Table 4: phased and unphased iHS (cf. Table 4)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr1 | ihs | phased |  1 | - | - | - | - | 28.74s | 21.54s | 1.37 | 14.90 | 2:18.3 | 15.03s | 1.68 | 1.69 |
| chr1 | ihs | phased | 16 | 1:51.6 | 1:11.4 | 0.53 | 0.53 | 13.34s | 5.97s | 1.39 | 14.91 | 2:06.5 | 2.85s | 1.70 | 1.71 |
| chr1 | ihs | unphased |  1 | - | - | - | - | 27.64s | 20.90s | 1.65 | 15.18 | 2:16.9 | 13.69s | 1.70 | 1.70 |
| chr1 | ihs | unphased | 16 | 1:36.2 | 57.86s | 0.56 | 0.57 | 13.44s | 6.24s | 1.66 | 15.19 | 2:05.9 | 2.19s | 1.72 | 1.72 |
| chr10 | ihs | phased |  1 | - | - | - | - | 18.97s | 14.13s | 0.92 | 9.41 | 1:27.5 | 10.16s | 1.11 | 1.12 |
| chr10 | ihs | phased | 16 | 1:14.7 | 49.49s | 0.35 | 0.35 | 8.50s | 3.66s | 0.93 | 9.42 | 1:19.6 | 1.90s | 1.12 | 1.13 |
| chr10 | ihs | unphased |  1 | - | - | - | - | 18.47s | 13.82s | 1.05 | 9.54 | 1:26.9 | 9.25s | 1.12 | 1.13 |
| chr10 | ihs | unphased | 16 | 1:04.4 | 40.18s | 0.37 | 0.38 | 8.89s | 4.16s | 1.07 | 9.55 | 1:19.2 | 1.50s | 1.13 | 1.14 |
| chr19 | ihs | phased |  1 | 7:13.3 | 6:48.5 | 0.19 | 0.19 | 9.52s | 7.49s | 0.44 | 4.62 | 46.28s | 5.61s | 0.63 | 0.64 |
| chr19 | ihs | phased | 16 | 43.27s | 30.65s | 0.19 | 0.19 | 3.91s | 1.80s | 0.45 | 4.63 | 41.78s | 1.11s | 0.64 | 0.64 |
| chr19 | ihs | unphased |  1 | - | - | - | - | 9.38s | 7.33s | 0.49 | 4.68 | 45.93s | 5.25s | 0.63 | 0.64 |
| chr19 | ihs | unphased | 16 | 35.97s | 23.64s | 0.20 | 0.20 | 3.90s | 1.79s | 0.50 | 4.69 | 41.53s | 0.84s | 0.64 | 0.64 |
| chr6 | ihs | phased |  1 | - | - | - | - | 25.64s | 20.79s | 0.95 | 12.04 | 2:04.1 | 15.60s | 1.69 | 1.70 |
| chr6 | ihs | phased | 16 | 3:08.4 | 2:34.5 | 0.54 | 0.54 | 9.75s | 4.84s | 0.96 | 12.06 | 1:51.5 | 3.04s | 1.70 | 1.71 |
| chr6 | ihs | unphased |  1 | - | - | - | - | 25.32s | 20.71s | 1.07 | 12.17 | 2:03.6 | 14.94s | 1.70 | 1.71 |
| chr6 | ihs | unphased | 16 | 2:40.1 | 2:06.9 | 0.56 | 0.56 | 9.65s | 4.83s | 1.09 | 12.18 | 1:51.1 | 2.32s | 1.72 | 1.73 |
| sim_neutral | ihs | phased |  1 | - | - | - | - | 47.18s | 41.87s | 1.00 | 19.17 | 3:35.2 | 36.18s | 5.85 | 5.86 |
| sim_neutral | ihs | phased | 16 | 9:17.1 | 8:23.9 | 1.85 | 1.85 | 17.58s | 11.99s | 1.03 | 19.19 | 3:10.2 | 11.08s | 5.90 | 5.91 |
| sim_neutral | ihs | unphased |  1 | - | - | - | - | 1:06.5 | 1:00.9 | 1.14 | 19.32 | 3:52.1 | 53.15s | 5.89 | 5.90 |
| sim_neutral | ihs | unphased | 16 | 5:42.7 | 4:39.3 | 1.90 | 1.91 | 17.49s | 11.60s | 1.19 | 19.37 | 3:07.4 | 8.28s | 5.92 | 5.95 |
| sim_sweep | ihs | phased |  1 | - | - | - | - | 6.05s | 4.71s | 0.29 | 7.53 | 1:06.7 | 2.91s | 0.58 | 0.58 |
| sim_sweep | ihs | phased | 16 | 7:25.7 | 7:04.8 | 0.16 | 0.16 | 2.94s | 1.57s | 0.30 | 7.54 | 1:04.8 | 1.00s | 0.59 | 0.59 |
| sim_sweep | ihs | unphased |  1 | - | - | - | - | 5.85s | 4.52s | 0.30 | 7.54 | 1:06.3 | 2.50s | 0.58 | 0.58 |
| sim_sweep | ihs | unphased | 16 | 6:32.9 | 6:13.3 | 0.16 | 0.16 | 2.87s | 1.46s | 0.31 | 7.55 | 1:04.4 | 0.63s | 0.59 | 0.59 |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


