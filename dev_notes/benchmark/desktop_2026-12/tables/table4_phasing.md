### Table 4: phased and unphased iHS (cf. Table 4)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| chr19 | ihs | phased |  1 | 7:13.3 | 6:48.5 | 0.19 | 0.19 | 9.52s | 7.49s | 0.44 | 4.62 | 46.28s | 5.61s | 0.63 | 0.64 |
| chr19 | ihs | phased | 16 | 43.27s | 30.65s | 0.19 | 0.19 | 3.91s | 1.80s | 0.45 | 4.63 | 41.78s | 1.11s | 0.64 | 0.64 |
| chr19 | ihs | unphased |  1 | - | - | - | - | 9.38s | 7.33s | 0.49 | 4.68 | 45.93s | 5.25s | 0.63 | 0.64 |
| chr19 | ihs | unphased | 16 | 35.97s | 23.64s | 0.20 | 0.20 | 3.90s | 1.79s | 0.50 | 4.69 | 41.53s | 0.84s | 0.64 | 0.64 |
| sim_sweep | ihs | phased |  1 | - | - | - | - | 6.05s | 4.71s | 0.29 | 7.53 | 1:06.7 | 2.91s | 0.58 | 0.58 |
| sim_sweep | ihs | phased | 16 | 7:25.7 | 7:04.8 | 0.16 | 0.16 | 2.94s | 1.57s | 0.30 | 7.54 | 1:04.8 | 1.00s | 0.59 | 0.59 |
| sim_sweep | ihs | unphased |  1 | - | - | - | - | 5.85s | 4.52s | 0.30 | 7.54 | 1:06.3 | 2.50s | 0.58 | 0.58 |
| sim_sweep | ihs | unphased | 16 | 6:32.9 | 6:13.3 | 0.16 | 0.16 | 2.87s | 1.46s | 0.31 | 7.55 | 1:04.4 | 0.63s | 0.59 | 0.59 |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


