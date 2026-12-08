### Table 5: cross population statistics (cf. Table 5)

| dataset | stat | phasing | threads | selscan v3.1.0 total | selscan v3.1.0 scan | selscan v3.1.0 allocated GB | selscan v3.1.0 peak RSS GB | tidygensel 0.0.0.9001 total | tidygensel 0.0.0.9001 scan | tidygensel 0.0.0.9001 allocated GB | tidygensel 0.0.0.9001 peak RSS GB | gensel 0.1.0+core.ab64280327 total | gensel 0.1.0+core.ab64280327 scan | gensel 0.1.0+core.ab64280327 allocated GB | gensel 0.1.0+core.ab64280327 peak RSS GB |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| xp_chr1 | xpehh | phased |  1 | - | - | - | - | 7.81s | 5.93s | 0.50 | 0.77 | 8.82s | 5.31s | 0.53 | 0.53 |
| xp_chr1 | xpehh | phased | 16 | 17.71s | 15.88s | 0.72 | 0.72 | 3.52s | 1.56s | 0.55 | 0.81 | 4.53s | 1.04s | 0.58 | 0.59 |
| xp_chr1 | xpehh | unphased |  1 | - | - | - | - | 5.97s | 4.07s | 0.50 | 0.77 | 6.88s | 3.41s | 0.52 | 0.53 |
| xp_chr1 | xpehh | unphased | 16 | 9.65s | 7.62s | 0.83 | 0.84 | 3.31s | 1.36s | 0.53 | 0.80 | 4.31s | 0.83s | 0.58 | 0.59 |
| xp_chr1 | xpnsl | phased |  1 | 1:44.2 | 1:41.9 | 0.53 | 0.54 | 6.54s | 4.66s | 0.50 | 0.77 | 7.33s | 4.21s | 0.49 | 0.50 |
| xp_chr1 | xpnsl | phased | 16 | 9.91s | 8.68s | 0.72 | 0.72 | 3.24s | 1.31s | 0.53 | 0.80 | 4.14s | 1.01s | 0.54 | 0.55 |
| xp_chr1 | xpnsl | unphased |  1 | - | - | - | - | 5.67s | 3.81s | 0.50 | 0.77 | 6.41s | 3.30s | 0.49 | 0.50 |
| xp_chr1 | xpnsl | unphased | 16 | 8.60s | 7.19s | 0.83 | 0.83 | 3.14s | 1.23s | 0.53 | 0.80 | 3.92s | 0.81s | 0.52 | 0.53 |

<sub>Time: *total* is the whole process (`/usr/bin/time -v`, including reading the input); *scan* excludes reading the input (selscan: its 'Program took' minus 'Input file loaded in'; tidygensel: the scan without opening the gen_tibble; rehh: scan_hh() and ihh2ihs()/ies2xpehh() without data2haplohh(); hapbin: its 'Calculations took'; gensel: the scans of the chromosomes it reports, after reading each from the VCF). selscan, gensel and rehh read the same VCF on every run, so their total times compare directly. One-off input preparation (the tidygensel gen_tibble, the hapbin hap files) is in table_preparation. Minimum over repeats (the first dropped as a warm-up when there are three or more). * = stopped at the time cap (48 hours; 4 hours for rehh and hapbin), x = failed (see the status column of timings.tsv), - = not run or not implemented.</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


