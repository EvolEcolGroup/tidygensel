### One-off preparation of the inputs (once per dataset)

| dataset | step | status | time | allocated GB | peak RSS GB |
|---|---|---|---|---|---|
| chr19_small | hapbin: prepare the input | ok | 7.87s | 0.02 | 0.01 |
| xp_chr1_small | hapbin: prepare the input | ok | 4.46s | 0.04 | 0.06 |
| chr19 | tidygensel: build the gen_tibble | ok | 7.04s | 0.36 | 0.40 |
| xp_chr1 | tidygensel: build the gen_tibble | ok | 3.26s | 0.33 | 0.37 |
| chr19_small | tidygensel: build the gen_tibble | ok | 1.54s | 0.16 | 0.19 |
| xp_chr1_small | tidygensel: build the gen_tibble | ok | 1.34s | 0.19 | 0.21 |
| sim_sweep | tidygensel: build the gen_tibble | ok | 8.14s | 0.26 | 0.28 |
| scale_10k | tidygensel: build the gen_tibble | ok | 1.11s | 0.16 | 0.18 |
| scale_50k | tidygensel: build the gen_tibble | ok | 1.99s | 0.16 | 0.18 |
| scale_100k | tidygensel: build the gen_tibble | ok | 3.16s | 0.16 | 0.18 |
| scale_500k | tidygensel: build the gen_tibble | ok | 22.20s | 0.18 | 0.20 |
| chr19_small | tidygensel: build the gen_tibble | ok | 1.58s | 0.16 | 0.19 |
| chr10 | tidygensel: build the gen_tibble | ok | 14.53s | 0.74 | 0.78 |
| chr6 | tidygensel: build the gen_tibble | ok | 17.90s | 0.75 | 0.81 |
| chr1 | tidygensel: build the gen_tibble | ok | 22.83s | 1.11 | 1.13 |
| sim_neutral | tidygensel: build the gen_tibble | ok | 26.04s | 0.79 | 0.81 |

<sub>Done once per dataset and reused by every run of that tool: selscan and rehh have no such step, since they read the VCF on every run (in their total time).</sub>

<sub>Memory: *allocated* is the peak anonymous resident memory (RssAnon) of the process tree; *peak RSS* is the maximum resident set size reported by `/usr/bin/time -v`. tidygensel reads the genotypes through a memory map of the gen_tibble's backing file; the pages of that file it touches count in its resident set but are page cache, which the kernel can reclaim at any time, so its peak RSS overstates the memory it needs (by up to the size of the backing file). The other tools read their input into allocated memory, and the two numbers agree.</sub>


