### Workflows from the VCF file

| workflow | tool | runs | preparation | analysis | total | speed-up (total) | scans | speed-up (scans) | scored loci | peak memory (GB) |
|---|---|---|---|---|---|---|---|---|---|---|
| pop_chr19 | selscan | 52 | 5.6 min | 3.5 min | 9.2 min | 1.0x | 1.7 min | 1.0x | 8,127,036 | 0.10 |
| pop_chr19 | gensel |  2 | 0.0 s | 11.1 s | 11.1 s | 49.6x | 6.4 s | 15.9x | 8,127,036 | 2.25 |
| pop_chr19 | tidygensel |  2 | 5.4 s | 13.7 s | 19.1 s | 28.8x | 9.3 s | 11.0x | 8,127,036 | 7.58 |
| xp_chr19 | selscan | 10 | 2.9 min | 14.5 min | 17.4 min | 1.0x | 12.9 min | 1.0x | 8,453,535 | 0.93 |
| xp_chr19 | gensel | 10 | 0.0 s | 33.1 s | 33.1 s | 31.4x | 16.3 s | 47.6x | 8,453,535 | 1.78 |
| xp_chr19 | tidygensel |  1 | 5.4 s | 16.6 s | 22.1 s | 47.2x | 15.6 s | 49.9x | 8,453,535 | 4.64 |

<sub>pop: iHS and nSL in each population; xp: XP-EHH between every pair of continental groups (10_workflows.sh). Preparation: selscan's VCF per group (bcftools +split), tidygensel's import into a gen_tibble. Analysis: every run of a statistic, with selscan's norm of each output. Minimum over the repeats; speed-ups are selscan's time divided by the tool's.</sub>

