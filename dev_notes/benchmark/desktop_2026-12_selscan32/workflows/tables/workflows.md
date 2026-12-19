### Workflows from the VCF file

| workflow | tool | runs | preparation | analysis | total | speed-up (total) | scans | speed-up (scans) | scored loci | peak memory (GB) |
|---|---|---|---|---|---|---|---|---|---|---|
| pop_chr19 | selscan 3.1 | 52 | 5.6 min | 3.5 min | 9.2 min | 1.0x | 1.7 min | 1.0x | 8,127,036 | 0.10 |
| pop_chr19 | selscan 3.2 | 52 | 5.6 min | 2.0 min | 7.7 min | 1.2x | 11.0 s | 9.2x | 8,127,036 | 0.11 |
| pop_chr19 | gensel |  2 | 0.0 s | 6.3 s | 6.3 s | 87.6x | 2.7 s | 37.7x | 8,127,036 | 1.54 |
| pop_chr19 | tidygensel |  2 | 5.5 s | 10.1 s | 15.5 s | 35.5x | 5.9 s | 17.2x | 8,127,036 | 7.90 |
| xp_chr19 | selscan 3.1 | 10 | 2.9 min | 14.5 min | 17.4 min | 1.0x | 12.9 min | 1.0x | 8,453,535 | 0.93 |
| xp_chr19 | selscan 3.2 | 10 | 2.9 min | 2.1 min | 5.0 min | 3.5x | 34.7 s | 22.4x | 8,453,535 | 1.04 |
| xp_chr19 | gensel | 10 | 0.0 s | 23.1 s | 23.1 s | 45.1x | 10.1 s | 76.5x | 8,453,535 | 0.68 |
| xp_chr19 | tidygensel |  1 | 5.4 s | 13.4 s | 18.8 s | 55.4x | 12.4 s | 62.6x | 8,453,535 | 4.65 |

<sub>pop: iHS and nSL in each population; xp: XP-EHH between every pair of continental groups (10_workflows.sh). Preparation: selscan's VCF per group (bcftools +split), tidygensel's import into a gen_tibble. Analysis: every run of a statistic, with selscan's norm of each output. Minimum over the repeats; speed-ups are selscan's time divided by the tool's.</sub>

