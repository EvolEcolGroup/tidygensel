### Workflows from the VCF file

| workflow | tool | runs | preparation | analysis | total | speed-up (total) | scans | speed-up (scans) | scored loci | peak memory (GB) |
|---|---|---|---|---|---|---|---|---|---|---|
| pop_chr19 | selscan | 52 | 5.7 min | 2.9 min | 8.5 min | 1.0x | 1.0 min | 1.0x | 8,127,036 | 0.10 |
| pop_chr19 | gensel |  2 | 0.0 s | 9.7 s | 9.7 s | 52.6x | 5.4 s | 11.6x | 8,127,036 | 2.28 |
| pop_chr19 | tidygensel |  2 | 5.3 s | 17.5 s | 22.8 s | 22.4x | 10.9 s | 5.7x | 8,127,036 | 8.02 |
| xp_chr19 | selscan | 10 | 2.9 min | 9.3 min | 12.2 min | 1.0x | 7.8 min | 1.0x | 8,453,535 | 0.93 |
| xp_chr19 | gensel | 10 | 0.0 s | 29.7 s | 29.7 s | 24.6x | 15.3 s | 30.4x | 8,453,535 | 1.79 |
| xp_chr19 | tidygensel |  1 | 5.3 s | 17.7 s | 23.0 s | 31.7x | 15.7 s | 29.6x | 8,453,535 | 4.85 |

<sub>pop: iHS and nSL in each population; xp: XP-EHH between every pair of continental groups (10_workflows.sh). Preparation: selscan's VCF per group (bcftools +split), tidygensel's import into a gen_tibble. Analysis: every run of a statistic, with selscan's norm of each output. Minimum over the repeats; speed-ups are selscan's time divided by the tool's.</sub>

