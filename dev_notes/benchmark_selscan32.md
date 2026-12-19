# selscan v3.2.0 in the benchmark (manica01, 19 December 2026)

The results were first kept on a local branch (Andrea, 2026-12-19: "keep
the new benchmark results on a local branch at first"); the same day,
Andrea asked to add them to the README and the benchmark article, with a
note that selscan 3.2 adopts our PBWT algorithm (#62).

selscan v3.2.0 (released 18 December 2026) computes iHS, nSL, XP-EHH, XP-nSL
and iHH12 with the positional Burrows-Wheeler transform of Han & Manica
(2026) by default (`--algorithm pbwt`). It was timed as a separate tool,
`selscan32`, next to selscan v3.1.0 (`selscan3`), to show that selscan has
integrated the algorithm.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| a separate tool, `selscan32`, next to selscan 3.1 | replace selscan 3.1 | to compare the two selscans | 2026-12-19 | Andrea |
| the cells of selscan 3.1 (`GRID_selscan32=paper+max+small`, 2 repeats), its extension runs and both workflows | a subset | like for like | 2026-12-19 | Andrea |
| run right after retime5, in the same quiet window | another day | one quiet window | 2026-12-19 | Andrea |
| the official Linux release binary, on the same `.vcf.gz` files as the other tools | build from source | as for selscan 3.1: `01_download.sh` fetches each version's release binary (`selscan-<version>-linux-x86_64.tar.gz`) | 2026-12-19 | Andrea |
| add selscan 3.2 to the README and the article (#62): its own column and colour, the speed-ups still over selscan 3.1, a section "What does selscan 3.2 change?" | keep it local; a separate PR | show that selscan has integrated the algorithm, and how far gensel and tidygensel still are ahead | 2026-12-19 | Andrea |
| say only that selscan 3.2 is slower than gensel and tidygensel, with the numbers, without discussing why, in the README, the article and these notes | an explanation | Andrea's call | 2026-12-19 | Andrea |
| outputs within the last digit if they differ by at most 1e-5 relative or 1e-6 absolute (`compare_selscan.R`) | 1e-5 relative only | unphased XP-EHH on `xp_chr1` has scores of the order of 1e-7 (the log of a ratio of two almost equal integrals): 6e-5 relative is 3e-11 absolute | 2026-12-19 | Claude |

## How it works

- `paper/benchmark/`: `config.sh` (`SELSCAN32_*`, `GRID_selscan32`),
  `01_download.sh selscan32`, `lib/common.sh` (`tool_supports`,
  `grid_cells`, `tool_version`), `05_run_selscan.sh`, `09_extension.sh`,
  `10_workflows.sh` (`SS_TOOL`/`SS_BIN`), `10c_workflow_tables.R` (labels
  "selscan 3.1", "selscan 3.2").
- `dev_notes/benchmark/run_retime.sh`: `RUN_SELSCAN32`, `RUN_TIDYGENSEL`,
  `PUSH=0` (commit locally, no push, no issue comment); the command is in
  its header. `compare_selscan.R` checks the outputs against selscan 3.1's
  (`identical_selscan.tsv`, headline and workflows).
- Results: `dev_notes/benchmark/desktop_2026-12_selscan32/`.

## Numbers

manica01 (i9-13900; 1 thread on P-core 2, 8 threads on P-cores 0-7), quiet,
19 December 2026, 09:50-11:50; selscan v3.2.0 release binary; compared with
selscan v3.1.0 (retime2, retime2s, retime3), gensel 0.1.4 (retime5) and
gensel 0.1.0 (retime2, retime2s). Minimum over the repeats (the first
dropped when there are three or more). Ratios over the 38 analyses at
8 threads on the whole chromosomes and the samples of at least 100,000
haplotypes.

| ratio (median, range) | whole run, from the VCF | scan alone |
|---|---|---|
| selscan 3.1 / selscan 3.2 | 4.4x (2.0-38x) | 28x (5.4-530x) |
| selscan 3.2 / gensel 0.1.4 | 9.6x (3.0-14x) | 3.0x (2.1-7.8x) |
| selscan 3.2 / gensel 0.1.0 | 7.4x (2.5-12x) | 2.3x (1.8-4.4x) |

| phased iHS, whole run | selscan 3.1 | selscan 3.2 | gensel 0.1.0 | gensel 0.1.4 |
|---|---:|---:|---:|---:|
| chr19, 1 thread | 7.2 min | 36 s | 9.5 s | 7.5 s |
| chr19, 8 threads | 1.1 min | 14 s | 1.9 s | 1.4 s |
| chr1, 8 threads | 2.7 min | 37 s | 5.2 s | 3.9 s |
| simulated sweep, 8 threads | 11.1 min | 18 s | 1.6 s | 1.3 s |
| simulated neutral, 8 threads | 14.5 min | 59 s | 9.8 s | 5.9 s |
| 500,000 haplotypes, 8 threads | 6.7 min | 44 s | 12 s | 6.4 s |

- **Extension experiment** (scan time per core, one thread): over a
  100-fold range of the maximum extension (nSL, `chr19_small`, 10 to 1,000
  loci) the scan time grew 2.8-fold in selscan 3.2, 134-fold in 3.1,
  3.3-fold in tidygensel and 4.2-fold in gensel; on the simulated sweep
  (50 kb to 5 Mb) 1.2-fold in selscan 3.2 and gensel, 1.1-fold in
  tidygensel.
- **Workflows** (chr19, from the VCF, 8 threads): iHS and nSL in each of
  26 populations 7.7 min (selscan 3.1 9.2 min, gensel 6.3 s, tidygensel
  16 s; selscan's scans 11 s against 1.7 min); XP-EHH between the 10 pairs
  of 5 groups 5.0 min (3.1: 17.4 min; gensel 23 s, tidygensel 19 s).
- **Outputs:** headline 46 identical, 23 last digit (of 69); workflows 25
  identical, 37 last digit (of 62). The largest relative difference,
  6.4e-5, is a score of -5.16e-7 (absolute 3.3e-11).

To reproduce on manica01, after retime5, from `~/git/tidygensel_selscan32`
on this branch (the run took 2 h 17 min, 09:33-11:50, including 15 min
waiting for an idle machine):

```bash
REPO=~/git/tidygensel_selscan32 RLIB=~/project_temp/claude/tidygensel/rlib_selscan32 \
  TAG=selscan32 HEADLINE="chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k" \
  EXTRA_T4= RUN_TIDYGENSEL=0 RUN_GENSEL=0 RUN_SELSCAN=0 RUN_SELSCAN32=1 RUN_WORKFLOWS=0 \
  RUN_WF_TIDYGENSEL=1 WF_TOOLS=selscan32 \
  WF_BASE=~/project_temp/claude/tidygensel/bench/results_retime5/workflows/timings_merged.tsv \
  RUN_EXTENSION=1 EXT_TOOLS=selscan32 PUSH=0 \
  TG_REF=d0119f4512a6c2955274317e08521b2b88b86862 \
  GENSEL_REF=5dea8ba13e4c9197169a7a774850c318d317e58a \
  TP_REF=cc7285539b04ec1635b808beaf750b19516c5c7e \
  bash ~/git/tidygensel_selscan32/dev_notes/benchmark/run_retime.sh
```

## Open questions

- None. In the article, selscan v3.1.0 stays the reference of every
  speed-up; `collect_article_results.R` takes the run `selscan32` (and its
  `identical_selscan.tsv`), and the article labels the tools "selscan 3.1"
  and "selscan 3.2".
