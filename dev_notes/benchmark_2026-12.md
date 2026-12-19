# The benchmark of December 2026 (manica01)

The benchmark of the paper (`paper/tidygensel_mbe.qmd`, sections
Benchmarks and Performance), of the website's article
(`vignettes/articles/benchmark.Rmd`) and of the README: tidygensel and
gensel against selscan v3.1.0 (and rehh and hapbin on two windows), on the
datasets of Rahman, Smith & Szpiech (2025), simulations and a scaling
series, plus two workflows of a whole sample. The scripts are in
`paper/benchmark/` (design: `paper/benchmark/plan.md`), the runners in
`dev_notes/benchmark/` (`run_desktop.sh` for the first run,
`run_retime.sh` for the re-timings), and the summary files of each run in
`dev_notes/benchmark/desktop_2026-12*/`. `paper/R/bench_results.R` reads
them for the paper; `collect_article_results.R` collects them into the one
set of files the article reads; the README copies their numbers. The paper
was submitted with the numbers of retime2 to retime4 and is no longer
updated (Andrea, 2026-12-19); the article and the README have those of
retime5 for tidygensel and gensel, and selscan v3.2.0 from its own run
(`benchmark_selscan32.md`).

## The runs

| directory | when | what | used for |
|---|---|---|---|
| `desktop_2026-12/` | 8 December | first full run: every tool at 1 and 16 threads (16: cores 0-15, P- and E-cores), the accuracy comparisons, `mean_extension.tsv` (T bar), `sites.tsv`; map rerun (#13) | accuracy, T bar and sites only; no timing |
| `desktop_2026-12_retime/` | 9 December | first re-time of the faster kernel, at 16 threads | superseded (16 threads mixed P- and E-cores) |
| `desktop_2026-12_retime2/` | 9 December | tidygensel and gensel at 1 and 8 threads (4 for `scale_500k`), selscan at 8, on the whole chromosomes and samples of at least 100,000 haplotypes; workflows; identity with December (116 outputs) | timings (not its imports, which were not pinned) |
| `desktop_2026-12_retime2s/` | 9 December | the same on the windows and `scale_10k`/`scale_50k`; rehh and hapbin at 8 threads; the extension experiment of gensel and tidygensel; identity (39 outputs) | timings (not its imports) |
| `desktop_2026-12_retime3/` | 9-10 December | tidygensel's import pinned at 1 and 8 threads (13 datasets); tidygensel's part of the workflows with its import pinned (merged with retime2's selscan and gensel steps: `workflows/timings_merged.tsv`, `workflows/tables/`); selscan, rehh and hapbin at 1 thread; selscan's extension runs | timings (not tidygensel's, which retime4 replaces) |
| `desktop_2026-12_retime4/` | 10 December | tidygensel 0.1.1 alone, VCFs read with integer locus names (`names_as_int = TRUE`): import pinned and scans at 1 and 8 threads (4 for `scale_500k`) on all 13 datasets, its extension experiment, its part of the workflows (merged with retime2's selscan and gensel steps); identity with December (51 outputs, `name` left out) | tidygensel's timings in the paper |
| `desktop_2026-12_retime5/` | 19 December | tidygensel 0.1.4 and gensel 0.1.4 on all 13 datasets at 1 and 8 threads (4 for `scale_500k`), tidygensel's import pinned, the extension experiment of both, both tools' parts of the workflows (merged with retime2's selscan steps; `WF_TOOLS="tidygensel gensel"`); identity with December (155 of 155 outputs) and with retime2's gensel workflow outputs (62 of 62) | tidygensel's and gensel's timings in the article and the README |
| `desktop_2026-12_selscan32/` | 19 December | selscan v3.2.0 (`selscan32`, PBWT) on selscan 3.1's cells at 1 and 8 threads, its extension runs, its part of the workflows (merged with retime5's other steps); outputs against selscan 3.1 (`identical_selscan.tsv`: 46 identical, 23 last digit; workflows 25 and 37) | selscan 3.2 in the article and the README (`benchmark_selscan32.md`) |

Every timing comes from retime2 to retime5: the same machine and pinning.
The article and the README take tidygensel and gensel from retime5
(tidygensel `d0119f4`, 0.1.4; gensel `5dea8ba`, 0.1.4; tidypopgen
`cc72855`), selscan, rehh and hapbin from retime2, retime2s and retime3.
In the paper, as submitted: tidygensel's
rows (scans, imports, extension experiment, workflow) come from retime4
(tidygensel `af15dc2`, 0.1.1, integer locus names; tidypopgen `cc72855`,
1.1.0.9027), the others from retime2, retime2s and retime3 (gensel
`9f0ca14`, 0.1.0, the same kernel as tidygensel; selscan v3.1.0, rehh
3.2.3, hapbin v1.3.0). `bench_results.R` drops the tidygensel rows of
the earlier runs when retime4 has them. For the article,
`dev_notes/benchmark/collect_article_results.R` (run from the root) merges
the runs (retime2 to retime5) once into
`vignettes/articles/benchmark_results/`: each cell
(tool, dataset, statistic, phasing, threads) from the latest run that timed
it, one version per tool (it stops otherwise), plus `versions.tsv` and
`machine_info.txt`; the accuracy files, `sites.tsv` and
`mean_extension.tsv` are copied from `desktop_2026-12/`. The article names
the versions from `versions.tsv` and no longer mentions the runs (Andrea,
2026-12-10). Rerun the script after a new run.

## Design decisions

| decision | alternatives considered | why | date | decided by |
|---|---|---|---|---|
| selscan v3.1.0 only | also v2.1 and v3.0.1 | the version whose rules tidygensel follows; v3.1.0 is much faster than v3.0.x | 2026-12-08 | Andrea |
| selscan with 1 thread only on chr19, xp_chr1 (the cells of Rahman et al.) and the windows | every dataset | single-threaded selscan takes hours to more than half a day on the large datasets | 2026-12-08 | Andrea |
| 1 and 8 threads, pinned: 1 thread on P-core 2, 8 threads on P-cores 0-7 (`OMP_PROC_BIND=close OMP_PLACES=cores`); no E-cores | 16 threads on cores 0-15 | 16 threads mixed P- and E-cores, varied from run to run and, from 200,000 haplotypes up, ran slower than 8 | 2026-12-09 | Andrea |
| re-time the windows and small samples too (retime2s) | keep their December 16-thread runs | like for like with the large datasets | 2026-12-09 | Andrea |
| every number pinned and from one series of runs (retime3): the imports, the workflow import, selscan/rehh/hapbin at 1 thread | keep the unpinned imports and the December 1-thread runs | like for like | 2026-12-09 | Andrea |
| tidygensel's import reported apart from its scans (import once, then each analysis) | import added to every run | that is how it is used: one import, many analyses | 2026-12-09 | Andrea |
| speed summaries over the whole chromosomes and samples of at least 100,000 haplotypes (38 analyses); windows and small samples in the tables only | all analyses | the windows exist so that rehh and hapbin can run, and selscan takes seconds on the small samples | 2026-12-09 | Claude, in the paper |
| repeats: 5 at 8 threads, 3 at 1 thread (tidygensel), 2 (gensel at 1 thread, selscan), 1 (rehh, hapbin); drop the first of 3 or more, report the fastest | medians | the fastest is the least disturbed run; the first warms the page cache | 2026-12-09 | Claude |
| memory: peak RssAnon sampled every 0.2 s, the largest over the repeats; peak RSS for runs shorter than the interval (gensel at 8 threads on the smallest datasets, sampled near 0) | RSS for all | tidygensel's genotypes are a memory-mapped file, which RSS counts | 2026-12-09 | Claude |
| selscan's extension runs without `--cutoff 0` | `--cutoff 0` (December, all failed) | selscan v3.1.0 rejects a cutoff of 0 | 2026-12-09 | Claude |
| release tidygensel 0.1.1 (#20, #23) and re-time it alone, with integer locus names (retime4); gensel, selscan, rehh and hapbin keep their runs | keep the numbers of `75184b5` with character names (decided earlier the same day) | integer names make loading a `gen_tibble` about 4 times as fast; the published numbers should be those of the release; the scan code is unchanged, so the other tools need no re-time | 2026-12-10 | Andrea |
| the article reads one set of results, each cell from the latest run that timed it (`collect_article_results.R`), and names the versions timed; no history of the runs | read every run at render time and describe them | readers need the numbers and the versions, not the generations of runs | 2026-12-10 | Andrea |
| release tidygensel and gensel 0.1.3, then 0.1.4 (gensel's Windows fix, its first release binaries), and re-time both on every cell (retime5); selscan, rehh and hapbin keep their runs | time `dev`; re-time tidygensel only | the published numbers are those of the release users get; gensel's kernel had changed since 0.1.0 | 2026-12-19 | Andrea |
| re-time gensel's workflow steps too (`WF_TOOLS="tidygensel gensel"`; selscan's steps from retime2) | keep retime2's gensel steps | like for like with its re-timed scans | 2026-12-19 | Andrea |
| update the outdated R packages (optparse, class, KernSmooth, lattice, MASS, Matrix) into the user library before retime5 | time with the old ones | the benchmarking rule: dependencies up to date before timing | 2026-12-19 | Andrea |
| the paper is left as submitted; retime5 updates only the article and the README | update `bench_results.R` and the paper's tables | the paper was submitted | 2026-12-19 | Andrea |
| time selscan v3.2.0 (which uses the PBWT algorithm of this paper) as a separate tool, `selscan32`, on selscan 3.1's cells, right after retime5; results first on a local branch, then (the same day) in the README and the article, with a note that it adopts our algorithm (#62; `benchmark_selscan32.md`) | replace selscan 3.1 | to show that selscan has integrated the algorithm, next to the old selscan | 2026-12-19 | Andrea |

## How it works

`run_retime.sh` installs the three packages at the given commits into their
own library (`-O2`), builds gensel, waits until manica01 is idle, and runs
phases with checkpoints (`$WORK/done_<TAG>/`), each logged with the load in
`status_<TAG>.md`. After each group of phases it copies the summaries into
`dev_notes/benchmark/desktop_2026-12_<TAG>/` of a checkout of
`bench-workflows` on manica01 and pushes them. The commands of each run are
in the script's header. `compare_retime.R` checks that the outputs of
gensel and tidygensel are identical to December's.

The paper, the article and the README read the summary files only;
`paper/R/bench_results.R` holds the rules (which run each timing comes
from, the repeats, the memory, the speed summaries), and
`collect_article_results.R` the same choice of runs for the article.

## Numbers

manica01 (i9-13900; 1 thread on P-core 2, 8 threads on P-cores 0-7):
tidygensel 0.1.4 (`d0119f4`, integer locus names) and gensel 0.1.4
(`5dea8ba`) on 19 December 2026 (retime5), tidypopgen `cc72855`, selscan
v3.1.0 on 9 and 10 December. These are the numbers of the article and the
README; the paper has those of tidygensel 0.1.1 and gensel 0.1.0 (retime4,
retime2: e.g. scan speed-ups 19-820x, median 38, and 15-1,700x, median 59). Scan times leave out reading the input; whole
runs include it. Speed-ups are over the 38 analyses at 8 threads on the
whole chromosomes and the samples of at least 100,000 haplotypes.

| what | tidygensel | gensel | selscan v3.1.0 |
|---|---:|---:|---:|
| phased iHS scan, chr19, 1 / 8 threads | 3.8 s / 0.8 s | 2.9 s / 0.4 s | 6.8 min / 52 s |
| phased iHS scan, chr1, 8 threads | 2.1 s | 1.2 s | 2.0 min |
| phased iHS scan, simulated sweep, 8 threads | 0.7 s | 0.2 s | 10.8 min |
| scan speed-up over selscan, 8 threads (38 analyses) | 21-970x, median 45 | 16-2,800x, median 81 | |
| whole-run speed-up over selscan, 8 threads | import + run 2.7-91x (median 6.7); each further run 8.0-380x (median 27) | 12-520x, median 36 | |
| import of the VCF file, chr19 / chr1, 8 threads (1 thread) | 5.5 s / 17 s (11 s / 34 s) | | |
| phased iHS scan, 500,000 haplotypes, 4 / 8 threads | 3.5 s / 6.1 s | 2.3 s / 4.7 s | |
| workflow: iHS and nSL in each of 26 populations, chr19, from the VCF | 16 s | 6.3 s | 9.2 min |
| workflow: XP-EHH between the 10 pairs of 5 groups, chr19, from the VCF | 19 s | 23 s | 17.4 min |

- The speed-up of tidygensel's scans grows with the mean extension T bar
  (log-log correlation 0.91); T bar ranged from 56 loci (unphased XP-nSL)
  to 5,173 (phased iHS on the simulated sweep).
- Extension experiment (one thread): over a 96-fold range of T bar
  (phased nSL on `chr19_small`, maximum extension 10 to 1,000 loci), the
  time per core grew 134-fold in selscan, 4.2-fold in gensel and 3.3-fold
  in tidygensel; over a 47-fold range on the simulated sweep (50 kb to
  5 Mb), by 25% in gensel and 13% in tidygensel.
- On the windows, with one thread, rehh and hapbin took 21 to 540 times as
  long as tidygensel from an existing `gen_tibble` (18 to 480 with 0.1.1).
- Integer locus names (retime4 against retime3): loading the `gen_tibble`
  of chr1 for an analysis fell from 5.0 s to 1.3 s, the import of chr1
  from 23 s to 17 s at 8 threads (47 s to 34 s at 1), and tidygensel's
  peak memory on chr1 from 1.2 GB to 0.75 GB; the scans themselves are
  unchanged.
- With 500,000 haplotypes, 8 chunks' PBWTs (16 bytes per haplotype each)
  exceed the 36 MB L3 cache; 4 fit, hence 4 threads are faster
  (`speed_2026-12.md`).
- Outputs of gensel and tidygensel at `75184b5` are identical to December's
  in 155 of 155 comparisons (`identical.tsv` of retime2 and retime2s); those
  of tidygensel 0.1.1 in 51 of 51, leaving out the `name` column, which is
  now an integer (`identical.tsv` of retime4); those of tidygensel 0.1.4
  and gensel 0.1.4 in 155 of 155, and gensel's workflow outputs in 62 of 62
  (retime5).
- tidygensel 0.1.4 and gensel 0.1.4 against 0.1.1 and 0.1.0: cells of more
  than 5 s take a median 0.83x (tidygensel) and 0.80x (gensel) of their
  old time (#54, #56; down to 0.40x for gensel's unphased iHS on 500,000
  haplotypes).

To reproduce on manica01, from a checkout of `bench-workflows` in
`~/git/tidygensel_retime` (the commands of retime2 and retime2s are in the
header of `run_retime.sh`):

```bash
TAG=retime3 HEADLINE= EXTRA_T4= RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_IMPORT=1 \
  RUN_WF_TIDYGENSEL=1 RUN_ONE_THREAD=1 RUN_EXT_SELSCAN=1 \
  TG_REF=75184b5506873d34bb7ba02324bb369e1e2ae45c \
  GENSEL_REF=9f0ca14c52498411611e393be3b9e46a296df4a1 \
  TP_REF=0fb0023018b3efc3472743ac051f7d117ff5736a \
  bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh
```

retime4 (tidygensel 0.1.1):

```bash
TAG=retime4 HEADLINE="chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k" \
  RUN_GENSEL=0 TG_BUILD_PINNED=1 RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 \
  RUN_EXTENSION=1 EXT_TOOLS=tidygensel \
  TG_REF=af15dc2833cf5114a927a191cb079a48b2bbd4f5 \
  GENSEL_REF=9f0ca14c52498411611e393be3b9e46a296df4a1 \
  TP_REF=cc7285539b04ec1635b808beaf750b19516c5c7e \
  bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh
```

retime5 (tidygensel 0.1.4 and gensel 0.1.4; from a checkout of
`bench/retime5` in `~/git/tidygensel_retime`, after `SETUP_ONLY=1`):

```bash
TAG=retime5 HEADLINE="chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k" \
  RUN_GENSEL=1 TG_BUILD_PINNED=1 RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 \
  WF_TOOLS="tidygensel gensel" RUN_EXTENSION=1 EXT_TOOLS="gensel tidygensel" \
  TG_REF=d0119f4512a6c2955274317e08521b2b88b86862 \
  GENSEL_REF=5dea8ba13e4c9197169a7a774850c318d317e58a \
  TP_REF=cc7285539b04ec1635b808beaf750b19516c5c7e \
  bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh
```

retime5 took 2 h 25 min (07:08 to 09:33, including 20 min waiting for an
idle machine); every other session had agreed to stay off manica01.
retime4 took 1 h 33 min (03:58 to 05:31, including 10 min waiting for an
idle machine); retime3 2 h 10 min (22:07 to 00:18, including 15 min
waiting); retime2 7 h 30 min (12:43 to 20:16), retime2s 1 h (21:03 to
22:02). During retime4, another session's `zcat | grep` (about 30 s, one
core, 04:44) overlapped six chr6 runs, none of which was an outlier.

## Open questions

- selscan v3.2.0 is in the article and the README (#62); its run, numbers
  and decisions are in `benchmark_selscan32.md`.
- `machine_info.txt` of retime2 and retime2s says that selscan's (and
  rehh's and hapbin's) single-threaded runs come from December: that was
  the plan when they ran; retime3 replaced them (the script now writes
  that note only when `RUN_ONE_THREAD` is off).
