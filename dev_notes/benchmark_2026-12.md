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
them for the paper; the article and the README copy their numbers.

## The runs

| directory | when | what | used for |
|---|---|---|---|
| `desktop_2026-12/` | 8 December | first full run: every tool at 1 and 16 threads (16: cores 0-15, P- and E-cores), the accuracy comparisons, `mean_extension.tsv` (T bar), `sites.tsv`; map rerun (#13) | accuracy, T bar and sites only; no timing |
| `desktop_2026-12_retime/` | 9 December | first re-time of the faster kernel, at 16 threads | superseded (16 threads mixed P- and E-cores) |
| `desktop_2026-12_retime2/` | 9 December | tidygensel and gensel at 1 and 8 threads (4 for `scale_500k`), selscan at 8, on the whole chromosomes and samples of at least 100,000 haplotypes; workflows; identity with December (116 outputs) | timings (not its imports, which were not pinned) |
| `desktop_2026-12_retime2s/` | 9 December | the same on the windows and `scale_10k`/`scale_50k`; rehh and hapbin at 8 threads; the extension experiment of gensel and tidygensel; identity (39 outputs) | timings (not its imports) |
| `desktop_2026-12_retime3/` | 9-10 December | tidygensel's import pinned at 1 and 8 threads (13 datasets); tidygensel's part of the workflows with its import pinned (merged with retime2's selscan and gensel steps: `workflows/timings_merged.tsv`, `workflows/tables/`); selscan, rehh and hapbin at 1 thread; selscan's extension runs | timings |

Every timing of the paper, the article and the README comes from retime2,
retime2s and retime3: the same machine, commits and pinning (tidygensel
`75184b5`, 0.0.0.9005; gensel `9f0ca14`, 0.1.0, the same kernel;
tidypopgen `0fb0023`, 1.1.0.9026; selscan v3.1.0, rehh 3.2.3, hapbin
v1.3.0).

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
from, the repeats, the memory, the speed summaries).

## Numbers

manica01 (i9-13900; 1 thread on P-core 2, 8 threads on P-cores 0-7),
9 and 10 December 2026; tidygensel `75184b5`, gensel `9f0ca14`, tidypopgen
`0fb0023`, selscan v3.1.0. Scan times leave out reading the input; whole
runs include it. Speed-ups are over the 38 analyses at 8 threads on the
whole chromosomes and the samples of at least 100,000 haplotypes.

| what | tidygensel | gensel | selscan v3.1.0 |
|---|---:|---:|---:|
| phased iHS scan, chr19, 1 / 8 threads | 5.7 s / 1.1 s | 4.7 s / 0.7 s | 6.8 min / 52 s |
| phased iHS scan, chr1, 8 threads | 4.0 s | 1.8 s | 2.0 min |
| phased iHS scan, simulated sweep, 8 threads | 0.9 s | 0.4 s | 10.8 min |
| scan speed-up over selscan, 8 threads (38 analyses) | 16-690x, median 31 | 15-1,700x, median 59 | |
| whole-run speed-up over selscan, 8 threads | import + run 2.0-77x (median 5.0); each further run 4.8-290x (median 16) | 10-420x, median 27 | |
| import of the VCF file, chr19 / chr1, 8 threads (1 thread) | 6.7 s / 23 s (16 s / 47 s) | | |
| phased iHS scan, 500,000 haplotypes, 4 / 8 threads | 4.2 s / 7.1 s | 3.6 s / 5.6 s | |
| workflow: iHS and nSL in each of 26 populations, chr19, from the VCF | 26 s | 11 s | 9.2 min |
| workflow: XP-EHH between the 10 pairs of 5 groups, chr19, from the VCF | 25 s | 33 s | 17.4 min |

- The speed-up of tidygensel's scans grows with the mean extension T bar
  (log-log correlation 0.89); T bar ranged from 56 loci (unphased XP-nSL)
  to 5,173 (phased iHS on the simulated sweep).
- Extension experiment (one thread): over a 96-fold range of T bar
  (phased nSL on `chr19_small`, maximum extension 10 to 1,000 loci), the
  time per core grew 134-fold in selscan, 3.9-fold in gensel and 3.1-fold
  in tidygensel; over a 47-fold range on the simulated sweep (50 kb to
  5 Mb), by 39% in gensel and 25% in tidygensel.
- On the windows, with one thread, rehh and hapbin took 17 to 460 times as
  long as tidygensel from an existing `gen_tibble`.
- With 500,000 haplotypes, 8 chunks' PBWTs (16 bytes per haplotype each)
  exceed the 36 MB L3 cache; 4 fit, hence 4 threads are faster
  (`speed_2026-12.md`).
- Outputs of gensel and tidygensel at `75184b5` are identical to December's
  in 155 of 155 comparisons (`identical.tsv` of retime2 and retime2s).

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

retime3 took 2 h 10 min (22:07 to 00:18, including 15 min waiting for an
idle machine); retime2 7 h 30 min (12:43 to 20:16), retime2s 1 h (21:03 to
22:02).

## Open questions

- tidygensel loads each `gen_tibble` with character locus names. With
  integer names (`names_as_int = TRUE`, taught by the vignette in #20),
  `gt_load()` of chr19 takes 0.35 s instead of 1.5 s (laptop, speed
  session): the whole runs and workflows of tidygensel would be faster.
  Decided (Andrea, 2026-12-10): no re-time; the numbers are good enough
  for the current paper, which times character names throughout.
- #21 (`perf/group-results`, speed session) builds the grouped results in
  C++, which makes the grouped workflow of tidygensel faster (laptop:
  per-population iHS on chr19 8.5 to 6.7 s). Not re-timed either (same
  decision): the paper's workflows time `75184b5`. A later re-time would
  use `run_retime.sh` with `RUN_WF_TIDYGENSEL=1`.
- `machine_info.txt` of retime2 and retime2s says that selscan's (and
  rehh's and hapbin's) single-threaded runs come from December: that was
  the plan when they ran; retime3 replaced them (the script now writes
  that note only when `RUN_ONE_THREAD` is off).
