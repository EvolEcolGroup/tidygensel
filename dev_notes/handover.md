# tidygensel: handover

Updated 2026-12-08 (laptopX1). For the next session: read this and
`summary.md` first. History is in `progress.md`; the project, its parts and
its conventions are in `project.md`, and the designs in the topic documents
listed in `README.md`.

## Branches

`selscan-3.1` (the kernel follows selscan v3.1.0, the benchmark runs only
v3.1.0) was merged into `main` on 2026-12-08: delete it and its worktree
`/media/andrea/annex/tmp/claude/tidygensel/wt_selscan31` (laptopX1).
`paper/math-and-clarity` has the matching paper update (`7c3eab0`), one
commit ahead of origin, **not pushed** (Andrea's request); merge `main`
into it before more paper work.

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | the package, paper, benchmark scripts, and `dev_notes/paper_review_2026-12.md` | none | yes | n/a |
| `benchmark` | PR #2 (merged into `main` at `64cc5cc`) | `main` | yes | yes: delete |
| `phased_tibble` | an earlier move to tidypopgen's phased `gen_tibble`s (superseded on `main`) | `main` | yes | no: check, then delete |
| `ccr-b9133e3a-zzy7vf` | a cloud review branch | `main` | yes | no: delete |
| `standalone` | the pure C++ core for gensel | `main` | yes | yes (into `main`): delete |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

## Next tasks

**Benchmark article (draft, 2026-12-08):** `vignettes/articles/benchmark.Rmd`
(pkgdown article, branch `article-benchmark`) reads the summary files in
`vignettes/articles/benchmark_results/`. When the manica01 run has pushed
its results, copy them there (`cp dev_notes/benchmark/desktop_2026-12/{timings,sites,mean_extension,accuracy,accuracy_crosstool}.tsv
dev_notes/benchmark/desktop_2026-12/machine_info.txt vignettes/articles/benchmark_results/`),
render, revise the text around the numbers and drop the draft notice.

**Started 2026-12-08 03:56 on manica01 (tmux `tidygensel_bench`, commit
`ab64280`): the full benchmark with selscan v3.1.0 only.** Old results
were cleared (kept: filtered data, rehh and hapbin outputs and timings);
gen_tibbles are rebuilt. **Andrea's option 2 (8 December):** selscan runs at
1 thread only on chr19 and the small datasets; on `sim_sweep`, `chr1`,
`chr6`, `chr10`, `sim_neutral` and `scale_100k`/`scale_500k` at 16 threads
only, one repeat, and with `--trunc-ok` only; the T_bar experiment runs
selscan on `chr19_small` (nSL) only. This is set by
`paper/benchmark/config.local.sh` on manica01 (not committed; a copy of its
logic belongs in `config.sh` if it is kept). Estimated: main part ~7 h,
large datasets ~11-13 h (finish around midnight to 3 am). Steps as run: On
manica01: `git pull` `main` in `~/git/tidygensel`; reinstall tidygensel
from it into `RLIB` (`R CMD INSTALL -l ~/project_temp/claude/tidygensel/rlib
.`, -O2); `make tools` rebuilds gensel against `GENSEL_CORE_DIR=$REPO/src`;
`bash paper/benchmark/01_download.sh selscan` fetches and unpacks v3.1.0.
The earlier run's checkpoints are in `~/project_temp/claude/tidygensel/bench/done/`
and its outputs in `results/`: move both aside (the tidygensel, gensel and
accuracy outputs all change; rehh and hapbin timings can be kept) before
`bash dev_notes/benchmark/run_desktop.sh` (in tmux). Without selscan v2.1
and v3.0.1 the ws profile should take about 4-5 hours (7 December: selscan
v2.1 + v3.0.1 took 3 h 20 min of its 6.5 h). Accuracy expectations are in
`paper/benchmark/07_compare_outputs.R` (`EXPECT_V31`): any FAILURE is a
real difference to look at. Re-run the version comparison with
`data-raw/selscan/run_selscan.sh <dir> v2=... v3=... v31=...` then
`Rscript data-raw/selscan/compare_versions.R <dir>`.

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P2** [desktop] Monitor and collect the `manica01` benchmark + $\bar{T}$ experiment results

- **Where:** `manica01`, tmux session `tidygensel_bench`, work dir `~/project_temp/claude/tidygensel/bench`.
- **Script:** `dev_notes/benchmark/run_desktop.sh` (`THREADS="1 16"`, pinned `PIN_CPUS_1=2`, `PIN_CPUS_16=0-15`, `OMP_PROC_BIND=close`).
- **Status file:** `~/project_temp/claude/tidygensel/bench/status.md` (and phase logs in `~/project_temp/claude/tidygensel/bench/logs/desktop/`).
- **What it runs:**
  1. Waits until `tidypopgen`'s overnight P-core benchmark (`overnight_dec6`) finishes and 5-min load < 1.0 for 15 min.
  2. `PROFILE=ws` (`chr19`, `xp_chr1`, `chr19_small`, `xp_chr1_small`, `sim_sweep`, `scale_10k`, `scale_50k`) across all 6 tools (`tidygensel`, `gensel`, `selscan` v2.1.1 & v3.0.1, `hapbin`, `rehh`), exact $\bar{T}$ + decay-cap stats (`09b_mean_extension.R`), and the cost-vs-$\bar{T}$ experiment (`09_extension.sh`), then pushes an interim snapshot to `dev_notes/benchmark/desktop_2026-12/`.
  3. Remaining `PROFILE=full` datasets (`scale_100k`, `scale_500k`, `chr10`, `chr6`, `chr1`, `sim_neutral`) one at a time (deleting each large `.gt`/`.bk` and raw VCF after finishing its runs so disk stays under `manica01`'s ~54 GB free space), then pushes final summaries and posts a comment to `dramanica/claude_jobs#6`.
- **Done when:** `dev_notes/benchmark/desktop_2026-12/` has `timings.tsv`, `extension_timings.tsv`, `extension_tbar.tsv`, `mean_extension.tsv`, `accuracy*.tsv`, and `tables/` for all datasets.

### 2. **P2** [claude] Apply paper review edits and plug in benchmark results

- **Read first:** `dev_notes/paper_review_2026-12.md`, `paper/tidygensel_mbe.qmd`, `paper/R/fig_schematic.R`, and `dev_notes/benchmark/desktop_2026-12/`.
- **Do:** Apply all mathematical, Table 1, Table 2 (including the confirmed 2,200/2,200 full-dataset unphased iHS check), Figure 1, `tidypopgen` phased-VCF, and MBE editorial edits listed in `dev_notes/paper_review_2026-12.md`; replace the preliminary timings and placeholder tables/figures with the `manica01` results; render `quarto render paper/tidygensel_mbe.qmd` to verify HTML, PDF, and docx.
- **Done when:** `paper/tidygensel_mbe.qmd` renders cleanly with no unresolved technical TODOs.

### 3. **P2** [decide] Decisions and paper submission metadata

- Remaining items in `dev_notes/decisions.md` marked **[needs you]** (selscan reference, function names, missing data, `group` column, reporting selscan v3's VCF XP bug).
- Paper metadata TODOs: co-authors & affiliations, funding/compute acknowledgements, Zenodo DOIs and `gensel` submodule pin, final future-directions list.

### 4. **P3** [cleanup] Branches and scratch files

- Delete merged/superseded branches (`benchmark`, `standalone`, `ccr-b9133e3a-zzy7vf`, `phased_tibble`).
- After benchmarks finish and summaries are committed, prune `manica01:~/project_temp/claude/tidygensel/`.

## Desktop queue

- Currently active in tmux `tidygensel_bench` on `manica01`: `bash ~/git/tidygensel/dev_notes/benchmark/run_desktop.sh`.

## Backlog

- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
