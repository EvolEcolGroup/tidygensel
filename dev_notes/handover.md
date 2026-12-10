# tidygensel: handover

Updated 2026-12-09 (laptopX1gen14; speed review; #17 and #18 merged). For the next session: read this and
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

Merged branches deleted on origin on 2026-12-09: `benchmark`, `paper/math-and-clarity`, `perf/scan2`, `perf/speed`, `fix/map-parsing` and `readme-bib` (their later commits are on #13 and #14), gensel's `perf/reader` and `tidygensel-05f3c89`, tidypopgen's `perf/vcf-reader`, and `perf/kernel-large-samples` (#17)., `docs/n-cores-large-samples` (#18) and gensel's `docs/threads-large-samples`. `phased_tibble` and `ccr-b9133e3a-zzy7vf` (superseded; their VCF tests are ported in #19) are deleted too. The local prototype `perf/within-locus` and its worktree are deleted too.

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | the package, paper, benchmark scripts, and `dev_notes/paper_review_2026-12.md` | none | yes | n/a |
| `test/tidypopgen-handover` | tests of scans on VCFs read by tidypopgen, ported from `phased_tibble` (#19, version 0.0.0.9007, CI green) | `main` | yes | no: for Andrea to merge |
| `perf/group-results` | grouped scans: results of all groups built in one step (#21, version 0.0.0.9009; gensel#8 is its counterpart) | `main` | yes | no: for Andrea to merge |
| `fix/ehh-decay-int-names` | `ehh_decay()` with integer names, vignette on `names_as_int` (#20, version 0.0.0.9008) | `main` | yes | no: for Andrea to merge |
| `article-benchmark` | the benchmark article (another session); its handover has the article's next steps | `main` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

## Next tasks

**Speed review, 2026-12-09 (`speed_2026-12.md`): merged and re-timed.**
tidygensel #16, #17 and #18 (`main` at `653ecd7`, version 0.0.0.9006),
gensel#5, #6 and #7 (`0e06e7b`; the tidygensel core pinned to `75184b5`,
which has the same compiled code as `main`; libdeflate 1.27 in
`external/libdeflate`, so `git submodule update --init`) and
tidypopgen#281 (`dev` at `0fb0023`, version 1.1.0.9026). The benchmark
article's session re-timed all three on manica01 (`retime2`: 1 and 8
threads on the P-cores, cores 0-7, in place of 16 threads, as Andrea asked
on 2026-12-09): all 116 outputs identical to December's; data in
`bench-workflows@fb5bf67`, `dev_notes/benchmark/desktop_2026-12_retime2/`
(`timings.tsv`, `identical.tsv`, `workflows/`). That session carries the
numbers into the article and the paper.

**Very large samples, 2026-12-09: documented, not capped (Andrea).** Past
about 300,000 haplotypes the kernel is faster with fewer than 8 threads on
manica01 (section "Very large samples on manica01" of
`speed_2026-12.md`; the re-time confirms it: scale_500k phased iHS takes
4.2 s at 4 threads and 7.2 s at 8, while unphased keeps scaling). The best
number depends on the machine and the data, so `n_cores` says so (#18) and
gensel's README too (gensel#7). Other follow-ups: `gt_load()` reading the
loci table; libdeflate in tidypopgen (half of `gen_tibble()`'s CPU on chr1
is zlib; Andrea to decide).

**New, 2026-12-08: the full benchmark with selscan v3.1.0 only.** On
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

- Kernel: parallelism within a locus for very many haplotypes (scale_500k: 16 threads slower than 8 in the scan; the PBWT warm-up of independent chunks is limited by memory bandwidth). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: ~1.1 s on chr19, mostly `readRDS()` of the loci table; factors for the alleles and cheaper names would halve it, and the names cost every R garbage collection in a scan.
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).

- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
