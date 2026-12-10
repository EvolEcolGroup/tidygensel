# tidygensel: handover

Updated 2026-12-10 (laptopX1; the benchmark is finished and in five PRs).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | the package (0.0.0.9007), paper, benchmark scripts | none | yes | n/a |
| `bench-map-rerun` | #13: the map rerun results (gensel and tidygensel identical in 102/102) | `main` | yes | no: for Andrea |
| `bench-workflows` | #15: the workflows (`paper/benchmark/10_workflows.sh`), the re-time runner (`dev_notes/benchmark/run_retime.sh`), the results of retime2, retime2s and retime3, and these notes | `main` | yes | no: for Andrea |
| `paper/benchmark-results` | #22: the paper's Results from the pinned runs, the implementation as benchmarked; carries copies of the results directories of #13 and #15 | `main` | yes | no: for Andrea |
| `readme-speed` | #14: the README's Speed section | `main` | yes | no: for Andrea |
| `article-benchmark` | #9: the benchmark article of the website (`vignettes/articles/benchmark.Rmd`, results in `benchmark_results/`) | `main` | yes | no: for Andrea |
| `fix/ehh-decay-int-names` | #20 (speed session): `ehh_decay()` with integer locus names; the vignette teaches `names_as_int` (version 0.0.0.9008) | `main` | yes | no |
| `perf/group-results` | #21 (speed session): the results of all groups built in one step | `main` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

The five benchmark PRs merge in any order without conflicts (checked with
`git merge-tree` on 10 December: each merged into `main`, then each other
one into the result). #20 and #21 conflict only in DESCRIPTION and NEWS.md
(both bump the version).

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P1** [review] Merge the benchmark PRs: #13, #15, #22, #14, #9

- Any order works. The paper reads its tables from
  `dev_notes/benchmark/desktop_2026-12*/`, which #22 carries (identical to
  #13's and #15's copies).
- **Done when:** `main` renders `paper/tidygensel_mbe.qmd` (`quarto render
  tidygensel_mbe.qmd --to html` in `paper/`, about 15 s) and the website
  shows `articles/benchmark.html` (the README links to it).

### 2. **P2** [review] Merge #20 and #21 (speed session)

- #21 fails CI on R 4.6 (release, devel, macOS, Windows, pkgdown; R 4.5
  passes): `ehh_rep_times_cpp()` in `src/ehh_results_rcpp.cpp:425` calls
  `DATAPTR()`, which R 4.6 no longer declares. Use `REAL()`, `INTEGER()`
  or `LOGICAL()` by type (and `REAL_RO()` etc. for the source), then
  check that CI passes.
- Whichever merges second: merge `main` into it and bump the version again
  (DESCRIPTION, NEWS.md heading).

### 3. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: affiliations (front matter), the Zenodo DOIs
  of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 4. **P3** [cleanup] After the merges

- Delete the merged branches on origin.
- Laptop (laptopX1), `/media/andrea/annex/tmp/claude/tidygensel/` (360 MB):
  the worktrees `wt_wf`, `wt_article`, `wt_readme`, `wt_map`, `wt_fix`,
  `paper_review` (`git worktree remove`), and `paper_render`, `vig`,
  `bench_test`, `wf_test*`, `exttest`, `lib*`, `chk`, `src_main`, logs;
  the agent worktrees under `.claude/worktrees/` of the main checkout.
- manica01: `~/project_temp/claude/tidygensel/bench` (236 GB: the inputs,
  `results*`, `gt_*`; the summaries are in `dev_notes/benchmark/`), and the
  checkouts `~/git/tidygensel_retime` and `~/git/tidygensel_maprerun`.

## Desktop queue

- Nothing running (retime3 finished on 2026-12-10 at 00:18; manica01 is free).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- Benchmark: a re-time of tidygensel with integer locus names and #21 (imports, whole runs, workflows; about 2.5 h on manica01). Andrea declined it for the current paper (2026-12-10); possible for a later version.
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
