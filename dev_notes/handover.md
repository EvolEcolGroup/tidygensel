# tidygensel: handover

Updated 2026-12-10 (laptopX1; the benchmark is finished and merged: #13, #15, #22, #14, #9).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | the package (0.0.0.9007), paper, benchmark scripts and results | none | yes | n/a |
| `fix/ehh-decay-int-names` | #20 (speed session): `ehh_decay()` with integer locus names; the vignette teaches `names_as_int` (version 0.1.0.9001) | `dev` | yes | no |
| `perf/group-results` | #21 (speed session): the results of all groups built in one step (version 0.1.0.9002; notes in `speed_2026-12.md`, section "Grouped scans") | `dev` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

Merged on 2026-12-10 (branches still on origin, to delete: task 3):
`bench-map-rerun` (#13), `bench-workflows` (#15), `paper/benchmark-results`
(#22), `readme-speed` (#14), `article-benchmark` (#9). #20 and #21 conflict
with each other only in DESCRIPTION and NEWS.md (both bump the version).

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P2** [review] Merge #20 and #21 (speed session)

- Both have `dev` merged in (2026-12-10) and target `dev`: #20 is version
  0.1.0.9001, #21 version 0.1.0.9002 (merge #20 first; #21 then conflicts
  in DESCRIPTION and NEWS.md only: keep both NEWS items and 0.1.0.9002).
- The R 4.6 failure of #21 (`DATAPTR()`) is fixed (`71120d4`), and its
  tests no longer need 4 cores (`db0d189`). Check that CI is green.
- gensel#8 is the counterpart of #21 in gensel (the outputs of the
  populations formatted and written in parallel); it targets gensel's
  `dev` and merges cleanly.

### 2. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding; Andrea, 2026-12-10). Jiaxu Han's
  affiliation is given as the Department of Zoology, to be checked (TODO in
  the front matter and the PDF block). Also the Zenodo DOIs
  of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 3. **P3** [cleanup] After the merges

- Delete the merged branches on origin: `bench-map-rerun`,
  `bench-workflows`, `paper/benchmark-results`, `readme-speed`,
  `article-benchmark` (ask Andrea first).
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
