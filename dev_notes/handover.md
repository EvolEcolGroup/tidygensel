# tidygensel: handover

Updated 2026-12-10 (laptopX1; the benchmark is merged; release 0.1.0 in #24, development on `dev`).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | releases: 0.0.0.9007 until #24 merges, then 0.1.0; its website is at the root | none | yes | n/a |
| `dev` | development (0.1.0.9000): every PR targets `dev`, with one version bump each; its website is in `dev/` | #24's release commit `76d3ea9` | yes | n/a |
| `release/0.1.0` | #24: version 0.1.0, and the pkgdown workflow for `dev` (Andrea merges) | `main` | yes | no |
| `fix/ehh-decay-int-names` | #20 (speed session): `ehh_decay()` with integer locus names; the vignette teaches `names_as_int` (version 0.0.0.9008, to redo) | `dev` | yes | no |
| `perf/group-results` | #21 (speed session): the results of all groups built in one step; fails to compile on R 4.6 (task 2) | `dev` | yes | no |
| `paper/affiliation` | #23: Jiaxu Han's affiliation, these notes | `dev` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

Merged on 2026-12-10 (branches still on origin, to delete: task 4):
`bench-map-rerun` (#13), `bench-workflows` (#15), `paper/benchmark-results`
(#22), `readme-speed` (#14), `article-benchmark` (#9). #20 and #21 conflict
only in DESCRIPTION and NEWS.md (both bump the version).

Branch model (Andrea, 2026-12-10): `main` holds releases (x.y.z), `dev`
development versions (x.y.z.9000 and up, one bump per merged PR, NEWS under
`# tidygensel (development version)`). The pkgdown workflow deploys `main`
at the root and `dev` into `dev/`, and stops if a branch has the wrong kind
of version. gensel follows the same model: `main` 0.1.0, `dev` 0.1.0.9000
(`c8d9ab6`, `project(VERSION)` in CMakeLists.txt), gensel#8 targets `dev`.

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P1** [review] Merge #24 (tidygensel 0.1.0) into `main`

- Version 0.1.0 and the pkgdown workflow for `dev`; `dev` already holds
  its commit. The push to `main` runs CI and deploys the release website
  at the root. Tag it (`v0.1.0`) and make a GitHub release if wanted.
- **Done when:** `main` is 0.1.0 and the website shows 0.1.0 at the root
  and 0.1.0.9000 in `dev/`.

### 2. **P2** [review] Merge #20 and #21 (speed session)

- #21 fails CI on R 4.6 (release, devel, macOS, Windows, pkgdown; R 4.5
  passes): `ehh_rep_times_cpp()` in `src/ehh_results_rcpp.cpp:425` calls
  `DATAPTR()`, which R 4.6 no longer declares. Use `REAL()`, `INTEGER()`
  or `LOGICAL()` by type (and `REAL_RO()` etc. for the source), then
  check that CI passes.
- Both now target `dev` (0.1.0.9000) and conflict with it in DESCRIPTION
  and NEWS.md: merge `dev` into each, and give #20 0.1.0.9001 and #21
  0.1.0.9002 (or the other way round, in the order they merge), with their
  NEWS items under `# tidygensel (development version)`.

### 3. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 4. **P3** [cleanup] After the merges

- Delete the merged branches on origin: `bench-map-rerun`,
  `bench-workflows`, `paper/benchmark-results`, `readme-speed`,
  `article-benchmark` (ask Andrea first).
- Laptop (laptopX1), `/media/andrea/annex/tmp/claude/tidygensel/` (360 MB):
  the worktrees `wt_wf`, `wt_article`, `wt_readme`, `wt_map`, `wt_fix`,
  `paper_review` (`git worktree remove`), and `paper_render`, `vig`,
  `bench_test`, `wf_test*`, `exttest`, `lib*`, `chk`, `src_main`, logs;
  the agent worktrees under `.claude/worktrees/` of the main checkout.
- Keep on manica01 (Andrea, 2026-12-10: the benchmark will be updated at
  some point): `~/project_temp/claude/tidygensel/bench` (236 GB: the
  inputs, `results*`, `gt_*`) and the checkouts `~/git/tidygensel_retime`
  and `~/git/tidygensel_maprerun`.

## Desktop queue

- Nothing running (retime3 finished on 2026-12-10 at 00:18; manica01 is free).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- Benchmark: a re-time of tidygensel with integer locus names and #21 (imports, whole runs, workflows; about 2.5 h on manica01). Andrea declined it for the current paper (2026-12-10); possible for a later version.
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
