# tidygensel: handover

Updated 2026-12-16 (laptopX1gen14; #30, #31 and #21 merged into `dev`, the notes copied to `main`, old branches deleted, the website public; gensel#8 and gensel#9 open).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | releases: 0.1.1 (`af15dc2`, #25); its website is at the root | none | yes | n/a |
| `dev` | development: every PR targets `dev`, with one version bump each; 0.1.1.9000 and up; its website is in `dev/` | `main` | yes | n/a |
| `docs/benchmark-figures` | #33: the benchmark article with figures first and the tables in "Detailed results" (article only, no version bump) | `main` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) and published by GitHub Pages at https://evolecolgroup.github.io/tidygensel/ (`main` at the root, `dev` in `dev/`) | none | yes (CI) | n/a |
| gensel `perf/reader-serial` | gensel#9: the reader's serial steps (pages prepared ahead, parallel map, mmap); 0.1.0.9001; timed on manica01 | gensel `dev` | yes | no |
| gensel `perf/parallel-outputs` | gensel#8: the outputs of the populations formatted and written in parallel (the counterpart of #21) | gensel `dev` | yes | no |

All the older branches of tidygensel were merged and deleted on 2026-12-16.

Branch model (Andrea, 2026-12-10): `main` holds releases (x.y.z), `dev`
development versions (x.y.z.9000 and up, one bump per merged PR, NEWS under
`# tidygensel (development version)`). The pkgdown workflow deploys `main`
at the root and `dev` into `dev/`, and stops if a branch has the wrong kind
of version. gensel follows the same model: `main` 0.1.0, `dev` 0.1.0.9000
(`c8d9ab6`, `project(VERSION)` in CMakeLists.txt), gensel#8 targets `dev`.

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P1** [review] PR #33 (the benchmark article) into `main`, then `main` into `dev`

- `vignettes/articles/benchmark.Rmd`, laid out as tidygenclust's `admixture_benchmark.Rmd` (Andrea): summary, one question and figure per section, detailed tables, how it was run. Same result files; every table row kept.
- **Done when:** merged into `main` and `dev`, and both websites show it.

### 2. **P2** [review] gensel#8 and gensel#9 into gensel's `dev`

- gensel#9 (`perf/reader-serial`, 0.1.0.9001): chr1 ihs at 8 threads 5.22 to 4.52 s on manica01, outputs identical; numbers and design in `speed_2026-12.md` ("gensel reader: the serial steps"). gensel#8 (`perf/parallel-outputs`, the speed session) also targets `dev` without conflict: the second to merge takes 0.1.0.9002.
- The overlapping reader was prototyped (~6% of a chr1 run at 8 threads) and left as a recorded experiment (Andrea, 2026-12-11): `speed_2026-12.md`; its patches in `speed_2026-12/reader_pipeline/patches/`.
- gensel#8: chr19 by population at 8 threads on manica01, iHS 6.19 to 4.63 s; its counterpart #21 is in tidygensel's `dev` (0.1.1.9004).
- **Done when:** #8 and #9 merged.

### 3. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 4. **P3** [cleanup] Scratch files

- Laptop (laptopX1), `/media/andrea/annex/tmp/claude/tidygensel/` (360 MB):
  the worktrees `wt_wf`, `wt_article`, `wt_readme`, `wt_map`, `wt_fix`,
  `paper_review` (`git worktree remove`), and `paper_render`, `vig`,
  `bench_test`, `wf_test*`, `exttest`, `lib*`, `chk`, `src_main`, logs;
  the agent worktrees under `.claude/worktrees/` of the main checkout.
- gensel#9's work: laptopX1gen14 `~/project_temp/claude/gensel/` (worktrees `wt_reader`, `wt_bench`, `wt_dev`; binaries; synthetic data); manica01 `~/git/gensel_reader` (18 MB) and `~/project_temp/claude/gensel/reader_2026-12-10` (3 MB): delete once #9 is merged.
- Keep on manica01 (Andrea, 2026-12-10: the benchmark will be updated at
  some point): `~/project_temp/claude/tidygensel/bench` (236 GB: the
  inputs, `results*`, `gt_*`) and the checkouts `~/git/tidygensel_retime`
  and `~/git/tidygensel_maprerun`.

## Desktop queue

- Empty. retime4 finished on 2026-12-10 at 05:31; its command, and how to
  re-time a later version, are in `benchmark_2026-12.md`. manica01 keeps
  the benchmark files (task 4).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: `parse_chunk()` hands out 256 lines per thread; with ~640 records per chunk only 3 threads parse (a smaller piece, ~0.03-0.05 s at 8 threads).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
