# tidygensel: handover

Updated 2026-12-10 (laptopX1; #27, #28 and #29 merged into `main`, #26 into `dev`; `main` into `dev` in a PR; gensel#9, the reader's serial steps, open).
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
| `merge/main-into-dev` | `main` (0.1.1's numbers, #27; the benchmark article, #28; the README, #29; Jiaxu's paper edits) merged into `dev`, version 0.1.1.9003 | `dev` | yes | no |
| `perf/group-results` | #21 (speed session): grouped results built in C++ (new speed-ups); stays on `dev` (Andrea), version to redo as 0.1.1.9001 | `dev` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |
| `notes/gensel-reader-dev` | these notes: gensel#9's results in `speed_2026-12.md` (docs only, no version bump); PR into `dev`, on top of #30 | `merge/main-into-dev` | yes | no |
| gensel `perf/reader-serial` | gensel#9: the reader's serial steps (pages prepared ahead, parallel map, mmap); 0.1.0.9001; timed on manica01 | gensel `dev` | yes | no |

Merged on 2026-12-10 (branches still on origin, to delete: task 5):
`bench/retime4` (#27, into `main`, `57baffb`), `docs/benchmark-article` (#28, into `main`, `4a7d18e`; one later commit, carried by #29), `docs/readme-phased` (#29, into `main`, `deb841c`), `vignette/example-data` (#26, into `dev`, `015c58e`), `bench-map-rerun` (#13), `bench-workflows` (#15), `paper/benchmark-results`
(#22), `readme-speed` (#14), `article-benchmark` (#9), and into `dev`
`fix/ehh-decay-int-names` (#20, `6534cb1`), `paper/affiliation` (#23,
`ef636d5`).

Branch model (Andrea, 2026-12-10): `main` holds releases (x.y.z), `dev`
development versions (x.y.z.9000 and up, one bump per merged PR, NEWS under
`# tidygensel (development version)`). The pkgdown workflow deploys `main`
at the root and `dev` into `dev/`, and stops if a branch has the wrong kind
of version. gensel follows the same model: `main` 0.1.0, `dev` 0.1.0.9000
(`c8d9ab6`, `project(VERSION)` in CMakeLists.txt), gensel#8 targets `dev`.

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P1** [review] Merge PR #30 (`merge/main-into-dev`) into `dev`

- `main` merged into `dev`: #27, #28, #29 and Jiaxu's three commits to the
  paper (`ff2abb1`, `3a941a3`, `27f7693`). Conflicts only in
  `progress.md` and `summary.md` (both sides kept). Version 0.1.1.9003:
  the merge changes `README.md`, which is in the built package.
- After it: both websites redeploy (CI on push); #21 needs a new version.

- Andrea (2026-12-10): the benchmark article refers only to the latest
  runs, with the versions used, not to generations of runs. #27 (retime4,
  0.1.1's numbers in the README, the article and the paper) is merged into
  `main` (`57baffb`).
- #28: `dev_notes/benchmark/collect_article_results.R` (run from the root)
  merges the runs of `dev_notes/benchmark/desktop_2026-12*/` into one set
  of files in `vignettes/articles/benchmark_results/`; the article reads
  only those. Checked: every rendered table identical to `main`'s; rerun
  the script after any new run.
- Not done (not asked): the paper still reads every run through
  `paper/R/bench_results.R`, and its Methods describe the re-timings.
- **Done when:** `main` and `dev` give 0.1.1's numbers, and the article
  names only the versions timed.

### 2. **P2** [review] #21 stays on `dev` (speed session)

- #21 (open) carries 0.1.1.9001, but `dev` is now 0.1.1.9002 (#26) and
  0.1.1.9003 after PR #30: it needs `dev` merged in and the next
  version. Not re-timed: the paper's numbers are those of 0.1.1.

### 3. **P2** [review] gensel#9 into gensel's `dev`, then [decide] the overlapping reader

- gensel#9 (`perf/reader-serial`, 0.1.0.9001): chr1 ihs at 8 threads 5.22 to 4.52 s on manica01, outputs identical; numbers and design in `speed_2026-12.md` ("gensel reader: the serial steps"). gensel#8 (`perf/parallel-outputs`, the speed session) also targets `dev` without conflict: the second to merge takes 0.1.0.9002.
- The prototype of the overlapping reader is done (gensel `proto/reader-pipeline`, local in `~/project_temp/claude/gensel/wt_proto`; patches in `speed_2026-12/reader_pipeline/patches/`): ~6% of a chr1 run at 8 threads, 2-3% at 4, outputs identical. Andrea decides: a clean version (needs `--vcf-ref` and plain/gzip input kept on the current path, and a ThreadSanitizer run with clang and libomp-dev), the full pipeline (up to ~0.5 s more, more fragile), or leave it. Claude's view: leave it, or fold it into the fusion of decompression and decoding (backlog), which cuts the work itself.
- **Done when:** #9 merged; the overlap decided.

### 4. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 5. **P3** [cleanup] After the merges

- Delete the merged branches on origin: `bench/retime4`, `bench-map-rerun`,
  `bench-workflows`, `paper/benchmark-results`, `readme-speed`,
  `article-benchmark`, `release/0.1.0`, `release/0.1.1`,
  `fix/ehh-decay-int-names`, `paper/affiliation`, and
  `docs/benchmark-article`, and `docs/readme-phased` once merged (ask Andrea first).
- Laptop (laptopX1), `/media/andrea/annex/tmp/claude/tidygensel/` (360 MB):
  the worktrees `wt_wf`, `wt_article`, `wt_readme`, `wt_map`, `wt_fix`,
  `paper_review` (`git worktree remove`), and `paper_render`, `vig`,
  `bench_test`, `wf_test*`, `exttest`, `lib*`, `chk`, `src_main`, logs;
  the agent worktrees under `.claude/worktrees/` of the main checkout.
- `notes/gensel-reader` on origin: the notes before their rebase onto #30 (superseded by `notes/gensel-reader-dev`).
- gensel#9's work: laptopX1gen14 `~/project_temp/claude/gensel/` (worktrees `wt_reader`, `wt_bench`, `wt_dev`, `wt_proto`; binaries; synthetic data) and the worktree `~/git/tidygensel_notes`; manica01 `~/git/gensel_reader` (18 MB) and `~/project_temp/claude/gensel/{reader,proto,proto2}_2026-12-10` (a few MB): delete once #9 is merged and the overlap decided.
- Keep on manica01 (Andrea, 2026-12-10: the benchmark will be updated at
  some point): `~/project_temp/claude/tidygensel/bench` (236 GB: the
  inputs, `results*`, `gt_*`) and the checkouts `~/git/tidygensel_retime`
  and `~/git/tidygensel_maprerun`.

## Desktop queue

- Empty. retime4 finished on 2026-12-10 at 05:31; its command, and how to
  re-time a later version, are in `benchmark_2026-12.md`. manica01 keeps
  the benchmark files (task 5).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: `parse_chunk()` hands out 256 lines per thread; with ~640 records per chunk only 3 threads parse (a smaller piece, ~0.03-0.05 s at 8 threads).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
