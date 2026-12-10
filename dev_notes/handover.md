# tidygensel: handover

Updated 2026-12-10 (laptopX1; 0.1.1 released and re-timed; its numbers in a PR into `main`).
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
| `bench/retime4` | retime4 (tidygensel 0.1.1, integer locus names) and its numbers in the README, the article and the paper; PR into `main` | `main` | yes | no |
| `perf/group-results` | #21 (speed session): grouped results built in C++ (new speed-ups); stays on `dev` (Andrea), version to redo as 0.1.1.9001 | `dev` | yes | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

Merged on 2026-12-10 (branches still on origin, to delete: task 4):
`bench-map-rerun` (#13), `bench-workflows` (#15), `paper/benchmark-results`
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

### 1. **P1** [review] Merge the PR of `bench/retime4` into `main`, then `main` into `dev`

- Andrea (2026-12-10): release 0.1.1, re-time it, update the numbers on
  `main`. 0.1.1 is released (#25) and re-timed (retime4, 10 December
  03:58-05:31); `bench/retime4` carries the results, the scripts that read
  them, and the numbers of the README, the article and the paper.
- Checked: the article and the paper render; every number of the paper
  comes from `paper/R/bench_results.R`; the README's tables come from
  `readme_numbers.R` (session scratchpad; prints them from
  `bench_results.R`, run from `paper/`).
- After the merge (Andrea merges): merge `main` into `dev` (a PR into
  `dev`, docs and results only, no version bump), and redeploy both sites
  (CI does it on push).
- **Done when:** `main` and `dev` give 0.1.1's numbers.

### 2. **P2** [review] #21 stays on `dev` (speed session)

- The speed session made #21 0.1.1.9001 on `dev`; its next PR (vignette
  example data, a chromosome column in `ehh_decay()`) is 0.1.1.9002. Not
  re-timed: the paper's numbers are those of 0.1.1.

### 3. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 4. **P3** [cleanup] After the merges

- Delete the merged branches on origin: `bench-map-rerun`,
  `bench-workflows`, `paper/benchmark-results`, `readme-speed`,
  `article-benchmark`, `release/0.1.0`, `release/0.1.1`,
  `fix/ehh-decay-int-names`, `paper/affiliation`, and `bench/retime4` once
  merged (ask Andrea first).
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

- Empty. retime4 finished on 2026-12-10 at 05:31; its command, and how to
  re-time a later version, are in `benchmark_2026-12.md`. manica01 keeps
  the benchmark files (task 4).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
