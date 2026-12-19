# tidygensel: handover

Updated 2026-12-19, afternoon (laptopX1gen14 + manica01: releases 0.1.3 and 0.1.4 of tidygensel and gensel, gensel's CI and release binaries, retime5 (#62), selscan 3.2 timed on a local branch).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | releases: 0.1.4 (`d0119f4`, #60; no code change from 0.1.3, #58); its website is at the root | none | yes | n/a |
| `dev` | development: every PR targets `dev`, with one version bump each; 0.1.4.9000 (#61); its website is in `dev/` | `main` | yes | n/a |
| `bench/retime5` | retime5's results, the article's data and the README's numbers for tidygensel 0.1.4 and gensel 0.1.4; version 0.1.4.9001: **#62**, for Andrea's review | `dev` | yes | no |
| `bench/selscan32` | selscan v3.2.0 timed as a separate tool (`selscan32`): scripts, `compare_selscan.R` and the results in `dev_notes/benchmark/desktop_2026-12_selscan32/`. **Local only** (Andrea): worktrees `~/git/tidygensel_ss32` (laptopX1gen14, the newest: af96656) and `~/git/tidygensel_selscan32` (manica01, 00b63b3) | `bench/retime5` (c93f413) | no | no |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) and published by GitHub Pages at https://evolecolgroup.github.io/tidygensel/ (`main` at the root, `dev` in `dev/`) | none | yes (CI) | n/a |
| gensel `main` / `dev` | gensel 0.1.4 on `main` (`5dea8ba`, submodule at tidygensel 0.1.4; release v0.1.4 has binaries for Linux x86-64/arm64, macOS arm64/Intel 13.3+, Windows), `dev` 0.1.4.9000 (submodule at tidygensel `dev` b55ab64). CI on Linux, macOS and Windows for every PR and push (gensel#19); `release.yml` builds the binaries on each push to `main` with a new x.y.z | n/a | yes | n/a |

Also local only, never pushed (Andrea): `notes/speed-leads` (`dev_notes/speed_leads.md`). Merged but not yet deleted (the deletion was blocked; Andrea to delete or allow): tidygensel `release/0.1.3`, `release/0.1.4`, `post-release/0.1.3`, `post-release/0.1.4` and the merged `perf/*`; gensel `ci/workflows`, `docs/download-binaries`, `merge/main-into-dev`, `release/0.1.3`, `release/0.1.4`, `post-release/0.1.3`, `post-release/0.1.4`, and `ci/workflows-main` (an early draft of the CI, superseded by #19; never merged). `perf/cap-guesses` (no PR) is the speed session's.

Branch model (Andrea, 2026-12-10): `main` holds releases (x.y.z), `dev`
development versions (x.y.z.9000 and up, one bump per merged PR, NEWS under
`# tidygensel (development version)`). The pkgdown workflow deploys `main`
at the root and `dev` into `dev/`, and stops if a branch has the wrong kind
of version. gensel follows the same model (`project(VERSION)` in
CMakeLists.txt), and its releases keep tidygensel's version (Andrea,
2026-12-18): the two `main` branches carry the same x.y.z (gensel `main`
built on the kernel of that tidygensel release), and both `dev` branches
x.y.z.9xxx; gensel#12 made gensel's `main` 0.1.1; both moved to 0.1.2 together on
2026-12-18. When tidygensel is released, release gensel with the same
version (its submodule at the release), and add its section to gensel's
`NEWS.md`, which the release notes copy. gensel's CI builds and tests every
PR on Linux, macOS and Windows; still run `ctest` locally before merging
kernel changes. At each gensel release, update the version in the links of
its README's binaries table (Installation).

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P1** [review] #62: the article and the README with tidygensel 0.1.4 and gensel 0.1.4

- **What:** retime5's results (`dev_notes/benchmark/desktop_2026-12_retime5/`),
  the article's data rebuilt (`collect_article_results.R`), the article's
  date of the runs, every number of the README's Speed section (from the
  article's own code), version 0.1.4.9001. Nothing under `paper/`: the
  paper is submitted (Andrea, 2026-12-19).
- **Checks done:** 155/155 headline and 62/62 workflow outputs identical;
  the article renders; the README's numbers reproduce the old README from
  the old data. CI of #62 to check before merging.
- **Then [decide]:** bring the README and article to `main` too (the
  GitHub page and the website's root show `main`), as #27 and #33 did, or
  wait for the next release?

### 2. **P2** [decide] selscan 3.2 in the article and the README?

- Timed on manica01 (19 Dec, 09:50-11:50, quiet) on selscan 3.1's cells,
  the extension experiment and both workflows; outputs identical or last
  digit. Results, numbers and the reasons for its speed are on the local
  branch `bench/selscan32` only (Andrea: keep them local for now), in
  `dev_notes/benchmark_selscan32.md` there; do not copy them to a pushed
  branch or an issue until Andrea decides.
- **To add it:** `collect_article_results.R` would need `selscan32` in
  `timed_runs` and the article a label (`tool_label`, as in
  `10c_workflow_tables.R`); the scripts on `bench/selscan32` already know
  the tool. Done when Andrea decides, and a PR from that branch is open.

### 3. **P2** [decide] Paper TODOs and open decisions

- The paper is submitted (Andrea, 2026-12-19). Still open: the Zenodo DOIs
  of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 4. **P3** [claude] Optional, lead 10

- Shorter or shared warm-ups of the chunks of a sweep in `run_tasks()`
  (`speed_leads.md` on `notes/speed-leads`): small regions at many threads
  only; done when timed on manica01 at 8 threads, kept only if faster.

### 5. **P3** [cleanup] Branches, worktrees, scratch

- Delete the merged branches listed above (local and on GitHub), and the
  local worktree `~/git/tidygensel_release` (tidygensel) and
  `~/git/gensel_ci`, `~/git/gensel_main_ci` (gensel) on laptopX1gen14.
  After #62 merges: `~/git/tidygensel_bench5` (`bench/retime5-collect`).
- laptopX1gen14, `~/project_temp/claude/`: `tidygensel/bench_smoke32`
  (1.3 GB, the selscan 3.2 smoke test), `tidygensel/gensel_build013`
  (23 MB), `tidygensel/article_render`, `tools/` (111 MB: bcftools 1.25,
  built for the workflow smoke test).
- manica01, `~/project_temp/claude/tidygensel/bench/`: `smoke5/`,
  `../rlib_retime5smoke`, `bin/gensel-44b184d*` (the dev smoke test),
  `compare_selscan_v2.R`, `compare_selscan_v3.R`, the launch and intruder
  scripts and logs (`*retime5*`, `*selscan32*`). Keep the rest
  (`bench`, 236 GB, and the checkouts `~/git/tidygensel_retime`,
  `~/git/tidygensel_selscan32`): the benchmark will be updated again
  (Andrea, 2026-12-10).
- The six outdated R packages were updated into the user library on
  manica01 (optparse 1.9.1, class 7.3-24, KernSmooth 2.23-27, lattice
  0.23-1, MASS 7.3-66, Matrix 1.7-8); the system copies are older.

## Desktop queue

- None. manica01 is free (autogeoref runs there again from 12:01).

## Backlog

- Small speed leads (each 1-5%, in `speed_leads.md` on the local branch `notes/speed-leads`): serial result assembly (`ehh_results_cpp`, ~3% at 8 threads), allele counts of interleaved groups (gather path), a moving pointer in `first_max_extend`, shorter chunk warm-ups (small regions at many threads only).
- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: `parse_chunk()` hands out 256 lines per thread; with ~640 records per chunk only 3 threads parse (a smaller piece, ~0.03-0.05 s at 8 threads).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
