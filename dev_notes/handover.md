# tidygensel: handover

Updated 2026-12-18 (laptopX1gen14; `feat/multi-stat` in both repositories, see `multi_stat.md`, pushed: #45 and gensel#11 into `dev`; before that, 2026-12-16: #30, #31 and #21 merged into `dev`, the notes copied to `main`, old branches deleted, the website public; gensel#8 and gensel#9 merged).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | releases: 0.1.2 (`release/0.1.2`, from `dev` with #45 and #46), after 0.1.1 (`af15dc2`, #25); its website is at the root | none | yes | n/a |
| `dev` | development: every PR targets `dev`, with one version bump each; 0.1.2.9000 and up after the release; its website is in `dev/` | `main` | yes | n/a |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) and published by GitHub Pages at https://evolecolgroup.github.io/tidygensel/ (`main` at the root, `dev` in `dev/`) | none | yes (CI) | n/a |
| gensel `main` / `dev` | gensel 0.1.2 on `main` (submodule at tidygensel's 0.1.2 on `main`), `dev` 0.1.2.9000 (submodule at tidygensel's `dev`); several statistics (gensel#11) and parameter sets (`ihs,ihs:maf=0.01`, `--multi-param`; gensel#13) | n/a | yes | n/a |

All the older branches were merged and deleted (2026-12-16; `feat/multi-stat` and `feat/joint-curves`, and gensel's `feat/multi-stat` and `feat/multi-param`, on 2026-12-18).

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
version (its submodule at the release). gensel has no continuous integration:
build and run `ctest` before merging.

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 2. **P3** [cleanup] Scratch files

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
  the benchmark files (task 2).

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: `parse_chunk()` hands out 256 lines per thread; with ~640 records per chunk only 3 threads parse (a smaller piece, ~0.03-0.05 s at 8 threads).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
