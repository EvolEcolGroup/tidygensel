# tidygensel: handover

Updated 2026-12-10 (laptopX1; release 0.1.1 in progress, then the re-time of 0.1.1 with integer locus names).
For the next session: read this and `summary.md` first. History is in
`progress.md`; the project, its parts and its conventions are in
`project.md`, and the designs in the topic documents listed in `README.md`.
The benchmark (which run each number comes from, the decisions, the
headline numbers, how to reproduce) is in `benchmark_2026-12.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | releases: 0.1.1 once `release/0.1.1` merges (it carries #24's 0.1.0 commit, so #24 closes with it); its website is at the root | none | yes | n/a |
| `dev` | development: every PR targets `dev`, with one version bump each; 0.1.1.9000 after the release; its website is in `dev/` | `main` | yes | n/a |
| `release/0.1.1` | version 0.1.1 (0.1.0 plus #20, #23), into `main` | `dev` | yes | no |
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

### 1. **P1** [claude] Release 0.1.1, re-time it with integer locus names, update the numbers on `main`

- Andrea (2026-12-10): merge #20 and #23, release `dev` to `main` as
  0.1.1, then re-run the benchmark of tidygensel and update the numbers of
  the paper, the article and the README on `main` for 0.1.1. #21 stays on
  `dev`. This replaces the earlier decision not to re-time.
- The re-time: tidygensel only (gensel, selscan, rehh and hapbin stand),
  `TG_REF` = `main` at 0.1.1, `gen_tibble(names_as_int = TRUE)`; imports at
  1 and 8 threads, scans at 1 and 8 (4 on scale_500k) on the 13 datasets,
  the extension experiment and the workflows (about 2.5 h on manica01).
- **Done when:** the paper, article and README on `main` give 0.1.1's
  numbers, and `dev` has them too (merge `main` into `dev`).

### 2. **P2** [review] #21 stays on `dev` (speed session)

- After the release `dev` is 0.1.1.9000: #21 needs `dev` merged in again
  and version 0.1.1.9001; its dev notes conflict with these (take `dev`'s
  and re-add its lines).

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

- **retime4 running** (started 2026-12-10 03:55, timing from about 04:05, expected to end about 07:00): tmux session `retime4` on manica01, status in `~/project_temp/claude/tidygensel/bench/status_retime4.md`, log `~/project_temp/claude/tidygensel/retime4.out`. Branch `bench/retime4` (checkout `~/git/tidygensel_retime`); it pushes its results to `dev_notes/benchmark/desktop_2026-12_retime4/` and posts its status on claude_jobs#6. Command:
  `TAG=retime4 HEADLINE="chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k" RUN_GENSEL=0 TG_BUILD_PINNED=1 RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 RUN_EXTENSION=1 EXT_TOOLS=tidygensel TG_REF=af15dc2833cf5114a927a191cb079a48b2bbd4f5 GENSEL_REF=9f0ca14c52498411611e393be3b9e46a296df4a1 TP_REF=cc7285539b04ec1635b808beaf750b19516c5c7e bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh`
  (tidypopgen `cc72855`, dev with #283's faster VCF reader; it needs the CRAN package libdeflate, installed on manica01 on 10 December). The other sessions were asked to hold heavy jobs: tell them when it ends.
- Then: `paper/benchmark` reads retime4 already (`bench/retime4`); copy the results into `vignettes/articles/benchmark_results/retime4/` (timings.tsv, machine_info.txt, identical.tsv, extension_timings.tsv, workflows.csv), update the README from `readme_numbers.R` (the session's scratchpad; it prints the README's tables from `paper/R/bench_results.R`), re-render, PR into `main`, then merge `main` into `dev`.

## Backlog

- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
