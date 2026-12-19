# tidygensel: handover

Updated 2026-12-19 (laptopX1gen14; the speed work merged: #49-#56 into `dev`, now 0.1.2.9008, and gensel#16 into gensel `dev`; before that, 2026-12-18: release 0.1.2, `feat/multi-stat`).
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
| gensel `main` / `dev` | gensel 0.1.2 on `main` (submodule at tidygensel's 0.1.2 on `main`), `dev` 0.1.2.9001 (submodule at tidygensel `dev` d21bffe; packed genotypes and faster reader, gensel#16); several statistics (gensel#11) and parameter sets (`ihs,ihs:maf=0.01`, `--multi-param`; gensel#13) | n/a | yes | n/a |

All the older branches were merged and deleted (2026-12-16; `feat/multi-stat` and `feat/joint-curves`, and gensel's `feat/multi-stat` and `feat/multi-param`, on 2026-12-18). Local only, never pushed (Andrea): `notes/speed-leads` (`dev_notes/speed_leads.md`: the speed leads, tried and dropped, with numbers). The pushed speed branches (`perf/*`) are merged and can be deleted.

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

### 1. **P1** [desktop] retime5: re-time tidygensel and gensel at `dev` (Andrea, 2026-12-19)

- **What:** the retime4 command of `benchmark_2026-12.md` with the new
  commits, and gensel too: tidygensel `dev` d21bffe (0.1.2.9008), gensel
  `dev` 44b184d (0.1.2.9001), tidypopgen cc72855 (as retime4: tidypopgen
  has changed only for webR and LD pruning since, nothing the benchmark
  calls). Not selscan, rehh or hapbin (Andrea): their retime2/retime3
  numbers stand.
- **Command** (on manica01, in tmux or `systemd-run --user`, from a
  checkout of a new branch `bench/retime5` from `dev` in
  `~/git/tidygensel_retime`; `SETUP_ONLY=1` first):

  ```bash
  TAG=retime5 HEADLINE="chr19 xp_chr1 sim_sweep scale_100k scale_500k chr10 chr6 chr1 sim_neutral chr19_small xp_chr1_small scale_10k scale_50k" \
    RUN_GENSEL=1 TG_BUILD_PINNED=1 RUN_SELSCAN=0 RUN_WORKFLOWS=0 RUN_WF_TIDYGENSEL=1 \
    RUN_EXTENSION=1 EXT_TOOLS="gensel tidygensel" \
    TG_REF=d21bffe30a18403041a4f2edaf5d2a54f7b9f32d \
    GENSEL_REF=44b184d2e203fbf44d069e595e5212d1e3771a62 \
    TP_REF=cc7285539b04ec1635b808beaf750b19516c5c7e \
    bash ~/git/tidygensel_retime/dev_notes/benchmark/run_retime.sh
  ```

- **Time:** about 2-2.5 h on a quiet machine (retime4, tidygensel alone,
  took 1 h 33 min; gensel's phases took ~50 min in retime2). manica01 must
  be quiet: list the other sessions and ask them to stay off it for the
  whole run (autogeoref ran ~22 cores there on 19 Dec).
- **Check before launching:** `RUN_WF_TIDYGENSEL=1` merges tidygensel's
  workflow steps with retime2's selscan and gensel steps (`WF_BASE`), so
  gensel's workflow steps would stay at retime2's version: see whether the
  script can rerun gensel's steps alone, or say so in the results.
- **Done when:** outputs identical to retime4/December (`compare_retime.R`;
  every merge kept results bit for bit), then the article, README and paper
  tables updated with `collect_article_results.R`, in a PR (results in
  `dev_notes/benchmark/desktop_2026-12_retime5/`).
- **Decide first (Andrea):** retime4 timed a release (0.1.1), as decided
  on 2026-12-10 ("the published numbers should be those of the
  release"). Release 0.1.3 of tidygensel and gensel before re-timing, or
  time `dev`?

### 2. **P2** [decide] Paper TODOs and open decisions

- `paper/tidygensel_mbe.qmd`: authors are Jiaxu Han (first) and Andrea
  Manica (last, corresponding), both of the Department of Zoology (Andrea,
  2026-12-10). Still open: the Zenodo DOIs of the archived versions, and gensel's submodule pinned to the archived
  tidygensel release (Data availability).
- `dev_notes/decisions.md`: the items marked **[needs you]**.

### 3. **P3** [cleanup] Scratch files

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

- retime5 (task 1): about 2-2.5 h, P-cores 0-7, a quiet machine; results
  in `dev_notes/benchmark/desktop_2026-12_retime5/` on `bench/retime5`.

## Backlog

- Small speed leads (each 1-5%, in `speed_leads.md` on the local branch `notes/speed-leads`): serial result assembly (`ehh_results_cpp`, ~3% at 8 threads), allele counts of interleaved groups (gather path), a moving pointer in `first_max_extend`, shorter chunk warm-ups (small regions at many threads only).
- Kernel: parallelism within a locus for very many haplotypes (with 500,000 haplotypes the PBWTs of 8 chunks outgrow the L3 cache; 4 threads are faster). See `speed_2026-12.md`.
- tidypopgen `gt_load()`: mostly `readRDS()` of the loci table; factors for the alleles and integer names would halve it (integer names: #20).
- tidypopgen: libdeflate in `gen_tibble()` (half of its CPU on chr1 is zlib; Andrea to decide).
- gensel: fuse BGZF decompression with genotype decoding for records of very many samples (memory bound at 250k samples).
- gensel: `parse_chunk()` hands out 256 lines per thread; with ~640 records per chunk only 3 threads parse (a smaller piece, ~0.03-0.05 s at 8 threads).
- gensel: options that do not apply to a statistic (errors now; selscan ignores them), and continuous integration (CMake and CTest, with the submodule). When tidygensel's core changes, update gensel's pin and run its tests (`project.md`, section 4).
