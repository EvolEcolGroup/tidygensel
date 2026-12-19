# tidygensel: summary

Updated 2026-12-19 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-19).** tidygensel and gensel 0.1.4 are released (gensel with binaries for Linux, macOS and Windows, and CI on all three); `dev` is 0.1.4.9000 in both. retime5 re-timed both at 0.1.4 on manica01 (outputs identical; their runs are a median ~20% faster than the 0.1.1/0.1.0 numbers), and #62 brings the numbers to the article and the README (the paper is submitted and left as it is). selscan 3.2, which adopted our PBWT algorithm, was timed as a separate tool on the local branch `bench/selscan32`; handover: `dev_notes/handover.md`.

**The benchmark after the releases (2026-12-19).** With eight threads, over the 38 analyses on whole chromosomes and large samples, a tidygensel run from a `gen_tibble` is 8.0 to 380 times as fast as selscan 3.1 (median 27), and gensel 12 to 520 times (median 36). selscan 3.2 was timed on the same cells; its results stay on the local branch `bench/selscan32` until Andrea decides how to show them.

**Next steps**
- [ ] **P1** [review] Review and merge #62 (retime5: the article's data and the README's Speed section with tidygensel 0.1.4 and gensel 0.1.4; nothing under `paper/`). Then [decide]: bring them to `main` now (the GitHub page and the website's root), or at the next release?
- [ ] **P2** [decide] Show selscan 3.2 next to selscan 3.1 in the article and the README? Its results are ready on the local branch `bench/selscan32` (`dev_notes/benchmark_selscan32.md` there).
- [ ] **P2** [decide] Paper TODOs: archiving the versions (Zenodo DOIs; pin gensel's submodule to the archived release); and the items of `dev_notes/decisions.md` marked **[needs you]**.
- [ ] **P3** [claude] Optional, lead 10: shorter or shared warm-ups of the chunks of a sweep in `run_tasks()`; small regions at many threads only: done when timed on manica01 at 8 threads, kept only if faster.
- [ ] **P3** [cleanup] Delete the merged release, post-release, CI and `perf/*` branches of both repositories, the merged worktrees and the scratch of the releases and of retime5 (listed in the handover; the branch deletion was blocked for Andrea's OK). Keep the benchmark files on manica01 (`~/project_temp/claude/tidygensel/bench`, 236 GB, and its checkouts).

**Done**
- retime5 on manica01 (tidygensel 0.1.4 and gensel 0.1.4, 155/155 and 62/62 outputs identical), results on `bench/retime5`, #62 opened; selscan 3.2 timed (local branch `bench/selscan32`): 2026-12-19.
- Released tidygensel and gensel 0.1.3 (#58, #59; gensel#17, #18) and 0.1.4 (#60, #61; gensel#20, #21; gensel's Windows fix and `NEWS.md`); gensel CI and release binaries (gensel#19), README links to them (gensel#22, #23): 2026-12-19.
- Clean-up of the packed and speed work: the worktrees, merged local branches and scratch of both sessions removed (including `~/project_temp/claude/gensel` on both machines); left: `~/project_temp/claude/tidygensel/speed_review` on manica01 (~2 GB, deletion awaits Andrea) and real-data copies on the laptop (~3 GB): 2026-12-19.
- Merged #54 (curves and allele counts), #55 (packed input, after dev), #56 (rare-allele update; macOS arm64 build fixed in aaed225) into tidygensel `dev` (0.1.2.9008), and gensel#16 (packed genotypes, submodule on d21bffe) into gensel `dev`; whole-run outputs identical (34/34 files): 2026-12-19.
- Merged the speed stack (#49 tests, #50 SIMD curves, #51 shared iHH12 curves, #52 capped guesses, #53 neighbouring cores) into `dev`, now 0.1.2.9005: 2026-12-18.
- Merged gensel#9 (the reader's serial steps) and gensel#8 (outputs of the populations in parallel) into gensel's `dev`, now 0.1.0.9002; README: the section Speed leads with total times: 2026-12-16.
- Merged #33 into `main`, and `main` into `dev`: the benchmark article compares total times, as the paper, with figures first and the tables and scan times further down: 2026-12-16.
- Merged #30 (`main` into `dev`), #31 (notes) and #21 (grouped results in C++; 0.1.1.9004) into `dev`; the notes copied to `main`; merged branches deleted; GitHub Pages on, from `pkgdown-site`: 2026-12-16.
- The overlapping reader: prototyped (~6% at 8 threads) and left as a recorded experiment (Andrea, 2026-12-11; `speed_2026-12.md`).
- Merged #29 (README: the phased encoding as a table) into `main`, and #26 (new example data with a sweep; `ehh_decay()` returns `chromosome`; 0.1.1.9002) into `dev`: 2026-12-10.
- Benchmark article: one set of results (`collect_article_results.R`), the versions named, no run history; Andrea's paper and README edits: #28 merged (`4a7d18e`), 2026-12-10.
- Merged #27 (retime4's numbers) into `main` (`57baffb`): 2026-12-10.
- retime4: tidygensel 0.1.1 re-timed with integer locus names (51/51 outputs identical); README, article and paper updated on `bench/retime4`: 2026-12-10.
- Released 0.1.1 on `main` (#25, `af15dc2`); `dev` at 0.1.1.9000: 2026-12-10.
- Merged #20 (`ehh_decay()` with integer names) and #23 into `dev`: 2026-12-10.
- Branches: `dev` created at 0.1.0.9000 in tidygensel and gensel (gensel's `main` was already 0.1.0); #20, #21, #23 and gensel#8 target `dev`: 2026-12-10.
- Merged the benchmark PRs #13, #15, #14, #9 and #22; the paper's authors are Jiaxu Han (first) and Andrea Manica (last, corresponding): 2026-12-10.
- retime3 (all pinned, one series): imports at 1 and 8 threads, selscan/rehh/hapbin at 1 thread, selscan's extension runs, workflows; carried into #22, #9 and #14: 2026-12-10.
- Paper: the implementation as benchmarked (75184b5), the mean extensions, the development timings as a short history, the XP check; `main` merged in (Jiaxu's section 2): #22, 2026-12-10.
- retime2 and retime2s (1 and 8 threads, pinned; 155/155 outputs identical): `bench-workflows`, 2026-12-09.
- Merge #19 (tests of scans on VCFs read by tidypopgen, version 0.0.0.9007): 2026-12-09.









