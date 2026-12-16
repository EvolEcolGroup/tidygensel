# tidygensel: summary

Updated 2026-12-16 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-16).** tidygensel 0.1.1 is released, with its numbers on `main` and `dev`: on 38 analyses at 8 threads, its scans were 19 to 820 times faster than selscan v3.1.0's (median 38). `dev` (0.1.1.9005) adds the new example data (#26) and faster grouped scans (#21, not re-timed for the paper). The website is public (https://evolecolgroup.github.io/tidygensel/, `dev` under `dev/`); handover: `dev_notes/handover.md`.

**The benchmark (2026-12-08 to 10).** The first run (8 December, `desktop_2026-12/`) gave the accuracy comparisons, the mean extensions and the map rerun (#13: gensel and tidygensel identical in 102 of 102 comparisons). After the speed review (#12, #16, #17, #18; gensel#5-7; tidypopgen#281), Andrea asked for 1 and 8 threads on the performance cores and for every number to come from one pinned series. retime2 and retime2s re-timed gensel, tidygensel and selscan (8 threads), and retime3 the imports, the single-threaded selscan, rehh and hapbin, selscan's extension runs and the workflows. Details, decisions and numbers: `dev_notes/benchmark_2026-12.md`.

**Next steps**
- [ ] **P2** [review] Merge gensel#8 (outputs of the populations in parallel; chr19 ihs by population at 8 threads 6.19 to 4.63 s) and gensel#9 (the reader's serial steps; chr1 ihs at 8 threads 5.22 to 4.52 s) into gensel's `dev`, outputs identical; the second to merge takes 0.1.0.9002 (`speed_2026-12.md`).
- [ ] **P2** [decide] Paper TODOs: archiving the versions (Zenodo DOIs; pin gensel's submodule to the archived release); and the items of `dev_notes/decisions.md` marked **[needs you]**.
- [ ] **P3** [cleanup] Remove the old worktrees and scratch files on the laptops (listed in the handover). Keep the benchmark files on manica01 (`~/project_temp/claude/tidygensel/bench`, 236 GB, and its checkouts): the benchmark will be updated at some point (Andrea).

**Done**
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
