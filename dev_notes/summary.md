# tidygensel: summary

Updated 2026-12-10 (laptopX1). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-10).** The benchmark is finished: every timing of the paper (#22), the website's article (#9) and the README (#14) comes from one series of pinned runs on manica01 on 9 and 10 December (retime2, retime2s, retime3; tidygensel `75184b5`, gensel `9f0ca14`), with outputs identical to December's in 155 of 155 comparisons. On 38 analyses at 8 threads, tidygensel's scans were 16 to 690 times faster than selscan v3.1.0's (median 31). The five PRs (#13, #15, #22, #14, #9) merge in any order without conflicts; handover: `dev_notes/handover.md`.

**The benchmark (2026-12-08 to 10).** The first run (8 December, `desktop_2026-12/`) gave the accuracy comparisons, the mean extensions and the map rerun (#13: gensel and tidygensel identical in 102 of 102 comparisons). After the speed review (#12, #16, #17, #18; gensel#5-7; tidypopgen#281), Andrea asked for 1 and 8 threads on the performance cores and for every number to come from one pinned series. retime2 and retime2s re-timed gensel, tidygensel and selscan (8 threads), and retime3 the imports, the single-threaded selscan, rehh and hapbin, selscan's extension runs and the workflows. Details, decisions and numbers: `dev_notes/benchmark_2026-12.md`.

**Next steps**
- [ ] **P1** [review] Merge #13 (map rerun), #15 (runner, results and these notes), #22 (paper), #14 (README) and #9 (article; it goes on the website), in that order or any other: the paper and the website then report the final benchmark.
- [ ] **P2** [review] Merge #20 (`ehh_decay()` with integer locus names) and #21 (grouped results in C++), from the speed session; whichever merges second needs its version bump redone (they conflict only in DESCRIPTION and NEWS.md).
- [ ] **P2** [decide] Re-time tidygensel with integer locus names (`gen_tibble(names_as_int = TRUE)`, taught by #20's vignette; `gt_load()` of chr19 0.35 s instead of 1.5 s on the laptop), and its workflows after #21? Recommended: yes, once both are merged (manica01, about 1 h; handover, task 3).
- [ ] **P2** [decide] Paper TODOs: affiliations, and archiving the versions (Zenodo DOIs; pin gensel's submodule to the archived release); and the items of `dev_notes/decisions.md` marked **[needs you]**.
- [ ] **P3** [cleanup] After the merges: delete the merged branches, the laptop worktrees, `manica01:~/project_temp/claude/tidygensel/bench` (236 GB; the summaries are in `dev_notes/benchmark/`), and the manica01 checkouts `~/git/tidygensel_retime` and `~/git/tidygensel_maprerun`.

**Done**
- retime3 (all pinned, one series): imports at 1 and 8 threads, selscan/rehh/hapbin at 1 thread, selscan's extension runs, workflows; carried into #22, #9 and #14: 2026-12-10.
- Paper: the implementation as benchmarked (75184b5), the mean extensions, the development timings as a short history, the XP check; `main` merged in (Jiaxu's section 2): #22, 2026-12-10.
- retime2 and retime2s (1 and 8 threads, pinned; 155/155 outputs identical): `bench-workflows`, 2026-12-09.
- Merge #19 (tests of scans on VCFs read by tidypopgen, version 0.0.0.9007): 2026-12-09.
