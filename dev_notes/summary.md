# tidygensel: summary

Updated 2026-12-10 (laptopX1). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-10).** The benchmark is finished: every timing of the paper (#22), the website's article (#9) and the README (#14) comes from one series of pinned runs on manica01 on 9 and 10 December (retime2, retime2s, retime3; tidygensel `75184b5`, gensel `9f0ca14`), with outputs identical to December's in 155 of 155 comparisons. On 38 analyses at 8 threads, tidygensel's scans were 16 to 690 times faster than selscan v3.1.0's (median 31). The five PRs (#13, #15, #22, #14, #9) were merged on 10 December, so the paper on `main` and the website report the final benchmark; handover: `dev_notes/handover.md`.

**The benchmark (2026-12-08 to 10).** The first run (8 December, `desktop_2026-12/`) gave the accuracy comparisons, the mean extensions and the map rerun (#13: gensel and tidygensel identical in 102 of 102 comparisons). After the speed review (#12, #16, #17, #18; gensel#5-7; tidypopgen#281), Andrea asked for 1 and 8 threads on the performance cores and for every number to come from one pinned series. retime2 and retime2s re-timed gensel, tidygensel and selscan (8 threads), and retime3 the imports, the single-threaded selscan, rehh and hapbin, selscan's extension runs and the workflows. Details, decisions and numbers: `dev_notes/benchmark_2026-12.md`.

**Next steps**
- [ ] **P2** [review] Merge into `dev`, in this order, #20 (`ehh_decay()` with integer locus names; the vignette teaches `names_as_int`; version 0.1.0.9001) and #21 (grouped results in C++: `loci_ihs()` by population on chr19, 8 threads on manica01, 4.76 to 3.62 s, identical outputs; version 0.1.0.9002), then gensel#8 (the outputs of the populations written in parallel: 6.19 to 4.63 s). `dev` is merged into both, and the R 4.6 failure of #21 is fixed (`71120d4`).
- [ ] **P2** [decide] Paper TODOs: Jiaxu Han's affiliation (given as Zoology, to check), and archiving the versions (Zenodo DOIs; pin gensel's submodule to the archived release); and the items of `dev_notes/decisions.md` marked **[needs you]**.
- [ ] **P3** [cleanup] Delete the merged branches (`bench-map-rerun`, `bench-workflows`, `paper/benchmark-results`, `readme-speed`, `article-benchmark`), the laptop worktrees, `manica01:~/project_temp/claude/tidygensel/bench` (236 GB; the summaries are in `dev_notes/benchmark/`), and the manica01 checkouts `~/git/tidygensel_retime` and `~/git/tidygensel_maprerun`.

**Done**
- Merged the benchmark PRs #13, #15, #14, #9 and #22; the paper's authors are Jiaxu Han (first) and Andrea Manica (last, corresponding): 2026-12-10.
- Decided: no re-time with integer locus names or after #21; the paper's numbers stand (Andrea, 2026-12-10).
- retime3 (all pinned, one series): imports at 1 and 8 threads, selscan/rehh/hapbin at 1 thread, selscan's extension runs, workflows; carried into #22, #9 and #14: 2026-12-10.
- Paper: the implementation as benchmarked (75184b5), the mean extensions, the development timings as a short history, the XP check; `main` merged in (Jiaxu's section 2): #22, 2026-12-10.
- retime2 and retime2s (1 and 8 threads, pinned; 155/155 outputs identical): `bench-workflows`, 2026-12-09.
- Merge #19 (tests of scans on VCFs read by tidypopgen, version 0.0.0.9007): 2026-12-09.
