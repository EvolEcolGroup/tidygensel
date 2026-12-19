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









