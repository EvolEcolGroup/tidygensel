# tidygensel: summary

Updated 2026-12-19 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-19).** tidygensel and gensel 0.1.2 are released (18 Dec); `dev` is 0.1.2.9008, with the speed work merged: #49-#53, #54 (faster curves and allele counts), #55 (packed input of the kernel) and #56 (rare-allele update), all with identical outputs (100k haplotypes, iHS + nSL + iHH12: -26% against 0.1.2.9005). gensel's `dev` has the packed genotypes (gensel#16: peak memory 2.2-3.6x lower) and the faster reader (scale_500k at 8 threads 10.2 to 6.3 s). The speed leads above ~3% are done; the small ones left are in `dev_notes/speed_leads.md` (local branch `notes/speed-leads`); handover: `dev_notes/handover.md`.

**The speed work (2026-12-18 to 19).** A review of four speed drafts gave #49-#53; overnight, the curve side gave #54, and the gensel session the packed input (#55), the rare-allele update (#56) and gensel#16 (packed genotypes, faster reader). Every change keeps the results bit for bit. Not yet re-timed for the paper (retime5, below). The leads tried and dropped are in `speed_leads.md` (local branch `notes/speed-leads`).

**Next steps**
- [ ] **P1** [desktop] retime5: re-time tidygensel (`dev` d21bffe) and gensel (`dev` 44b184d) on a quiet manica01, with tidypopgen cc72855 as retime4; not the other tools. ~2-2.5 h; command and checks in `dev_notes/handover.md` (task 1). First [decide]: release 0.1.3 before re-timing (the paper times releases), or time `dev`? Done when outputs are identical to retime4 and the article, README and paper tables are updated in a PR.
- [ ] **P3** [claude] Optional, lead 10: shorter or shared warm-ups of the chunks of a sweep in `run_tasks()`. They matter only for small regions at many threads (+19% instructions at 6 threads on a 5 Mb region; 1-7% of the loci on whole chromosomes): done when timed on manica01 at 8 threads, kept only if faster.
- [ ] **P2** [decide] Paper TODOs: archiving the versions (Zenodo DOIs; pin gensel's submodule to the archived release); and the items of `dev_notes/decisions.md` marked **[needs you]**.
- [ ] **P3** [cleanup] Remove the old worktrees and scratch files on the laptops (listed in the handover). Keep the benchmark files on manica01 (`~/project_temp/claude/tidygensel/bench`, 236 GB, and its checkouts): the benchmark will be updated at some point (Andrea).

**Done**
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









