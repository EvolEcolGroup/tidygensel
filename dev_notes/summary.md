# tidygensel: summary

Updated 2026-12-09 (laptopX1gen14). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-09).** `main` (`75184b5`) follows selscan v3.1.0 and holds the speed review with identical outputs: #12, #16 and #17 (kernel for very large samples: iHS on 500,000 haplotypes at 8 threads 7.3 to 6.55 s, on 100,000 1.28 to 0.35 s against December's pin, manica01); gensel is pinned to it (`9f0ca14`), tidypopgen#281 is in `dev`. The benchmark article's session (`article-benchmark`) re-times all three on manica01, on 8 P-cores instead of 16 cores. Handover: `dev_notes/handover.md`.

**Earlier (2026-12-07).** PR #2 (`benchmark`) was ported to `tidypopgen::gen_tibble(phased = TRUE)`, validated end-to-end (`make test-pipeline`, 28/28 accuracy checks OK) and merged into `main`; all the tools are built on `manica01`, where the unattended benchmark runs (`dev_notes/benchmark/run_desktop.sh`).

**Update 2026-12-08 (laptopX1).** selscan v3.1.0 is now the reference, and `main` follows it (merged from `selscan-3.1`): tidygensel matches it at every locus where EHH is defined (iHH12 stops on EHH12, XP drops pooled-monomorphic loci, unphased nSL complementary curves run until all individuals are distinct, `alt` stops once all are distinct; tests 1925/0). The benchmark now runs only selscan v3.1.0. gensel's pin follows `main`. The paper on `paper/math-and-clarity` (`7c3eab0`, not pushed) reports it.

**Speed review (2026-12-09).** #12 is merged and gensel pinned to it. Three PRs with identical outputs, merged the same day: tidygensel #16 (fewer R garbage collections; `loci_ihs()` on chr19 at 8 threads 1.29 to 0.97 s), gensel#5 (VCF reader with libdeflate 1.27 bundled; chr19 at 8 threads 4.49 to 1.91 s) and tidypopgen#281 (`perf/vcf-reader`) (`gen_tibble()` 2.3x at 1 thread). Details in `dev_notes/speed_2026-12.md`.

**Next steps**
- [ ] **P1** [desktop] Re-time tidygensel (`75184b5`), gensel (`9f0ca14`) and tidypopgen (`dev` at `0fb0023`) on manica01, 8 threads on the P-cores in place of 16 (the benchmark article's session, started 2026-12-09): the article's and paper's timings.
- [ ] **P2** [decide] More than about 300,000 haplotypes run faster with fewer than 8 threads on manica01 (500,000: 4 threads 16.5 s, 8 threads 24.3 s): cap the concurrent chunks in the kernel (needs timing on both machines, then re-timing `scale_500k`), or only a note in the documentation? Recommended: the note now, the cap if the paper quotes `scale_500k`.
- [ ] **P1** [desktop] Full benchmark rerun on `main` with selscan v3.1.0 only (handover: reinstall, move the old checkpoints aside, `run_desktop.sh`, ~4-5 h for ws): the paper's timings and accuracy.
- [ ] **P2** [review] Push `paper/math-and-clarity` (`7c3eab0`, the v3.1.0 comparison) when ready, after merging `main` into it.
- [ ] **P2** [desktop] Monitor and collect the `manica01` benchmark + $\bar{T}$ experiment results (`dev_notes/benchmark/desktop_2026-12/`, tmux `tidygensel_bench`): unblocks finalising the paper.
- [ ] **P2** [claude] Apply all edits from `dev_notes/paper_review_2026-12.md` and plug in the `manica01` benchmark tables and figures (`paper/tidygensel_mbe.qmd`, `paper/R/fig_schematic.R`), after the desktop run finishes.
- [ ] **P2** [decide] The remaining items of `dev_notes/decisions.md` marked **[needs you]** (selscan reference, function names, missing data, the `group` column, reporting selscan's VCF results) plus paper submission TODOs (co-authors, funding, Zenodo DOIs).
- [ ] **P3** [cleanup] Check, then delete the unmerged branches `ccr-b9133e3a-zzy7vf` and `phased_tibble` (superseded), and prune `manica01:~/project_temp/claude/tidygensel/` once benchmark results are committed.

**Done**
- Merge #17 (`75184b5`) and pin gensel to it (gensel#6, `9f0ca14`); desktop timings in `dev_notes/speed_2026-12.md`: 2026-12-09.
- Delete the merged branches of tidygensel, gensel and tidypopgen's `perf/vcf-reader`: 2026-12-09.
- Merge the speed review: tidygensel #16 (`e584e72`), gensel#5 (`1446bca`, core pinned to `e584e72`), tidypopgen#281 (`0fb0023` into `dev`): 2026-12-09.
- Merge #12 (faster kernel) and pin gensel to it (gensel#4): 2026-12-09.
- Follow selscan v3.1.0 (iHH12, XP, unphased nSL, `alt`), benchmark on v3.1.0 only, merged into `main`; gensel pinned: 2026-12-08.
- Review paper maths, Figure 1, and MBE structure (`dev_notes/paper_review_2026-12.md`): `bc6b1e2`, 2026-12-06.
- Port `paper/benchmark/lib/phased_vcf.R`, pass `make test-pipeline`, add $\bar{T}$ experiment, and merge `benchmark` (#2) into `main`: `64cc5cc`, 2026-12-06.
- Fix `04_simulate.py` to stream VCF directly into `bgzip`, build all tools on `manica01`, and launch unattended benchmark in tmux: `87eedee`, 2026-12-07.
