# tidygensel: summary

Updated 2026-12-07 (laptopX1gen14 + manica01). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-12-07).** PR #2 (`benchmark`) is ported to `tidypopgen::gen_tibble(phased = TRUE)`, validated end-to-end (`make test-pipeline`, 28/28 accuracy checks OK), and merged into `main`. All tools (`tidygensel`, `gensel`, `selscan` v2.1.1 & v3.0.1, `hapbin`, `rehh`, `bcftools`/`msprime`) are built on `manica01` and the unattended benchmark + $\bar{T}$ extension runner (`dev_notes/benchmark/run_desktop.sh`) is running in tmux `tidygensel_bench`. Full mathematical and editorial review comments on the paper are stored in `dev_notes/paper_review_2026-12.md`. Handover: `dev_notes/handover.md`.

**Update 2026-12-07 (laptopX1).** selscan v3.1.0 is now the reference: on branch `selscan-3.1` (local, not pushed) tidygensel matches it at every locus where EHH is defined (iHH12 stops on EHH12, XP drops pooled-monomorphic loci, unphased nSL complementary curves run until all individuals are distinct; tests 1925/0); the paper on `paper/math-and-clarity` (`7c3eab0`, not pushed) reports it.

**Next steps**
- [ ] **P1** [review] Review branch `selscan-3.1` (236a0bf, 1040a67), push it and merge into `main`; then update gensel's pin and its tests: blocks the benchmark accuracy checks.
- [ ] **P2** [desktop] Full benchmark with selscan v3.1.0 added as the accuracy reference, tidygensel/gensel from `selscan-3.1`.
- [ ] **P3** [decide] Unphased statistics with `alt = TRUE`: also stop when all individuals are distinct, as selscan v3.1.0? (recommend yes).
- [ ] **P2** [desktop] Monitor and collect the `manica01` benchmark + $\bar{T}$ experiment results (`dev_notes/benchmark/desktop_2026-12/`, tmux `tidygensel_bench`): unblocks finalising the paper.
- [ ] **P2** [claude] Apply all edits from `dev_notes/paper_review_2026-12.md` and plug in the `manica01` benchmark tables and figures (`paper/tidygensel_mbe.qmd`, `paper/R/fig_schematic.R`), after the desktop run finishes.
- [ ] **P2** [decide] The remaining items of `dev_notes/decisions.md` marked **[needs you]** (selscan reference, function names, missing data, the `group` column, reporting selscan's VCF results) plus paper submission TODOs (co-authors, funding, Zenodo DOIs).
- [ ] **P3** [cleanup] Delete merged/superseded branches (`benchmark`, `standalone`, `ccr-b9133e3a-zzy7vf`, `phased_tibble`) and prune `manica01:~/project_temp/claude/tidygensel/` once benchmark results are committed.

**Done**
- Review paper maths, Figure 1, and MBE structure (`dev_notes/paper_review_2026-12.md`): `bc6b1e2`, 2026-12-06.
- Port `paper/benchmark/lib/phased_vcf.R`, pass `make test-pipeline`, add $\bar{T}$ experiment, and merge `benchmark` (#2) into `main`: `64cc5cc`, 2026-12-06.
- Fix `04_simulate.py` to stream VCF directly into `bgzip`, build all tools on `manica01`, and launch unattended benchmark in tmux: `87eedee`, 2026-12-07.
