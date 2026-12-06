# tidygensel: summary

Updated 2026-11-28 (laptopX1). One section: the package's issue in
dramanica/claude_jobs, with the single list of its tasks. Its first
paragraph, status and next steps are copied into the issue
(`scripts/sync_issue.py` of the dev-notes skill).

## tidygensel: dramanica/claude_jobs#6

tidygensel: haplotype-based selection statistics on `gen_tibble`s; the full-scale benchmark and the paper.

**Status (2026-11-28).** `main` now builds against tidypopgen `dev` (phased `gen_tibble`s from #228), all 64 tests pass, and its pkgdown website is deployed (`privatesite::browse_site("EvolEcolGroup/tidygensel")`). The benchmark PR #2 has been open since 5 Nov and needs `main` merged into it. Handover: `dev_notes/handover.md`.

On 2026-11-28 tidygensel moved from tidypopgen's deleted `phased_tibble`
branch to `dev`: phased data are built with `gen_tibble(phased = TRUE)`, and
grouped allele counts ask `loci_alt_freq()` for matrices, as its default
output changed. Its notes moved to `dev_notes/`: the project overview of
3 November is `project.md`, the design decisions `decisions.md`.

**Next steps**
- [ ] **P2** [review] Merge `main` into `benchmark`, then review and merge EvolEcolGroup/tidygensel#2 (benchmark scripts): blocks the benchmark.
- [ ] **P2** [desktop] Run the full-scale benchmark (`paper/benchmark/`, `make PROFILE=ws all`), after #2.
- [ ] **P2** [claude] Review the maths of the paper again (`paper/`), then [decide] whether to finalise it.
- [ ] **P2** [decide] The six items of `dev_notes/decisions.md` marked **[needs you]** (selscan reference, function names, missing data, the `group` column, reporting selscan's VCF results).
- [ ] **P3** [cleanup] Delete the merged branches (`standalone`, `ccr-b9133e3a-zzy7vf`, then `phased_tibble`) and the local worktrees of the November sessions.

**Done**
- Point tidygensel at tidypopgen `dev` and check the suite: `610912e`, `f87cd07`, 2026-11-28.
- Fast-forward the local `main`: 2026-11-28.
