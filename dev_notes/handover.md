# tidygensel: handover

Updated 2026-11-28 (laptopX1). For the next session: read this and
`summary.md` first. History is in `progress.md`; the project, its parts and
its conventions are in `project.md`, and the designs in the topic documents
listed in `README.md`.

## Branches

| branch | purpose | base | pushed | merged |
|---|---|---|---|---|
| `main` | the package; points at tidypopgen `dev` | none | yes | n/a |
| `benchmark` | the benchmark scripts (`paper/benchmark/`), reading the real VCFs with tidypopgen's phased import | `main` | yes | no (PR #2) |
| `phased_tibble` | an earlier move to tidypopgen's phased `gen_tibble`s (3 commits, 2026-11-05), superseded on `main` | `main` | yes | no: check, then delete |
| `ccr-b9133e3a-zzy7vf` | a cloud review branch (1 commit, also on `phased_tibble`) | `main` | yes | no: delete |
| `standalone` | the pure C++ core for gensel | `main` | yes | yes (into `main`) |
| `pkgdown-site` | the website, deployed by CI (never edit or push by hand) | none | yes (CI) | n/a |

Local only (from the sessions of 3 to 5 November, their work merged):
`feat/shared-results`, `fix/docs`, `fix/kernel`, `fix/r`, `fix/tests`,
`perf-review`, and five `worktree-agent-*`, with worktrees under
`/tmp/claude-1000/-media-andrea-annex-git-tidygensel/` (prunable) and
`.claude/worktrees/`.

## Next tasks

The next steps of `summary.md`, in the same order and with the same labels.

### 1. **P2** [review] Merge `main` into `benchmark`, then review and merge #2

- **Branch:** `benchmark` (PR #2).
- **Read first:** `paper/benchmark/plan.md`.
- **Do:** merge `main` (tidypopgen `dev`, the website, the notes moved to
  `dev_notes/`; a trial merge had no conflicts). Then port
  `paper/benchmark/lib/phased_vcf.R`, which still calls
  `tidypopgen::gen_tibble_phased()` and `tidygensel::gen_tibble_phased()`
  (gone since 2026-11-28): use `tidypopgen::gen_tibble(<vcf or matrix>,
  phased = TRUE)`, and fix its path to `dev_notes/decisions.md` (left out on
  `main` to keep the merge clean). Then run `make test-pipeline` in
  `paper/benchmark/` (136 runs on two tiny datasets).
- **Done when:** #2 is merged.

### 2. **P2** [desktop] Run the full-scale benchmark

- After #2. See the desktop queue.

### 3. **P2** [claude] Review the maths of the paper again, then [decide] whether to finalise it

- **Read first:** `paper/tidygensel_mbe.qmd` (render with
  `quarto render paper/tidygensel_mbe.qmd`; the PDF needs the LaTeX package
  `lineno`), `dev_notes/decisions.md`.
- **Do:** check the definitions and equations against the code and selscan;
  list the TODOs left (co-authors, funding, Zenodo DOI, literature on earlier
  PBWT-based EHH, the benchmark results, the cost against the extent of EHH).
- **Done when:** Andrea has the list and decides.

### 4. **P2** [decide] The six items of `dev_notes/decisions.md` marked **[needs you]**

- The phased encoding (section 1; tidypopgen adopted it in #228, so this is
  now settled), which selscan is the reference (section 2), reporting
  selscan v3's results from VCF input to its authors, the names of the
  functions (`loci_ihs()` or `gt_ihs()`), loci with missing genotypes, and
  the name and type of the output `group` column. Each item gives the options
  and the current choice.

### 5. **P3** [cleanup] Branches and worktrees

- Delete `standalone` and `ccr-b9133e3a-zzy7vf` on origin; check that
  nothing of `phased_tibble` is missing from `main`, then delete it.
- Remove the local branches and worktrees listed under "Branches"
  (`git worktree prune`, then `git branch -D`).

## Desktop queue

### Full-scale benchmark (after #2)

- **Branch and set-up:** `main` after #2; tools built by
  `paper/benchmark/01b_build_tools.sh` (selscan v2.1.1 and v3.0.1, rehh
  3.2.3, hapbin 1.3.0, gensel); datasets downloaded by the scripts.
- **Run:** `make PROFILE=ws all` in `paper/benchmark/` (a 4-core subset;
  `PROFILE=full` is about 16 node-days), timing-sensitive: yes.
- **Results:** as `paper/benchmark/plan.md` says; commit the summaries.
- **Report:** a progress entry, and a log comment in claude_jobs#6.

## Backlog

- gensel: options that do not apply to a statistic (errors now; selscan
  ignores them), and continuous integration (CMake and CTest, with the
  submodule). When tidygensel's core changes, update gensel's pin and run its
  tests (`project.md`, section 4).
