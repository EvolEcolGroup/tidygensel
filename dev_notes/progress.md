# tidygensel: progress

Newest entry first. Never rewrite old entries.

## 2026-12-06 to 2026-12-07 (laptopX1gen14 + manica01): paper review, #2 merged, manica01 benchmark launched

- **Done:** Full mathematical, code-consistency, Figure 1, and MBE editorial review of `paper/tidygensel_mbe.qmd` stored in `dev_notes/paper_review_2026-12.md`. Merged `main` into `benchmark`, ported `paper/benchmark/lib/phased_vcf.R` to `tidypopgen::gen_tibble(phased = TRUE)`, added optional CPU pinning (`PIN_CPUS_*`), added the $\bar{T}$ extension experiment (`09_extension.sh`, `09b_mean_extension.R`, `lib/mean_extension.cpp`), fixed `04_simulate.py` to stream `ts.write_vcf()` directly into `bgzip`, passed `make test-pipeline` (all 28 accuracy checks OK, confirming 2,200/2,200 unphased iHS identical to selscan v3.0.1), and merged `benchmark` into `main` (`64cc5cc`). Built all 6 tools and conda env on `manica01`, downloaded `PROFILE=ws` data, ran `sim_sweep`/`scale_10k`/`scale_50k`, and launched `dev_notes/benchmark/run_desktop.sh` in tmux `tidygensel_bench` (waits for `tidypopgen`'s overnight P-core benchmark to finish first).
- **Where:** `main`: `bc6b1e2`, `64cc5cc`, `cd0aade`, `87eedee`, and this update.
- **Notes changed:** `paper_review_2026-12.md`, `README.md`, `benchmark/run_desktop.sh`, `summary.md`, `handover.md`, `progress.md`.

## 2026-11-28 (laptopX1): tidypopgen dev, the website, notes in dev_notes/

- **Done:** `Remotes:` moved from tidypopgen's deleted `phased_tibble` branch
  to `dev`; phased data built with `gen_tibble(phased = TRUE)` (the
  re-export of `gen_tibble_phased()` dropped); grouped allele counts with
  `loci_alt_freq(type = "matrix")`. The pkgdown website, deployed to
  `pkgdown-site` by privatesite's workflow. The notes moved from the root
  and `dev/` to `dev_notes/`, with every path that names them.
- **Where:** `main`: `e739c6b`, `f1dd40a`, `610912e`, `f87cd07`, `53afa56`,
  and the notes commit; pushed.
- **Result:** 64 of 64 tests pass against tidypopgen `dev`; the website
  builds with no errors.
- **Notes changed:** all (new layout: `README.md`).

## 2026-11-03 to 2026-11-05 (laptopX1): earlier sessions

- Recorded before this log existed: the project and its state on 3 November
  in `project.md` (sections 3 and 4), the review and optimisation of
  `standalone` on 3 and 4 November in `standalone_review_2026-11.md`.
