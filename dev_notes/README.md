# Developer notes: what is where

Notes for developers and coding assistants. They are not part of the built
package (`.Rbuildignore`), nor of its website.

| file | what it holds |
|---|---|
| `summary.md` | For the maintainer: the status, and the next steps copied into dramanica/claude_jobs#6. |
| `handover.md` | The branches, the next tasks, the desktop queue and the backlog. Read it first. |
| `progress.md` | The log of the sessions, newest first. |
| `project.md` | tidygensel, gensel and the MBE paper: what they are, where their parts are, how to build and test them, the conventions agreed with Andrea (the root `HANDOVER.md` until 2026-11-28). |
| `decisions.md` | Every design choice and every difference from selscan (v2.0 and v3), with the items that need Andrea's decision (the root `DECISIONS.md` until 2026-11-28). |
| `implementation.md` | How the PBWT, the pair counting, selscan's rules, XP, unphased data and iHH12 are implemented, and how genotypes are read from the backing file. |
| `standalone_review_2026-11.md` | The review, optimisation and fixes of the `standalone` branch on 3 and 4 November 2026 (formerly `dev/handover.md`). |
| `paper_review_2026-12.md` | Review of `paper/tidygensel_mbe.qmd` and `paper/R/fig_schematic.R` (maths, complexity, code consistency, Figure 1, and MBE edits) to apply once benchmarks finish. |
| `benchmark_2026-12.md` | The benchmark of the paper, the article and the README (manica01, 8 to 10 December 2026): which run each timing comes from (`benchmark/desktop_2026-12*/`), the design decisions, `benchmark/run_retime.sh`, the headline numbers and how to reproduce them. |
| `benchmark_selscan32.md` | selscan v3.2.0 (PBWT) timed as a separate tool next to selscan 3.1, gensel and tidygensel (manica01, 19 December 2026): decisions, numbers, how to reproduce. In the README and the article since #62. |
| `speed_2026-12.md` | The speed review of 9 December 2026: tidygensel's scan path (#12, #16), gensel's VCF reader (gensel#5, libdeflate 1.27 bundled; its serial steps, gensel#9, and the pipelining still open) and tidypopgen's VCF reader, with the desktop timings and the scripts behind them (`speed_2026-12/`). |
| `joint_curves.md` | After `multi_stat.md`: the EHH curves of a core shared by iHS and nSL, and by XP-EHH and XP-nSL (design, checks, timings). |
| `multi_stat.md` | Several statistics in one PBWT sweep: `loci_ehh_stats()` and the `stat_*()` specs, the kernel's scorers and `MultiScanTask`, `gensel ihs,nsl,ihh12`, what selscan 3.1 shares, the checks and the first timings (branch `feat/multi-stat`, December 2026). |
| `memcheck_2026-12.md` | ASan, UBSan and valgrind runs of tidygensel and gensel (all clean), and the cause of their last-digit differences: R's double-rounded number parsing, fixed by `gt_add_genetic_dist()` here and in tidypopgen's `gen_tibble()` (tidypopgen#280). |
