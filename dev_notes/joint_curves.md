# Joint curves: one EHH curve for several statistics at a core

**Status:** next step after `feat/multi-stat` (Andrea, 2026-12-18). Local
branch `feat/joint-curves`, not pushed; this note holds the next steps that
were kept out of `multi_stat.md`.

## What it is

`feat/multi-stat` shares the sweep (decoding, PBWT update) between
statistics, but each scorer still builds its own EHH curves at a core:
`SingleScorer::score()` calls `build_block_curve()` for each allele block,
for iHS and again for nSL, on the same PBWT divergences (`pb.d`) of the same
blocks. `build_block_curve()` (edge selection, counting sort, run merging)
is about 40% of a scan (`speed_2026-12.md`). A joint curve builds each
block's `PairCurve` once and integrates it once per statistic.

## Why it should work

- The curves are in offsets (loci from the core), the same for iHS and nSL
  at a core; the statistics differ only in:
  - the cutoff: `ehh::scan_params()` gives nSL a cutoff of 0, iHS the
    user's (0.05), so nSL often needs a longer curve;
  - the extension limit `t_cap = min(q, first_max_extend())`: bp for iHS
    (`max_extend` 1e6), loci for nSL (100);
  - the distances used to integrate (`SweepGeometry`: gpos for iHS, one per
    locus for nSL) and the gap rules (shared `gap_scale`, `max_gap`).
- A curve built up to cap `c` holds every event up to `c`, so it serves any
  statistic that needs a cap `<= c`: build to the larger of the caps the
  statistics need (`DecayCap` guesses per statistic), integrate each up to
  its own decay and `t_cap`.

## Questions to settle first

- Bit-identity: does integrating a curve built to a larger cap give exactly
  the same doubles as the curve built to the statistic's own cap (summation
  order in `PairCurve`, `first_decay()`)? Check with `save_outputs.R`
  before anything else.
- `DecayCap`: one per statistic and block now; a joint cap should be the
  maximum, without making the single-statistic path slower.
- `alt` and the unphased merging of blocks (T_star) must agree between the
  statistics sharing a curve; share only when `alt`, `phased` and the block
  layout are the same, otherwise fall back to separate curves.
- iHH12 builds curves of pooled haplotype groups (not per allele block):
  probably not shareable; XP-EHH and XP-nSL share the pooled and per-pop
  curves in the same way as iHS and nSL.

## Other next steps (from `feat/multi-stat`)

- gensel: several parameter sets per statistic (selscan's `--multi-param`);
  the kernel and R already allow it (specs of the same statistic).
- gensel: write selscan's `.multi.log` in combined runs?
- After both PRs merge: point gensel's submodule to the merged tidygensel
  commit on `dev`.
- If needed for the paper: timings on manica01, and
  `selscan --ihs --nsl --ihh12` vs `gensel ihs,nsl,ihh12`.
