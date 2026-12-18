# Joint curves: one EHH curve for several statistics at a core

**Status (2026-12-18, laptopX1gen14):** prototype on the local branch
`feat/joint-curves` (commits f8fc01b, 7426dce, from `dev` bac66b6), not
pushed. Results identical to separate calls; a combined call now costs
about as much as its slowest statistic alone.

## What it is

`loci_ehh_stats()` (and gensel's lists) share the sweep, but each scorer
used to build its own EHH curves at a core: `build_block_curve()` for each
allele block, for iHS and again for nSL, on the same PBWT divergences;
`build_from_pbwt()` + `build_xp_curves()` for XP-EHH and again for XP-nSL.
Curve building was 64% of the kernel time of a combined iHS + nSL call
(perf, W, 1 thread), the PBWT update 17%.

## Design (decided while exploring; Andrea asked for the exploration)

- **The curves do not depend on the statistic.** The events of a block's
  curve up to a cap depend only on the core, the block and the PBWT
  divergences; only the cutoff of the early check, `alt` (in `H()`) and
  `m` are per statistic, and are applied by each scorer on the shared
  events.
- **A per-core cache, shared by the scorers of a kind:** `CurveCache`
  (three allele blocks, the cap up to which each holds events, the work
  buffers) for iHS and nSL; `XpCurveCache` (pooled, pop 0, pop 1) for
  XP-EHH and XP-nSL. A scorer alone gets a cache of its own (same work as
  before). iHH12 builds EHH12 step functions of its own: not shared.
- **Each scorer reads up to its own cap.** `first_decay()` and
  `first_distinct()` take a limit (events beyond it are ignored, as if
  the curve had been built to the cap); the integrals never go beyond
  the cap (T <= cap). The early check is done on the cached curve
  (`H(P_at(c)) > cutoff`, the same number as from the run sizes).
- **The decay is looked up first.** Before building, a scorer looks for
  its decay in the shared curve, up to min(cached cap, t_cap): the first
  offset at which EHH falls to the cutoff is the same whatever cap finds
  it ("the cap only changes the work").
- **Order of the scorers:** by kind, then by increasing cutoff (nSL, with
  cutoff 0, before iHS), so that the longest curves are built first. The
  results do not depend on the order.

## Checks

- 88 combined variants (`joint_check.R` in the session scratchpad; S_v2
  and L_v2; 1 and 4 threads; `min_chunk` 2000 and 37): iHS+nSL, with
  iHH12, the same statistic at several cutoffs and extensions, `alt`
  mixed, unphased, `trunc_ok`, `keep_low_freq` with the physical map,
  gaps, XP pairs (alt, unphased, several cutoffs and extensions, swapped
  populations): all `identical()` to `dev` (`lib_multi`, bac66b6).
- `save_outputs.R` on S (1 and 4 threads, all sets) and L: all match.
- Test suite 2138 passed; gensel ctest 17/17 built against the branch.

## Numbers (laptopX1gen14, 2026-12-18; indicative: Zoom and the file
indexer running, other sessions holding their work)

Installed release builds; W: 8000 individuals in two populations of 4000
(`make_data.R ... W 4000 100000 1 100 0.001 2 0`), 100k loci; medians of 3,
two alternated rounds.

| call | threads | dev (s) | joint (s) | alone (s) |
|---|---|---|---|---|
| iHS + nSL (pop a, 8000 haplotypes) | 1 | 2.46 | 1.63 | iHS 1.55 |
| | 4 | 0.64 | 0.44 | iHS 0.41 |
| iHS + nSL unphased | 1 | 2.34 | 1.54 | |
| | 4 | 0.61 | 0.42 | |
| XP-EHH + XP-nSL | 1 | 5.79 | 4.49 | XP-EHH 4.40 |
| | 4 | 1.60 | 1.30 | XP-EHH 1.25 |

One statistic alone is unchanged (5 runs x 3 rounds: XP-EHH 4.44 vs 4.45 s,
iHS 1.56 vs 1.57 s). L (1000 haplotypes): iHS + nSL 0.55 to 0.44 s.

gensel on L as a VCF (1000 individuals, 100k loci, whole run; dev 2b6d301
vs built with `-DGENSEL_CORE_DIR` on the branch): `ihs,nsl` 1.52 to 1.14 s
(1 thread), 0.68 to 0.61 s (4); `xpehh,xpnsl` 1.59 to 1.31 s, 0.74 to
0.66 s; all four 2.77 to 2.10 s, 1.06 to 0.88 s; `ihs` alone unchanged.

## Next steps

- Decide whether to open a PR (tests: an R test that a combined call is
  identical to the separate calls with nSL given before and after iHS
  already exists in spirit in `test-scan_multi.R`; add one with `alt`
  mixed and unphased); notes in `implementation.md` section 2.8/3 and
  NEWS ("faster").
- Desktop timings if needed for the paper.

## Other next steps (from `feat/multi-stat`)

- gensel: several parameter sets per statistic (selscan's `--multi-param`);
  the kernel and R already allow it (specs of the same statistic).
- gensel: write selscan's `.multi.log` in combined runs?
- If needed for the paper: timings on manica01, and
  `selscan --ihs --nsl --ihh12` vs `gensel ihs,nsl,ihh12`.
