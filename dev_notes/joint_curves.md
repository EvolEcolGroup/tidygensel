# Joint curves: one EHH curve for several statistics at a core

**Status (2026-12-18, laptopX1gen14):** branch `feat/joint-curves` (from
`dev` bac66b6). Results identical to separate calls; a combined call now
costs about as much as its slowest statistic alone.

## What it is

`loci_ehh_stats()` (and gensel's lists) share the sweep, but each scorer
used to build its own EHH curves at a core: `build_block_curve()` for each
allele block, for iHS and again for nSL, on the same PBWT divergences;
`build_from_pbwt()` + `build_xp_curves()` for XP-EHH and again for XP-nSL.
Curve building was 64% of the kernel time of a combined iHS + nSL call
(perf, W, 1 thread), the PBWT update 17%.

## Design (2026-12-18; Andrea asked to explore joint curves, then for the PR)

- **The curves do not depend on the statistic.** The events of a block's
  curve up to a cap depend only on the core, the block and the PBWT
  divergences; only the cutoff of the early check, `alt` (in `H()`) and
  `m` are per statistic, and are applied by each scorer on the shared
  events.
- **A per-core cache, shared by the scorers of a kind:** `CurveCache`
  (three allele blocks, the cap up to which each holds events, the work
  buffers) for iHS and nSL; `XpCurveCache` (pooled, pop 0, pop 1) for
  XP-EHH and XP-nSL. A scorer alone gets a cache of its own (same work as
  before). Until December 2026 iHH12 built EHH12 step functions of its
  own: see "iHH12 joins the sweep" below.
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

## iHH12 joins the sweep (December 2026)

Draft `perf/ihh12-shared-curves` (6957285), ported onto the AVX2 kernel
of `perf/simd-curves` in `perf/ihh12-shared-curves-port` (lead 6 of the
local notes `speed_leads.md`).

- **EHH12 is cached too.** `CurveCache` also holds the EHH12 step
  function of the core (`sf`, exact up to `sf_cap`), shared by the iHH12
  scorers of the sweep: a scorer reads it up to its own cap, and extends
  it (`ensure_ehh12()`) only if the decay is not found there.
- **One pass for the three.** When iHH12 shares the sweep with iHS or
  nSL, `build_phased_with_ehh12()` builds the curves of blocks 0 and 1
  and the step function together: the kept edges of each block are
  counting-sorted by offset, the offsets above the EHH12 cap are merged
  for the curves only, and from that cap down to 1 each merge updates the
  curve weights and the block sizes of EHH12 (`BlockSizes`) at once. The
  EHH12 cap is the largest first cap of the iHH12 scorers
  (`max_ihh12_first_cap()`); the curve caps are raised to it.
- **It falls back to separate builds** when a cap is far above the
  number of kept edges (`16 n + 256`, as `build_block_curve()`), or the
  EHH12 cap above `8 M + 64` (as `ehh12_steps()`).
- **Port onto the AVX2 kernel.** The draft used dev's 32-bit order and
  run arrays of `BlockCurveWork`; the AVX2 kernel moved them into
  `IndexScratch` (16-bit up to 65,534 kept edges). The joint pass uses
  `IndexScratch`'s 32-bit arrays, allocated on demand (`ensure32()`), and
  selects its edges with `select_edges()` and `sum_run_two_P()`, so it
  takes the same vector paths (and the same `set_simd_level()` switch)
  as `build_block_curve()`. A 16-bit version of the joint pass is a
  possible follow-up.
- **Checks:** the 18 + 13 combined variants of `joint_check.R` and
  `joint_check_h12.R` (S and L, 1 and 4 threads, default chunks and 37)
  all `identical()` to dev; test suite 2240 passed; the new tests of
  `test-scan_multi.R` ("iHH12 keeps its results when it shares a pass
  with iHS and nSL", and the scalar/SSE2/AVX2 paths test) cover the
  joint pass.

## Checks

- 88 combined variants (`joint_check.R` in the session scratchpad; S_v2
  and L_v2; 1 and 4 threads; `min_chunk` 2000 and 37): iHS+nSL, with
  iHH12, the same statistic at several cutoffs and extensions, `alt`
  mixed, unphased, `trunc_ok`, `keep_low_freq` with the physical map,
  gaps, XP pairs (alt, unphased, several cutoffs and extensions, swapped
  populations): all `identical()` to `dev` (`lib_multi`, bac66b6).
- `save_outputs.R` on S (1 and 4 threads, all sets) and L: all match.
- Test suite passed; gensel ctest 17/17 built against the branch.
- `test-scan_multi.R`, "statistics that share the curves of a core keep
  their results": iHS and nSL (alt, cutoffs, extensions, nSL first or
  not) and the XP pair, phased and unphased, small chunks. It fails if a
  scorer reuses a shared curve built to a smaller cap (checked by
  mutation); dropping the read limit of `first_decay()` and
  `first_distinct()` changed no result in the tests.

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
