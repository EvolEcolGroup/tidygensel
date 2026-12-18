# Several statistics in one pass (`loci_ehh_stats()`, `gensel ihs,nsl,ihh12`)

Computing iHS, nSL and iHH12 (or XP-EHH and XP-nSL) on the same data used to
repeat everything that does not depend on the statistic: the allele counts,
the decoding of every locus and the PBWT update, in both directions. The
branch `feat/multi-stat` (tidygensel and gensel, local only, December 2026)
computes several statistics in one sweep: one kernel call decodes and
updates the PBWT once per locus, then lets each statistic score the core.
Every result is identical to that of the statistic's own call.

## Decisions (Andrea, 2026-12-18)

| choice | alternatives | why |
|---|---|---|
| R returns a named list of tibbles, each identical to the `loci_*()` result | one wide tibble; a long tibble | the existing outputs, documentation and downstream code apply unchanged |
| statistics as spec objects, `stat_ihs()` etc., with the arguments and defaults of `loci_*()` | a character vector plus shared arguments; per-statistic lists | each statistic keeps its own defaults (`max_extend` 1e6 bp vs 100 loci, `cutoff`, `map`) and checks |
| share the sweep only (counts, decoding, PBWT) | also share the edge selection of iHS and nSL at a core | simplest change with bit-identical results; the edge sharing is a follow-up (about 40% of a scan is in `build_block_curve()`) |
| specs may differ in `maf`/`keep_low_freq`/`map`, and a statistic may appear several times; they are grouped into passes internally | one sweep only, error otherwise | matches selscan 3.1's `--multi-param`; a pass is the set of specs with the same retained loci and positions |
| R: no mixing of XP and single-population statistics; gensel: one kind per run so far | mixing in gensel, with one VCF read | see Open: mixing needs the reader and the layout to hold both kinds of groups |
| gensel options as in selscan's combined runs: one `--cutoff`/`--maf`, `--max-extend` in bp, `--max-extend-nsl` in loci (default 100) | `--max-extend ihs=1e6,nsl=200` | follows the reference tool; a single-statistic nSL run keeps `--max-extend` in loci |

### What selscan 3.1.0 does (source, tag v3.1.0)

`selscan --ihs --nsl --ihh12 --xpehh ...` shares only the loading: `runStat()`
(`src/selscan-main.cpp`) runs each statistic as a full pass of its own, even
iHS and nSL. In a combined run the data are loaded without the MAF filter
(`MULTI_MAF`) and each statistic skips the low-MAF sites. `--multi-param`
(JSON: `maf`, `cutoff`, `max-extend`, `max-extend-nsl`) runs parameter sets
on one load (`<out>.pconfigN.*`). Our sweep shares more: the PBWT itself.

## How it works

**Kernel** (`src/ehh_core.*`, shared with gensel; the old API unchanged):

- `ehh::ScanOutput {out, status}` and `ehh::MultiScanTask` (a `ScanTask`
  with one `ScanOutput` per statistic); `validate_tasks()` and
  `run_scan()` overloads take a `std::vector<ScanParams>`. Every
  statistic of one call must share `phased` and `xp` (same messages
  otherwise); the same statistic may appear several times.
- The per-core bodies of `sweep_single()`, `sweep_xp()` and
  `sweep_ihh12()` moved verbatim into `SingleScorer`, `XpScorer` and
  `Ihh12Scorer` (`score(r, s, pb)`), each with its parameters, output,
  geometry, buffers and decay caps. `run_sweep()` decodes and updates the
  PBWT once per locus and calls every scorer at a core.
- `SweepGeos`: one `SweepGeometry` per statistic, shared when they agree
  (nSL distances, `gap_scale`, `max_gap`).
- `run_tasks()`: the chunked parallelism as before; the warm-up of a chunk
  covers the longest extension of the statistics (`warm_start` is their
  minimum; 0, the serial pre-pass, if any is unbounded). `min_chunk` comes
  from the first statistic. Both `run_scan()` overloads call it.

**R** (`R/scan_multi.R`):

- `loci_ehh_stats(.x, ..., maf, keep_low_freq, phased, pop_a, pop_b,
  n_cores)`; the specs are named arguments; `maf`/`keep_low_freq` of the
  call fill the specs that leave them `NULL`.
- `.scan_multi()` is the only code path: `loci_ihs()`, `loci_nsl()`,
  `loci_ihh12()`, `loci_xpehh()` and `loci_xpnsl()` call it with one spec.
- `.sweep_sets()` groups the specs into passes by (`maf`,
  `keep_low_freq`, `map`); a statistic without a map (nSL, XP-nSL) joins
  the first pass with its loci. `ehh_scan_loci_cpp()` counts the alleles
  once and returns the roles of every `maf`; one `ehh_scan_cpp()` per pass,
  with a list of parameter lists.

**gensel** (`feat/multi-stat`, commit 6ec7433): the statistic argument is
a comma list of one kind (`ihs,nsl,ihh12`, `xpehh,xpnsl`).
`Options::stats`, `scan_options(stat)`; one `MultiScanTask` per population
(or pair) and one `run_scan()` per chromosome. Each statistic writes the
`.tsv` files and the log of its own run; an option is accepted if it
applies to any statistic of the run. Built against this branch's kernel
with `-DGENSEL_CORE_DIR=<tidygensel worktree>/src` (the submodule pointer
is not changed).

## Checks

- Refactor alone, then the R API: `benchmarks/save_outputs.R` on S (all
  sets; 4 threads, 1 thread, `min_chunk` 50) and L (4 threads): identical
  to `dev`. Full suite 2138 passed; `test-scan_multi.R` checks
  `identical()` against the separate calls at 1 and 3 cores with
  `min_chunk` 7 (grouped, extra cutoff, extra maf, iHH12 with the physical
  map, unphased, the XP pair).
- gensel: ctest 14/14; the new `multi_*` tests (`tests/run_multi.cmake`)
  compare every output of a combined run byte for byte with the
  statistic's own run (iHS+nSL+iHH12 with `--max-extend-nsl`, unphased
  nSL+iHS with `--pmap`, XP-EHH+XP-nSL at 3 threads, `min_chunk` 100).

## Numbers (indicative: laptopX1gen14, 2026-12-18, Zoom running)

Installed release builds (`lib_multi`, branch 8d39b4e; `lib_dev`, dev
88bc005). Data M: 1000 individuals (500 + 500), 300k loci, one chromosome
(`benchmarks/make_data.R ... M 1000 300000 1 100 0.001 2 0`). Medians of 3,
order alternated. Script: the session's `bench_multi.R` (separate calls in
sequence vs one `loci_ehh_stats()` call).

| analysis | cores | separate (s) | one call (s) | saving |
|---|---|---|---|---|
| iHS + nSL + iHH12 (pop a, 1000 haplotypes) | 1 | 4.64 | 3.60 | 22% |
| | 4 | 1.32 | 0.98 | 26% |
| XP-EHH + XP-nSL (a vs b) | 1 | 8.26 | 5.71 | 31% |
| | 4 | 2.30 | 1.59 | 31% |

A single statistic is unchanged (dev vs branch, 3 alternated runs each):
`loci_ihs()` 1.55 vs 1.55 s, `loci_xpehh()` 4.19 vs 4.13 s.

## Open

- Timings on manica01 (pinned, quiet), chr19 and L, 1 and 8 threads, and
  `selscan --ihs --nsl --ihh12` vs `gensel ihs,nsl,ihh12`.
- gensel: mixing single-population and XP statistics in one run (one VCF
  read): the layout would hold the selected populations and the pair, and
  the reader would store a site if any of the two kinds needs it (XP keeps
  all sites).
- gensel: several parameter sets per statistic (selscan's `--multi-param`);
  the kernel and R already allow it.
- Share the edge selection of iHS and nSL at a core (a second step).
- Before merging: update gensel's submodule to the merged tidygensel
  commit, and decide whether gensel's combined runs should also write
  selscan's `.multi.log`.
