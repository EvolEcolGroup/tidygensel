# Memory checks and the gensel–tidygensel differences (December 2026)

Sanitizer and valgrind runs of tidygensel and gensel, and the cause of
the last-digit differences between them in the December benchmark. Run on
manica01 (E-cores 8–23) on 9 December 2026: tidygensel at `main` 06fae06
(core identical to gensel's submodule 8e10003), gensel 579ccd4, gcc 13.3,
R 4.5.2, valgrind 3.22. Scripts and logs:
`~/project_temp/claude/tidygensel/memcheck/` on manica01. They are scratch
files, to be deleted.

## Memory checks: all clean

| program | check | runs | result |
|---|---|---|---|
| gensel | ASan + UBSan (`-O1 -g`, halt on error), unit tests | 23 tests, 754 checks | pass, 0 reports |
| gensel | ASan + UBSan, the benchmark's commands on `chr19_small` and `xp_chr1_small` (iHS, nSL, iHH12, XP-EHH, XP-nSL, phased and unphased) | 9 analyses × 1 and 4 threads | 0 reports; outputs byte-identical to the benchmark's |
| gensel | valgrind memcheck (`RelWithDebInfo`, `--leak-check=full --track-origins=yes`), same commands | 9 analyses, 1 thread | 0 errors, no definite leaks; outputs byte-identical |
| tidygensel | ASan + UBSan build (`R_MAKEVARS_USER`, `LD_PRELOAD` of libasan and libubsan), same analyses | 9 analyses × 1 and 4 threads | 0 reports; results identical to the benchmark's |
| tidygensel | ASan + UBSan, `tests/testthat` | full suite | 0 failed, 0 errors, 0 reports |
| tidygensel | valgrind memcheck (`R -d valgrind`, release build), same analyses | 9 analyses × 1 and 4 threads | `ERROR SUMMARY: 0 errors` |

Not run: ThreadSanitizer (it needs an instrumented libgomp to avoid false
reports on OpenMP).

Under valgrind, tidygensel's XP-EHH on `xp_chr1_small` differed from the
benchmark's output. The reason is the parsing below, not a memory error:
valgrind emulates `long double` with 53 bits, so under valgrind R happens
to read the map correctly, and tidygensel then matched gensel.

## The gensel–tidygensel differences: R's number parsing

In the benchmark, gensel and tidygensel agreed in 42 of 51 analyses. The
other nine (iHS on chr1; iHS and iHH12 on `sim_neutral`; XP-EHH on
`xp_chr1` and `xp_chr1_small`) differed in at most 80 scores per analysis,
all below 3e-6 relative. The cause:

- R converts decimal text (`as.numeric()`, `read.table()`, `scan()`,
  `data.table::fread()`) through an 80-bit `long double`, then rounds to a
  double. For numbers almost halfway between two doubles, this double
  rounding returns the farther one. Example: `21.7304266492` is read as
  `0x1.5bafd3daa70dcp+4`, where `strtod()` gives `0x1.5bafd3daa70ddp+4`.
  Both errors are about 1.776e-15, and they differ by 1e-19.
- gensel and selscan read the map with `strtod()`, which rounds correctly.
- The benchmark read the map for tidygensel with `fread()`. Positions it
  misread by one unit in the last place:

  | map | misread |
  |---|---|
  | chr1 | 1,622 of 5,795,045 |
  | `xp_chr1` | 352 |
  | `sim_neutral` | 1,018 |
  | chr10 | 983 |
  | `sim_sweep` | 185 |
  | `xp_chr1_small` | 77 |
  | chr19_small | 24 |
  | `scale_*` | 9–15 |
  | chr6 | 2 |
  | chr19 | 0 |

- The shifts change the integrals only where they are tiny, in stretches
  where the map is nearly flat (about 1e-14 cM on integrals of about
  1e-6 cM). They show in XP-EHH, the log of a ratio close to one.
- Ruled out:
  - **Compiler flags:** both programs build with `-O2`, without `-march`,
    so no FMA.
  - **Summation order:** permuting the individuals leaves tidygensel's
    output bit-identical.
- Causal test: tidygensel given the `strtod()` positions (as hexadecimal
  floats) matched gensel at every locus of `xp_chr1_small`, phased and
  unphased XP-EHH. Before, 2 phased and 10 unphased scores differed.

Fix: `read_genetic_map()` (0.0.0.9002, PR #11) reads map files with
`strtod()`, and the benchmark uses it. On the chr1 map it gives the
`strtod()` value at every position, in 5.9 s (`fread()`: 1.5 s).

Not done: the benchmark's tidygensel outputs were not regenerated with the
new reader. The comparisons above show they would equal gensel's.
