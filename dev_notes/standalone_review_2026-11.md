# Handover: review, optimisation and fixes of the `standalone` branch

Written on 4 November 2026, at the end of a session that ran from 3 to 4
November 2026, so that the work can be picked up later by another Claude
instance or by anyone else. It complements the project overview,
`dev_notes/project.md` (then the root `HANDOVER.md`; read that first). This
file only covers what this session did, the state it left, and what is still
open.

Andrea asked for the following, in order:

1. a thorough code review of the `standalone` branch, split among several
   agents, looking hard for performance gains, and keeping the C++ kernel
   reusable by gensel;
2. merging the performance work into `standalone` and updating
   `dev_notes/implementation.md`;
3. this handover document;
4. implementing the approved review fixes on `standalone`, with several
   agents and one commit per fix;
5. reinstalling tidypopgen from its `dev` branch before running any more
   tests;
6. moving the rules around the kernel into shared C++ used by both R and
   gensel (finding 6, "option A");
7. skipping iHS/nSL cores where EHH is undefined under the paper's
   definition (`too_few`, see section 4);
8. making the `status` column a factor;
9. pushing both repositories and opening pull requests. Andrea was away from
   the computer for the end of the session, so the open items are recorded
   here.

## 1. State of the repositories

| where | state |
|---|---|
| tidygensel `standalone` | All the work below, **pushed** to `origin/standalone`. Pull request into `main`: https://github.com/EvolEcolGroup/tidygensel/pull/1 |
| tidygensel `main` | Unchanged (71f0b7f). Its last commit (the root `HANDOVER.md`, now `dev_notes/project.md`) is merged into `standalone` (a23957d). |
| gensel `kernel-update` | From gensel `main` (377e0c4), **pushed**, with a pull request into gensel `main`. It moves gensel onto tidygensel's shared results layer (`ehh_results`) and removes gensel's own copies of those rules (net -237 lines in `src/`). It removes the obsolete placeholder core (`GENSEL_PLACEHOLDER_CORE`), updates the README, and points the submodule `external/tidygensel` at e39ae17 on the pushed `standalone` (it was f49241a; the only later tidygensel commit adds the pull request links to this file), with `tests/data/expected` regenerated for the `too_few` rule. Pull request into `main`: https://github.com/EvolEcolGroup/gensel/pull/1 |
| tidypopgen | Reinstalled on 4 November into the default library (`~/R/x86_64-pc-linux-gnu-library`) from `origin/dev` (d53025b3, "Code review fixes and performance work (#216)", 0.4.4.9010), at -O2. It replaces an old -O0 build (0.4.4.9008) that made `loci_alt_freq()` dominate total scan times. |

Local branches fully merged into `standalone` that can be deleted, with
their worktrees, which are in the session's scratch directory under
`/tmp/claude-1000/` and vanish on reboot (then run `git worktree prune` in
both repositories):

- `perf-review`;
- `fix/kernel`, `fix/tests`, `fix/r` and `fix/docs`;
- `feat/shared-results`.

In gensel's main checkout, `build-placeholder/` is an ignored build
directory of the removed placeholder mode, which can be deleted.

The old `worktree-agent-*` branches predate this session (see `dev_notes/project.md`).

Checks on the final `standalone` (7bafe6d, before this file was updated):

- the full test suite at -O2 (`Rscript benchmarks/run_tests.R . 1`): 1897
  expectations pass, with 0 failures, 0 warnings and 0 skips, in 1.6 min;
  the suite had 1216 expectations before the fixes;
- `R CMD check --no-manual` of the built tarball: Status OK,
  with no notes, including the tests and the rebuilt vignettes;
- gensel `kernel-update`, built against tidygensel 7bafe6d (the same code
  as the pushed `standalone`): no warnings with `-Wall -Wextra`, and `ctest`
  passes 12/12, including the end-to-end comparison with tidygensel
  installed in a private library (`GENSEL_E2E_TESTS=ON`). Its regenerated
  expected outputs differ only in the unphased nSL files: 357 and 292 cores
  are now `too_few`, and 7 standardised scores changed with their bins.

## 2. Performance of the kernel (merged from `perf-review`)

Ten commits, 570b423 to 487a460, changed only `src/ehh_core.cpp`, with
outputs bit-identical to the previous kernel. Each commit message gives its
own `perf stat` counts. The algorithms are described in
`dev_notes/implementation.md`, sections 2.2 to 2.8.

Kernel-only cycles on dataset L (two populations of 500 individuals, 100,000
loci; 1 thread; driver of `benchmarks/kernel/` built with the JCC mitigation):

| scan | before (f49241a) | after |
|---|---|---|
| iHS | 3.49 G | 2.32 G (-34%) |
| nSL | 3.35 G | 2.22 G (-34%) |
| iHH12 | 6.66 G | 2.84 G (-57%) |
| XP-EHH | 26.8 G | 6.57 G (-75%) |
| XP-nSL | 19.8 G | 6.55 G (-67%) |
| iHS / nSL unphased | 2.57 / 2.75 G | 1.90 / 2.32 G |
| XP-EHH / XP-nSL unphased | 14.5 / 13.8 G | 4.29 / 4.24 G |

The main gain comes from skipping edges: only the steps of an EHH curve up
to its decay are ever used, and most edges lie beyond it (88% for XP-EHH on
dataset L). The cap on the edges comes from the previous core.

- For XP (pooled EHH) and iHH12 (EHH1) the cap is a proven bound.
- For the alleles of a single population it is a guess, enlarged and retried
  until EHH decays or the cap reaches `t_cap`, so it changes only the work
  done (`dev_notes/implementation.md`, section 2.6).

The other gains:

- allele counts taken from the PBWT;
- the stack reading the divergences;
- one XP pass that selects the edges and carries the prefix counts;
- SWAR allele counting in the PBWT update;
- a 16-bit decoding table;
- iHH12 blocks built directly at offset T;
- memory: the geometry of a sweep is shared by its chunks and the
  accumulators grow on demand. Peak memory for one XP-EHH task of 4 million
  loci at 4 threads fell from 998 to 435 MB.

Verification, by a separate agent that tried to break it:

- about 423,000 cases of a differential fuzzer that links both kernels into
  one program, with byte-for-byte comparison; 20,000 of these ran under
  AddressSanitizer and UndefinedBehaviorSanitizer;
- 5,385 end-to-end R scans compared with `identical()`;
- deliberately broken kernels (mutants), all of which were detected;
- the retry paths of the cap, confirmed as exercised by counters.

Only x86-64 with GCC 13 was tested.

Open performance items:

- **Pre-pass of chunked sweeps.** With several threads and a single task,
  this serial pre-pass is the main limit to the speed-up: about 35% extra
  CPU for XP at 4 threads. Measure it on an idle machine.
- **Edge selection.** Selecting the edges inside the PBWT update could save
  10-15% for XP.
- **Haplotype order.** Numbering haplotypes by population could save 2-3%.
- **End-to-end totals.** Measure them again with the -O2 tidypopgen dev now
  installed: earlier totals on this laptop were dominated by the old -O0
  `loci_alt_freq()`.

## 3. Review findings and their status

The numbering is that of the summary given to Andrea on 4 November.

| # | finding | status |
|---|---|---|
| 1 | The copy of the PBWT state for a chunk (`firstprivate`) ran inside libgomp, where a `bad_alloc` terminates the process | fixed, b92cabb |
| 2 | Memory per chunk was O(loci of the chromosome) | fixed, 5f72eac |
| 3 | `test-parallel.R` needed 4 cores; its grouped case never chunked; its comments were wrong; it passed trivially without OpenMP | fixed, 8a1f642, 6286d1a, 1c49d7a, 75f90af; three other tests with 2 threads, a717eb9 |
| 4 | R peak memory with many groups (about 215 B per locus per group) | fixed, 655fa1c: R heap peak per locus per extra group 198 to 82 B (phased), 286 to 125 B (unphased); outputs `identical()` in 207 cases; see below |
| 5 | NA group keys broke `windows_extreme_scores()` and XP scans; a `""` key could not be selected | fixed, 1553728, eb54544: `pop_a`/`pop_b = NA` now selects the NA group, and `""` is selectable |
| 6 | Score formulas, statuses, standardisation and core rules are written twice (R and gensel) | fixed (Andrea's decision, "option A"), 4e99547, bee2e06, ba8f28f, 538f8c0, 659aed4, e330256: shared `src/ehh_results.{h,cpp}`, used by R through `src/ehh_results_rcpp.cpp`; outputs `identical()`; gensel ported on `kernel-update`. See section 4 and `dev_notes/implementation.md` section 3 |
| 7 | The kernel did not build with MSVC (GCC builtins, OpenMP tasks) | fixed, f28b599, a46d615. Fallbacks tested here with forcing macros; never built with MSVC |
| 8 | Header contract: monomorphic cores, ByteCode tables, numeric parameters, undocumented conventions | fixed, 3498835, 844b1ff, 65b5996, f5f4d75 (plus 36ce05b, an unused variable) |
| 9 | gensel's placeholder header was out of date | fixed on gensel `kernel-update` (d898900), then the placeholder core was removed altogether (5f8579a) |
| 10 | XP standardisation includes `freq_a == 1`; selscan `norm` leaves it out | decided: follow the paper (Rahman et al. 2026, Eq. 15, genome-wide over all scored loci), which is what tidygensel does; documented in the help and `dev_notes/decisions.md` |
| 11 | `ehh_decay(alt = TRUE)` normalises by n², selscan by C(n,2) + n | documented, d7663a3 |
| 12 | Stale docs (`dev_notes/decisions.md`, implementation notes, vignettes, README, DESCRIPTION, `src/README.md`) | fixed, eebf39c to d7663a3, 3d4d871, 9fe6d0f, 897ed54, d89f8cd, e06682a; gensel README on `kernel-update`, 08881e1 |
| 13 | Kernel paths never executed by the tests | fixed, 905059f, d37a5cb, b648fb9, c53782e, a3b4cf1 (see below for what remains) |
| 14 | Weak selscan checks (iHH12 tolerance applies to the whole vector; iHS v2 allows 3% mismatches; no `skip_on_cran()`) | **open**, not in the approved list |

Choices made in the fixes that Andrea may want to confirm:

- **Cores without both alleles.** The kernel now leaves status 0 (not a
  core) for single-population cores (iHS, nSL, iHH12) that lack one of the
  two alleles, as XP already did. R never passes such cores, so R outputs
  are unchanged (5,385 scans identical); only gensel or direct callers could
  see it.
- **All-heterozygous unphased cores at `maf = 0`.** Superseded by the
  `too_few` rule (section 4): they are now skipped.
- **Validation ranges.** `validate_tasks()` checks only what the kernel
  needs: `cutoff` in [0, 1], `gap_scale` > 0, no NaN, `maf` in [0, 0.5] where
  it is used, and finite, non-decreasing positions (the new `VAL_POSITIONS`).
  The R front end is stricter, and its messages come first.
- **`ehh12_steps`.** It now compares `8 M + 64` in 64 bits, which cost about
  +0.8% cycles on iHH12 through register allocation. Kept, because it is
  plainly correct.

Memory of grouped scans after 655fa1c, R heap peak / process RSS peak:

| scan | before | after |
|---|---|---|
| iHS phased | 1266 / 1697 MB | 584 / 1100 MB |
| iHS unphased | 1824 / 2427 MB | 891 / 1512 MB |
| iHH12 | 986 / 1351 MB | 467 / 973 MB |
| XP-EHH | 238 / 272 MB | 84 / 109 MB |

- **What changed.** Counts are dropped once the tasks are built, and each
  group's kernel results are freed as they are copied. The groups are bound
  one column at a time with `vctrs::list_unchop()` (`.collect_groups()`), so
  `DESCRIPTION` now requires `vctrs (>= 0.5.0)`, ae0e7a2. XP with more than
  two groups counts alleles only in the two selected populations.
- **Measurements.** These are for 300,000 loci and 100 individuals in 20
  groups, against results of 428, 611, 337 and 37 MB respectively. A rough
  extrapolation to 26 populations x 10M loci, phased, gives an R heap of
  about 51 to 21 GB, against a 19.5 GB result.
- **Speed.** The common case of one or two groups is not slower: CPU time
  new/old was 0.92-1.02. With 20 groups it was 0.78-0.87.
- **Why RSS stays above the heap.** While the kernel runs, the R tasks, the
  kernel's own copies (28 B per locus per group) and the results coexist.
- **Open, R layer.**
  - `<<-` is used four times on purpose, so that each piece is freed while
    binding. lintr's default would flag it, but the repository has no lint
    configuration.
  - The long output cannot exceed 2^31 - 1 rows (26 populations x 83M
    loci). It fails late; an early error could be added.

Kernel paths still not executed by any test:

- `run_scan`'s own throw: the wrapper validates first, so it is reachable
  only from C++ callers.
- The rethrow after the parallel region: it needs an allocation failure.
- `DecayCap::next` in XP and iHH12: never taken, since the first cap there is
  a bound.
- The `first == 0` branch of `BlockSizes::top2`.
- The merge of two iHH12 steps at the same offset.
- `VAL_OUTPUT`, and the limits on rows and loci.

Smaller items from the review, not yet done:

- R:
  - an NA in `genetic_dist` or in a position gives a cryptic error, because
    the order check runs before the NA check;
  - the missing-data message suggests imputation without mentioning
    `gt_set_imputed()`, and phased data cannot be imputed;
  - a non-integer dosage `code256` reports "missing genotypes in task 1";
  - `windows_extreme_scores()` makes one R call per window (minutes
    genome-wide for many populations);
  - `ehh_decay()` takes a locus index rather than a name;
  - XP attributes are dropped by dplyr verbs.
- Wrapper (`ehh_scan.cpp`): an NA in `is_core` counts as a core; the
  dimensions of the lookup tables are not checked.
- Tests:
  - tests with more than 2 threads need `skip_on_cran()` before a CRAN
    submission;
  - `benchmarks/run_tests.R` does not set `NOT_CRAN`, so `skip_on_cran()`
    would skip those tests in that run.
- Kernel nit: `sweep_ihh12` computes `H0 = cv.at(0)` before extracting the
  curve. This is harmless, since all events have t >= 1, but
  `cv.H(cv.P0)` says what is meant.
- Paper: `paper/tidygensel_mbe.qmd` (around line 503) and
  `paper/benchmark/plan.md` (around line 470) describe the kernel as it was
  at 4c9e40e (a "branch-free" partition, memory O(haplotypes)). Update them
  when the paper is revised.

## 4. Decisions taken at the end of the session, and what they changed

**Shared results layer ("option A", finding 6).** `src/ehh_results.{h,cpp}`
(pure C++17, namespace `ehh`, documented in the header) now holds what both
programs do around the kernel:

- the statistics and their fixed kernel parameters (`scan_params()`: nSL
  cutoff 0, XP maf 0, iHH12 phased without `alt`);
- the retained and core loci (`locus_role()`);
- the locus statuses, tied to the kernel's codes by `static_assert`, with
  their labels and combination;
- the scores of a locus (`locus_result()`);
- standardisation (`standardise_by_freq()`).

R calls it through `src/ehh_results_rcpp.cpp`, and `standardise_by_freq()`
is still an R function with the same checks. Verification and side effects:

- R outputs were `identical()` before and after: 207 outputs across
  groupings and keys, plus all scans of `benchmarks/save_outputs.R` on tiny
  and M at 1 and 4 threads.
- A 4000-case fuzz of `standardise_by_freq()` against the old R code found
  no difference.
- R post-processing got faster: phased iHS with 20 groups on 300,000 loci
  went from 6.1 to 4.3 s, and its RSS peak from 1096 to 870 MB.
- The kernel's code is unchanged. Unphased iHS shows about +3% kernel
  cycles, an alignment effect (the shared library's layout moved
  `Pbwt::update_3()`): instructions are equal, and the gap disappears with
  the JCC assembler mitigation.
- `ehh_scan_cpp()` now takes the statistic's name. A new internal
  `ehh_kernel_params_cpp()` gives the kernel parameters, used by
  `benchmarks/kernel/capture_args.R` (a150569).

gensel (`kernel-update`) uses the same functions. Points its port found
awkward, which could be smoothed in a later version of the API:

- with `using Stat = ehh::Statistic`, any gensel function named like an
  `ehh` function and taking a `Stat` becomes ambiguous (argument-dependent
  lookup);
- `locus_result()` takes contiguous per-direction arrays, but the kernel's
  output is strided, so gensel copies each locus's values first;
- `maf` is in `ScanOptions` but `keep_low_freq` is passed to `locus_role()`
  separately;
- the vector form of `standardise_by_freq()` does not return the number of
  values standardised;
- `n_integrals()` rebuilds a `ScanParams` on every call (not timed).

**`too_few` (e1265d2).** Under the paper's definitions (Rahman, Smith &
Szpiech 2026, Eq. 1 and 3: EHH divides by C(n_c, 2); Eq. 9: unphased iHS
needs both homozygous classes), EHH is undefined for a class with fewer than
2 members. Andrea decided to follow the paper, so the kernel now gives the
new status `too_few` (code 5, so `zero_ihh` is now 6) to:

- **phased iHS/nSL cores** with fewer than 2 derived or ancestral
  haplotypes;
- **unphased iHS/nSL cores** with fewer than 2 homozygous individuals of
  either allele, which includes all-heterozygous cores at `maf = 0` (at
  `maf > 0` these are still `hets`, the first rule);
- **XP scans** with a population of fewer than 2 haplotypes, where every
  core is `too_few`.

With `alt = TRUE` the threshold is 1, since the sum of squared frequencies
is defined for a single member. This was a judgement call, recorded in
`dev_notes/decisions.md` section 10; changing it is one line. Its effect:

- on unphased scans of small samples it is large: 51% of the scored cores
  of dataset tiny (50 individuals) at the default maf, 19% on M (250
  individuals). The full table is in `dev_notes/decisions.md` section 10;
- phased scans at the default maf are unchanged;
- on selscan's example data, unphased iHS now scores 2200 cores instead of
  5546. selscan v2 scores 1309 cores that tidygensel skips, and v3 3172;
- values are unchanged wherever both score;
- the kernel's differences from before are only at `too_few` cores: checked
  with `check.sh` and 440,000 fuzzer cases, 20,000 of them under the
  sanitizers.

**`status` is a factor (7bafe6d).** Its levels are the shared C++ labels in
code order: `not_core`, `ok`, `edge`, `gap`, `hets`, `too_few`,
`zero_ihh`. It saves 4 B per row. `==`, `%in%`, `filter()` and `count()`
work as before. `table()` now lists every level, and `bind_rows()` with an
old character result gives a character column.

## 5. Still open for Andrea

1. **Merge the pull requests.** First tidygensel `standalone` into `main`,
   then gensel `kernel-update` into `main`. gensel's submodule follows the
   `standalone` branch (`.gitmodules`): after the tidygensel PR is merged,
   either keep `branch = standalone` or point it at `main`.
2. **`ehh_decay()` and classes with fewer than 2 members.** It still
   reports EHH 0 for such a class; under the `too_few` decision NA would be
   consistent (`dev_notes/decisions.md` section 6).
3. **Further output slimming.** `group` as a factor (another 4 B per row),
   or an option to return core loci only.
4. **Sabeti et al. 2007.** Its standardisation of XP-EHH was not checked:
   PubMed Central refused automated access. The selscan paper (Eq. 15) and
   selscan's code were checked (`dev_notes/decisions.md`, section 2).
5. **Finding 14 and the smaller items** in section 3: weak selscan checks,
   `skip_on_cran()` before CRAN, and the R messages.
6. **The paper draft** describes the kernel as it was at 4c9e40e (section 3,
   last item), and now also needs the `too_few` rule and the shared results
   layer.

## 6. How to resume

- **Build rules.** Build and time only at -O2. To test a checkout, run
  `Rscript benchmarks/run_tests.R <path> 1`; it cleans, compiles with
  `debug = FALSE`, loads with `compile = FALSE`, and runs all the tests
  (about 2-3 min). Never time a plain `load_all()`.
- **Kernel tools.** `benchmarks/kernel/` (see its README) holds:
  - `capture_args.R`, which saves the exact kernel arguments of each scan;
  - a C++ driver for `perf stat` on the kernel alone;
  - `check.sh`, which compares two kernels bit for bit;
  - the differential fuzzer.

  For any change to `ehh_core.cpp`, use `check.sh` and the fuzzer against
  the previous commit, and compare instructions as well as cycles. On this
  i7-10510U, code alignment alone moves cycles by up to about 8%
  (`dev_notes/implementation.md`, section 3.1).
- **Datasets.** The benchmark datasets (tiny, M, L) come from
  `benchmarks/make_data.R`. The copies used in this session are in another
  session's scratch directory and should be considered lost.
- **R-level checks.** `benchmarks/save_outputs.R` and `compare_outputs.R`
  run all the scans with several parameter sets and compare the results.
- **The machine is shared.** Other agents may be running: check `uptime`,
  use `nice`, and give the load with any timing.
- **gensel check.** Configure gensel with `-DGENSEL_CORE_DIR=<a copy of
  tidygensel's src/>`, build, and run `ctest`. This checks that a change to
  `ehh_core.*` or `ehh_results.*` still builds there and gives the same
  results. When tidygensel's outputs change on purpose, regenerate gensel's
  `tests/data/expected`: install that tidygensel into a private library, run
  `R_LIBS=<lib> Rscript make_expected.R` from `tests/data`, then move the
  submodule to the pushed commit.
