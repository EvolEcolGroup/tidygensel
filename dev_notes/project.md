# tidygensel, gensel and the MBE paper

What the project is, where its parts are, how to build and test it, and the
conventions agreed with Andrea. Written on 2026-11-03 as the handover of the
project (the root `HANDOVER.md` until 2026-11-28): sections 3 and 4 give the
state on that date. The current branches and next steps are in
`dev_notes/handover.md`. Read this first, then `dev_notes/decisions.md`,
`dev_notes/implementation.md` and `paper/benchmark/plan.md`.

## 1. What this project is

**tidygensel** is an R package that computes haplotype-based selection
statistics (EHH decay, iHS, nSL, XP-EHH, XP-nSL, iHH12; phased and unphased)
on the `gen_tibble` objects of
[tidypopgen](https://github.com/EvolEcolGroup/tidypopgen) (branch
`dev`). It reproduces selscan's results, but computes them with a
positional Burrows-Wheeler transform (PBWT) swept once along each chromosome,
so that the cost per core does not depend on how far EHH extends: it is
14-156x faster than selscan v3.0.1 on a 1000-haplotype x 100k-locus dataset
(see README).

**gensel** (https://github.com/EvolEcolGroup/gensel) is a standalone command
line program that reads VCF files directly (no backing file) and compiles the
same C++ core, taken from tidygensel as a git submodule.

A **paper** for Molecular Biology and Evolution is drafted in `paper/`
(Quarto), with a planned **benchmark** in `paper/benchmark/` that replicates
the benchmark of the selscan 2.1 paper (Rahman, Smith & Szpiech 2025, MBE
42(11): msaf275).

## 2. Repositories, branches and where things are

| where | what |
|-------|------|
| tidygensel `main` | the package (R/, src/, tests/, vignettes/), `dev_notes/decisions.md`, `dev_notes/implementation.md` (algorithms, use of the backing file), `paper/` (manuscript and benchmark plan), `benchmarks/` (speed harness used during optimisation), `data-raw/` (scripts that build the selscan fixtures and the example data) |
| tidygensel `standalone` | the kernel split into a pure C++ core (`src/ehh_core.h`, `src/ehh_core.cpp`, no R dependencies) and a thin Rcpp wrapper (`src/ehh_scan.cpp`), plus input validation and safer error handling in the kernel; `main` merged into it at `f49241a` (pushed; gensel is pinned to this commit). To be reviewed, then merged into `main` (see section 4) |
| gensel `main` | CMake project; `external/tidygensel` is a submodule pinned to tidygensel's `standalone` branch; streaming VCF reader adapted from tidypopgen's parser; CLI (`gensel ihs|nsl|ihh12|xpehh|xpnsl ...`); TSV outputs; CTest tests comparing with tidygensel |
| tidypopgen `dev` | the version of tidypopgen that tidygensel is developed against (`Remotes:` since 2026-11-28; `speed_to_merge`, then `phased_tibble`, before): phased `gen_tibble`s, `gen_tibble(phased = TRUE)`, merged in EvolEcolGroup/tidypopgen#228 |

Other local branches named `worktree-agent-*` in tidygensel were used by
helper agents; their work is merged, and they can be deleted.

Important files:

- `dev_notes/decisions.md`: every design choice and every difference from selscan
  (v2.0 vs v3), with the items that need Andrea's input marked
  **[needs you]**.
- `dev_notes/implementation.md`: how the PBWT, the pair counting, the integration
  with selscan's rules, XP, unphased and iHH12 work, and how genotypes are
  read from the tidypopgen backing file.
- `vignettes/tidygensel.Rmd` (getting started) and
  `vignettes/good_practice.Rmd` (good practice for selection scans, based on
  Rahman, Smith & Szpiech 2026, which must stay properly acknowledged).
- `paper/tidygensel_mbe.qmd`: the manuscript draft (render with
  `quarto render paper/tidygensel_mbe.qmd`; rendered files are not tracked;
  the PDF needs the LaTeX package `lineno` for line numbers).
- `paper/benchmark/plan.md` and scripts `01_...` to `08_...`: the benchmark.

## 3. Status on 2026-11-03 (what was done and verified)

- Phased encoding in tidypopgen's FBM: `0|0` = 0, `0|1` = 1, `1|1` = 2,
  missing = 3, `1|0` = 4; `code256 = code_phased = c(0, 1, 2, NA, 1, NA...)`
  identifies phased data (`is_phased()`). `gen_tibble_phased()` built phased
  gen_tibbles from a haplotype matrix (since 2026-11-28,
  `tidypopgen::gen_tibble(phased = TRUE)`, which also reads phased VCFs).
- Statistics: `loci_ihs()`, `loci_nsl()`, `loci_xpehh()`, `loci_xpnsl()`,
  `loci_ihh12()`, `ehh_decay()`, `standardise_by_freq()`,
  `windows_extreme_scores()` (selscan `norm --bp-win`).
- Validation: a slow, independent R implementation of selscan's rules in the
  tests agrees to 1e-10 (grids of parameters, random small datasets); outputs
  match selscan v2.0.0 and v3.0.1 on selscan's example data wherever the two
  versions agree or are not buggy (tables in `dev_notes/decisions.md` and README;
  fixtures in `tests/testthat/fixtures/selscan.rds`).
- Code review (two review agents plus my own fixes) and speed optimisation
  (counting-sort event accumulation, single-pass stacks, checkpointed parallel
  sweeps, iHH12 without sorting), all with bit-identical outputs.
- `R CMD check`: clean except a NOTE from this laptop's compiler flags.
- `standalone` branch: outputs bit-identical to `main` (24 parameter sets
  and 9 large scans), all tests pass, `R CMD check` with no notes; speed
  unchanged overall (-1.6% total kernel time; XP-EHH about 3% slower, XP-nSL
  about 7% faster, others within 1%). On this laptop's Intel CPU the speed of
  the hot loops depends on code alignment (JCC erratum): compare perf counters
  rather than wall times when benchmarking changes (`dev_notes/implementation.md`,
  section 3.1, on that branch).
- gensel: pushed to GitHub (`main`, 11 commits); a fresh
  `git clone --recurse-submodules` builds and passes its 11 CTest tests;
  identical to tidygensel `main` on 107 comparisons (all statistics, phased
  and unphased, several parameter sets, two chromosomes, several
  populations, two-file XP, 1 and 3 threads); reads VCF directly, one
  chromosome at a time, without a backing file; ASan/UBSan clean.
- The selscan 3 paper (Rahman, Smith & Szpiech 2026, Human Population
  Genetics and Genomics 6(2): 0005) is cited wherever its definitions,
  recommendations or methods are used; selscan's code was not copied (the
  user allows adapting selscan code only with proper attribution).

## 4. Next steps on 2026-11-03

Superseded by `dev_notes/handover.md`: items 2 (phased data in tidypopgen,
EvolEcolGroup/tidypopgen#228) and 3 (`standalone` merged into `main`) are
done.

1. **Review `dev_notes/decisions.md` with Andrea** (phased encoding, choice of selscan
   rules, API naming, missing data, output `group` column, unphased cores...).
2. **tidypopgen: phased data** (details in section 7). Import phased VCF
   into a gen_tibble with `code_phased`, write phased VCF, and make the
   functions that rewrite bytes (allele swapping in `rbind`) phase-aware.
   The benchmark's tidygensel runner has a stub (`read_phased_vcf_stub()` in
   `paper/benchmark/lib/phased_vcf.R`) to replace with this importer.
3. **Merge `standalone` into `main`** once Andrea has reviewed it (the
   checks above were all fine). Then either point gensel's submodule at
   tidygensel `main`, or keep `standalone` for gensel and merge `main` into
   it regularly. When the core changes, update gensel's pin
   (`git -C external/tidygensel checkout <commit>`, commit in gensel) and run
   its tests, which compare with tidygensel's results (regenerate the
   expected files with `tests/data/make_expected.R` if tidygensel's results
   change on purpose).
4. **Run the benchmark on the desktop**, not on the laptop (no large
   downloads or runs on the laptop). Follow `paper/benchmark/plan.md`
   (start with its sections 1, 7, 9 and 10):
   - tools timed side by side: tidygensel, selscan v2.1.1 (the version named
     in the selscan 2.1 paper's Data Availability statement; built from its
     git tag by `01b_build_tools.sh`; the build of v2.1 was tested, v2.1.1
     uses the same script but was not built yet), selscan v3.0.1 (release
     binary), rehh 3.2.3 (iHS, XP-EHH) and hapbin 1.3.0 (phased iHS,
     XP-EHH);
   - both total and scan-only times; allocated (anonymous) memory first,
     peak RSS alongside with a footnote (memory-mapped page cache);
     `--trunc-ok` in all timing runs; 48-hour cap as in the paper;
   - accuracy: reference selscan v3.0.1 on `--thap` input (its XP results
     from VCF input differ, see `dev_notes/decisions.md`), with and without
     `--trunc-ok`; cross-tool correlations including rehh and hapbin;
   - per-tool grids (`paper_grid.tsv`): about 16 node-days in total; the
     `PROFILE=ws` subset fits a 4-core workstation (see plan.md 7.4);
   - `make test-pipeline` (in `paper/benchmark/`) runs every runner on two
     tiny datasets made from selscan's example data (136 runs, all fine on
     the laptop): use it to check the installation before the real runs;
     `make PROFILE=ws all` and `make PROFILE=full all` run the real
     benchmark;
   - the tidygensel side waits for the phased VCF importer (item 2).
   Open questions for Andrea are in plan.md section 10 (e.g. rehh's VCF
   reader, hapbin's input prefiltering, rehh on cells where the paper
   reports > 48 h, an extra physical-map pass for cross-tool accuracy,
   whether to report selscan's bugs to its authors).
5. **Paper**: fill the TODOs in `paper/tidygensel_mbe.qmd` (co-authors,
   funding, Zenodo DOI, literature check for earlier PBWT-based EHH, the
   benchmark results, the experiment showing cost vs extent of EHH).
6. **gensel**: decided with the user: any `/` genotype (including
   homozygous `0/0`) means unphased data; output columns in tidygensel's
   order (`name`, `chromosome`, `position`, ...). Still open: handling of
   options that do not apply to a statistic (now errors; selscan ignores
   them), and continuous integration (GitHub Actions building with CMake and
   running CTest, with the submodule).

## 5. How to build and test

tidygensel:

```r
remotes::install_github("EvolEcolGroup/tidypopgen@dev")
devtools::test()   # ~2-3 minutes; all tests must pass
```

Rules for compiled code (from the user's global instructions, apply them):

- `pkgload::load_all()` / `devtools::load_all()` compile with `-O0`: never
  time or benchmark that build. To time: `pkgbuild::clean_dll(path)`, then
  `pkgbuild::compile_dll(path, debug = FALSE)`, then
  `pkgload::load_all(path, compile = FALSE)`; or install the package into
  its own library with `R CMD INSTALL`.
- Never `load_all()` a checkout that another process may be compiling.

selscan as a reference: the user allows running the selscan binaries (from
https://github.com/szpiech/selscan: `bin/linux/selscan` is v3.0.1;
`releases/selscan-linux-2.0.0.tar.gz` has v2.0.0) on test data. The
fixtures are rebuilt with `data-raw/selscan/prepare_inputs.R`,
`run_selscan.sh` and `make_fixtures.R`. Files that were in the laptop's
temporary scratch directory (selscan builds, benchmark data, outputs) are not
needed: everything is in the repositories or can be regenerated by their
scripts.

gensel:

```sh
git clone --recurse-submodules https://github.com/EvolEcolGroup/gensel.git
cmake -S gensel -B build && cmake --build build && ctest --test-dir build
```

## 7. What tidypopgen needs to read (and keep) phased data

Done in EvolEcolGroup/tidypopgen#228 (merged into tidypopgen `dev` on
2026-11-13): the specification it followed is kept here.

Encoding (decided, see `dev_notes/decisions.md` item 1): one byte per diploid
genotype, `0|0` = 0, `0|1` = 1, `1|1` = 2, missing = 3 (the value tidypopgen
already writes for missing diploid genotypes, `max_ploidy + 1`), `1|0` = 4;
`code256 = c(0, 1, 2, NA, 1, rep(NA, 251))`. Data are phased if and only if
the FBM's `code256` is identical to this vector. All tidypopgen functions
that decode genotypes through `code256` (allele frequencies, missingness,
PCA, `show_genotypes()`, etc.) then work unchanged on phased data, which
they see as ordinary dosages.

Changes to make (file names refer to tidypopgen's `speed_to_merge` branch):

1. **Move the phased definitions into tidypopgen** so that both packages
   share one source of truth: `code_phased`, `phased_bytes` (byte -> alleles
   of the two haplotypes), `is_phased()` and possibly `show_haplotypes()`
   and a matrix constructor (now `gen_tibble_phased()` in tidygensel,
   `R/phased.R`); tidygensel then imports them.
2. **VCF import, C++ parser** (`src/vcf_parser_fast.cpp`, function that fills
   `alt_counts` for each genotype; called from `R/vcf_to_fbm_cpp_fast.R`,
   which sets `code256` and `missing_value = max_ploidy + 1`):
   - for a diploid genotype `a|b` write the phased byte (`0|0` -> 0,
     `0|1` -> 1, `1|1` -> 2, `1|0` -> 4, any `.` -> 3); for `a/b` keep the
     current alternate allele count (0, 1, 2, missing 3);
   - add an argument, e.g. `phased = c("auto", TRUE, FALSE)` to
     `gen_tibble()` for VCF input: with `"auto"` the data are phased only if
     every diploid genotype uses `|` (decided for gensel and to be kept
     consistent: any `/`, including homozygous `0/0`, makes the data
     unphased); with `TRUE`, a `/` genotype is an error naming the site;
     with `FALSE`, phase is discarded (store dosages, as now);
   - phasing can be detected in the first pass that already scans the file
     (metadata, ploidy, biallelic flags) by looking for `/` in the genotype
     fields, so that the second pass knows which bytes to write; if a single
     pass is preferred, write phased bytes and convert to dosages (byte 4 ->
     1) if a `/` is met;
   - phased storage only for diploid data (haploid or mixed ploidy: keep
     dosages, or treat haploids separately later);
   - set `code256 <- code_phased` on the FBM when the data are phased.
3. **VCF import with vcfR** (`R/vcf_to_fbm_vcfR.R`, `parser = "vcfR"`): either
   implement the same logic on the `extract.gt()` strings, or stop with a
   clear message when phased output is requested.
4. **Writing VCF** (`gt_as_vcf()`, which builds genotype strings from
   `code256`): when `is_phased()`, write `0|0`, `0|1`, `1|1`, `1|0` and `.|.`
   from the bytes (decode with `phased_bytes`, not with the dosage code).
   `gt_as_plink()` already writes the unphased dosages correctly (the rounded
   code is 0, 1, 2, 3, 1), which is the right behaviour for BED (no phase).
5. **Allele swapping in `rbind()`** (`R/rbind_gen_tibble.R`): the merged FBM
   is filled by `gt_copy_fbm()` with `swap_lut[c(1, 3, 5, 7)] <- c(2, 0, 6, 4)`
   (bytes 0 <-> 2 and imputed 4 <-> 6). On phased data this is wrong: `1|0`
   (byte 4) would become 6 (NA) and `0|1` would not change. For phased data
   use a swap table with 0 <-> 2 and 1 <-> 4 (swapping the alleles of both
   haplotypes turns `0|1` into `1|0`). Also, the merged FBM takes the
   `code256` of `ref`, so phased and unphased inputs must not be mixed
   silently: either stop, or unphase the phased one first (rewrite byte 4 as
   1 and use the standard code), with a message.
6. **Other functions that rewrite bytes or assume the standard code** should
   refuse phased data or keep it: `gt_impute_simple()`/`gt_impute_xgboost()`
   already refuse any non-standard code (good: imputation would write bytes
   4-6); check `gt_pseudohaploid()` and any function that writes into an
   FBM. Subsetting, `gt_order_loci()`, `gt_update_backingfile()`,
   `gt_save()`/`gt_load()` copy bytes and `code256` and keep phased data
   intact (checked from tidygensel's tests).
7. **Tests**: round trip phased VCF -> gen_tibble -> phased VCF (bytes and
   strings identical), `phased = "auto"` on files with `/` and `|`, missing
   genotypes, multi-allelic and non-diploid sites, `rbind()` of two phased
   datasets with swapped alleles (haplotypes swapped correctly), mixing
   phased and unphased data, and that `loci_alt_freq()` etc. give the same
   results as on the unphased version of the same data.

Once this exists, tidygensel's `gen_tibble_phased()` becomes a thin wrapper
(or is dropped), and the benchmark's `read_phased_vcf_stub()` is replaced by
`tidypopgen::gen_tibble(vcf, phased = TRUE)`.

## 8. Working conventions agreed with the user

- One commit per fix or improvement, each bug fix with a test that fails
  before it; commit messages end with
  `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Reuse tidypopgen functions rather than reinventing them (e.g.
  `loci_alt_freq()`, `is_loci_table_ordered()`, `show_genotypes()`,
  `windows_stats_generic()`).
- selscan is the reference for results; v2.0 rules unless a v3 difference is
  a deliberate improvement (see `dev_notes/decisions.md`); acknowledge Rahman, Smith &
  Szpiech (2026) properly.
- The laptop is shared with other Claude instances: check `uptime` before
  timing anything, use `nice`, and do not download or run anything large
  there.
