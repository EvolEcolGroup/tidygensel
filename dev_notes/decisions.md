# tidygensel: decisions to review

Status as of the early morning of 2026-11-03. Each item says what I chose, why, and
what would need changing if you prefer something else. Items marked **[needs
you]** are the ones where I think your input matters most.

## 1. Encoding of phased genotypes **[needs you: confirm]**

Chosen: one byte per genotype in the usual `FBM.code256`:

| byte | genotype | `code256` (dosage) |
|------|----------|--------------------|
| 0    | `0|0`    | 0                  |
| 1    | `0|1`    | 1                  |
| 2    | `1|1`    | 2                  |
| 3    | missing  | NA                 |
| 4    | `1|0`    | 1                  |

`code_phased <- c(0, 1, 2, NA, 1, rep(NA, 251))`, exported, defined once in
`R/phased.R` (with `phased_bytes`, the byte -> allele table used by the C++
code, which never hard-codes bytes).

Why this rather than `0|0, NA, 1|1, 0|1, 1|0 -> 0..4` (your first proposal):

- tidypopgen writes missing genotypes as byte 3 (`max_ploidy + 1`; VCF parser,
  `gen_tibble.matrix`, filling in `rbind`). With NA = 1 and `0|1` = 3, any of
  those paths writing into a phased matrix silently turns missing into
  heterozygotes, and turns real `0|1` into missing when read with the unphased
  code. With this layout bytes 0-3 mean the same thing in phased and unphased
  data.
- Code that reads raw bytes without `code256` gets everything right except
  `1|0`.
- Phased data are still unambiguous: `code256[5] == 1` only for
  `code_phased` (`CODE_012` has NA there, `CODE_IMPUTE_PRED` 0,
  `CODE_DOSAGE` 0.0x). `is_phased()` tests `identical(code256, code_phased)`,
  so there is a single source of truth (no extra attribute that could get out
  of sync with the backing file).
- tidypopgen imputation refuses non-standard codes, so it can not overwrite
  byte 4 with an imputed value by mistake.
- Unphasing is trivial (replace byte 4 by 1 and use the standard code), and
  `gt_as_plink` already works (rounded code is 0,1,2,3,1).

Things tidypopgen will need when phased I/O is added:
- **allele flipping (e.g. in `rbind`) is not phase-aware**: swapping
  ref/alt must also swap bytes 1 and 4 (`0|1` <-> `1|0`), not only 0 and 2;
- `gt_as_vcf()` should write `|` genotypes when `is_phased()`;
- the VCF parser should set `code_phased` when all genotypes are phased.

For now tidygensel only provides `gen_tibble_phased()` (from a haplotype
matrix in memory, used by the tests and examples) and `show_haplotypes()`.

## 2. Which selscan is the reference **[needs you: confirm]**

**Update 7 December 2026: selscan v3.1.0 is the reference.** v3.1.0 (13
November 2026) fixed most of the differences listed below, and Andrea
decided (7 December 2026) to follow it on the three rules where it still
differed from tidygensel:

- **iHH12 stops on EHH12** (v3.1.0, its manual and Torres et al. 2018), no
  longer on the EHH of all haplotypes (v2.0 to v3.0.1; section 7). The cap
  from the previous core is still a bound: the groups at offset t from core
  q refine those at offset t - (q - q') from q', and EHH12 = (sum C(n,2) +
  n1 n2) / C(M,2) never increases under refinement: its numerator counts the
  pairs within groups after merging the two largest; if these lie in one
  coarser group, the result still refines the coarser grouping (at most
  P'), and if they lie in two coarser groups A and B, it refines the coarser
  grouping with A and B merged (at most P' + |A||B| <= P' + n1' n2'). EHH12
  never falls below 1 / C(M, 2), so with very small samples (C(M,2) <= 20,
  M <= 6 at the default cutoff) or cutoff = 0 every core reaches the end of
  the chromosome (as in v3.1.0).
- **XP statistics do not use the loci that are monomorphic in the pooled
  sample** (v3.1.0 drops them when loading). They split no haplotypes, but
  counted in XP-nSL's distance (and its 100-locus limit) and changed the
  gap scaling. Single-population scans with `keep_low_freq = TRUE` still use
  monomorphic loci, as v3.1.0 does (checked on the example data with 300
  loci made monomorphic).
- **Unphased nSL integrates the complementary curves until all individuals
  are distinct** (or the maximum extension), as v3.0.1 and v3.1.0 do; v2.0.0
  stopped them when both homozygous classes were all distinct. nSL has no
  cutoff, so no curve should stop another.
- **With `alt = TRUE`, iHS and nSL also stop once all haplotypes (unphased:
  all individuals, heterozygotes included) are distinct** (Andrea, 8
  December 2026), as v3.1.0 does (`totgc == numHaps` in `ihs.cpp`; XP and
  iHH12 have no such stop). Without `alt` this stop never acts first (EHH
  is then 0, below any cutoff); with `alt` EHH never falls below 1 / m, so
  for a class of fewer than 1 / cutoff members it is what ends the
  extension. Unphased `alt` on the example data with 300 monomorphic loci:
  iHS 3,175 / 3,175 and nSL 3,283 / 3,283 identical (were 0 / 2,016);
  phased `alt` unchanged (3,333 and 5,374 identical).

With these changes tidygensel reproduces v3.1.0 at every locus where EHH is
defined, for every statistic (example data, default parameters; also with
`--alt` for phased statistics, `--keep-low-freq`, gaps longer than the gap
scale and `--max-gap`, and XP from phased or unphased VCF input):
`data-raw/selscan/compare_versions.R`, `tests/testthat/test-selscan.R`.
The one remaining difference: the unphased cores with fewer than 2
homozygous individuals of a class (section 10; v3.1.0 scores 3,346 such iHS
cores of the example), where EHH is undefined.

The table and notes below are the comparison with v2.0.0 and v3.0.1 made
in November 2026, before these changes.

The algorithm is neither selscan's (see 3); "version" here only means the
rules: when integration stops, when a core is skipped, gap scaling. I
implemented the selscan **v2.0** rules, which match the published
definitions; selscan >= 2.1 (including v3.0.1) is a reimplementation checked
against v2.0 ("improving correlation with v2.0 outputs"). Validation on the
selscan example data (defaults; single population: 50 haplotypes, 8324 loci;
XP: 124 + 124 haplotypes, 12920 loci; unphased = the same haplotypes paired
into diploid genotypes; values compared to the 6 digits printed by selscan;
fixtures in `tests/testthat/fixtures/selscan.rds`, built by the scripts in
`data-raw/selscan/`):

| statistic | vs selscan v2.0.0 binary | vs selscan v3.0.1 binary |
|-----------|--------------------------|--------------------------|
| iHS phased | 4726/4782 identical (56 exact ties, see below) | **4782/4782 identical** |
| nSL phased | **5374/5374 identical** | 430/5374 identical (cor 0.997), same loci |
| XP-EHH phased | **12737/12737 identical** (v2 also scores 35 pooled-monomorphic cores) | **12737/12737 identical, same loci** |
| XP-nSL phased | **12737/12737 identical** (+35 as above) | **12737/12737 identical, same loci** |
| iHS unphased | not comparable (bug in v2.0.0, see below) | 2200/5372 identical (cor 0.88) (*) |
| nSL unphased | **3446/3446 identical** (v2 skips 2000 more cores, see below) (*) | 3224/5409 identical (cor 0.97) (*) |
| XP-EHH unphased | **12831/12831 identical** (+35) | 1833/5051 identical; v3 skips most cores |
| XP-nSL unphased | **12831/12831 identical** (+35) | 1365/5051 identical; v3 skips most cores |

(*) Before the `too_few` rule (section 10). Since then tidygensel scores
2200 unphased iHS and 2181 unphased nSL cores of this example, instead of
5546 and 5445: v2 scores 1309 (iHS) and 1265 (nSL) more, all with a single
individual homozygous for one of the alleles, and v3 3172 and 3248 more,
with none or one; the values are the same as before where both score
(`test-selscan.R`).

So tidygensel reproduces selscan exactly wherever selscan's two versions do
not contradict each other or have a bug. The differences are:

- **iHS vs v2.0.0**: the 56 loci are exact ties between EHH and the cutoff
  (allele count 40 or 41 out of 50, where EHH can be exactly 0.05). v2 sums
  floating point quotients and lands just above 0.05, integrating one more
  step; v3 and tidygensel compute EHH as an exact ratio of integer pair
  counts. Not worth emulating.
- **nSL vs v3.0.1**: v3 stops integrating each allele of *phased* nSL when its
  EHH falls below `--cutoff` (0.05), although nSL has no cutoff (v2 sets it to
  0, and v3's own *unphased* nSL explicitly exempts nSL from this rule). I
  believe this is a bug in v3; tidygensel follows v2.

Other differences between v2 and v3 that I found in the source, and what
tidygensel does:

- v3 never applies `--max-gap` to phased iHS/nSL (it does for unphased, XP
  and iHH12): tidygensel applies it everywhere (v2).
- v3 iHS with `--alt` normalises by C(n,2)+n instead of n^2 (its XP-EHH uses
  n^2): tidygensel uses the sum of squared frequencies (v2, documented
  definition). `ehh_decay(alt = TRUE)` uses it too, so it differs from
  `--ehh --alt` of v2.1.0 and v3.0.1, which also normalise by C(n,2)+n:
  each group of g identical haplotypes counts C(g,2)+g (a single haplotype
  0). This formula reproduces the output of both versions around Locus2000
  of the single-population example (271 and 362 loci, to the printed
  digits). There, the EHH of all haplotypes at the focal locus is 0.7592 in
  tidygensel and 0.7639 in selscan, and the values differ by up to 0.06
  further away (v2.1.0). With `alt = FALSE`, `ehh_decay()` gives v2.1.0's
  `--ehh` values.
- v3 checks for the chromosome edge before checking the cutoff, so a core
  whose EHH decays exactly at the last locus is dropped: tidygensel follows
  v2.
- **MAF ties**: v2 removed loci with MAF <= maf before building haplotypes
  (but skipped only cores with MAF < maf); v3 and the manual remove MAF <
  maf. tidygensel follows v3 (keeps MAF >= maf, computed from allele
  counts). This only matters when the sample size makes MAF exactly equal
  to maf (e.g. 50 of 1000 haplotypes).
- v3 skips phased cores with minor allele count 1 (v2 computes them; with the
  default `maf = 0.05` this only matters with at most 20 haplotypes):
  tidygensel followed v2, and now skips them too (`too_few`, section 10),
  unless `alt = TRUE`.
- XP-EHH/XP-nSL: both versions use all loci to build haplotypes (no MAF
  filter); v2 also reports pooled-monomorphic loci as cores, v3 does not.
  tidygensel follows v3. Note that monomorphic loci are *not* neutral for
  the integral (EHH is constant across them, which changes the trapezoids),
  so they must stay in the haplotypes: my first implementation removed them
  and differed at ~10% of loci.
- **Unphased iHS in v2.0.0** integrates the "not derived"/"not ancestral"
  curves with distance 1 per locus instead of the genetic distance (fixed in
  the v2.0.3 source). tidygensel follows v2.0.3.
- **Unphased cores without one homozygous class**: v2 skips them (a
  monomorphic check in the upstream loop that lacks the `!unphased` guard of
  the downstream loop: it looks accidental); v3 computes them, and so did
  tidygensel (the score is then driven by the other homozygote). With small
  samples this is many cores (2000 of 5445 in the example). **Decided**
  (section 10): tidygensel now requires at least 2 individuals in each
  homozygous class (1 with `alt`), and skips the others as `too_few`.
- **XP statistics from VCF input in v3.0.1** (found while testing the
  benchmark): with `--vcf`/`--vcf-ref`, v3.0.1 drops loci whose pooled allele
  count is exactly half (logging "duplicate positions", although there are
  none), and about 21% of the remaining phased XP-EHH values (29% for XP-nSL)
  change. With `.hap` or `--thap` input, v3.0.1 agrees exactly with v2.0 and
  with tidygensel. The accuracy reference in the benchmark is therefore v3.0.1
  on `--thap` input (VCF results reported alongside). This is probably also
  what reduced the loci of the unphased XP comparison below. Worth reporting
  to the selscan authors. **[needs you]**
- **Unphased in v3** differs from v2 in several ways (it drops cores "with no
  variation" within a population, 41 loci as "duplicate positions" that are
  not duplicated, and its iHS/nSL values differ from v2.0.3's rules); I have
  not tried to reproduce it. The unphased statistics follow Szpiech (2024)
  as implemented in v2.0.x.

If you would rather match v3 exactly, a `selscan = c("v2", "v3")` switch
for the non-bug differences (edge order, MAC = 1, nSL cutoff) would be small.

**What the selscan 3 paper says** (Rahman, Smith & Szpiech 2026, HPGG
6(2):0005, the PDF you put in `data-raw/`; I have not committed it):

- nSL is iHS with distance `g(x_i, x_j) = |j - i|`, with no mention of a
  cutoff: this supports treating v3's cutoff on phased nSL as a bug.
- Unphased cEHH/ciHH are integrated over the genetic distance (Eqs. 7-8):
  this confirms that v2.0.0's unit distance for unphased iHS was a bug.
- EHH, EHH_c, cEHH, iHH, XP definitions (Eqs. 1-12) match what tidygensel
  computes. iHH12 (Eq. 13) is phased only, and so is `loci_ihh12()` (see
  section 7 for where its integration stops).
- `norm`: frequency bins for iHS/nSL, genome-wide for XP and iHH12 (as
  implemented); normalising against neutral simulations (`--log`,
  `--log-input`) is recommended: not yet implemented (would be a `reference`
  argument to `standardise_by_freq()`).
- XP standardisation follows the paper's definition (Eq. 15: mean and
  standard deviation of the raw scores "across the genome"), over all loci
  with a score. selscan's `norm --xpehh`/`--xpnsl` (v1.3 to v3.0.1) does not:
  it reuses its frequency bins with a single bin and the test
  `freq1 < 1.0`, so that the loci where population A carries only the
  derived allele (`freq1 == 1`) are left out of the mean and variance, and
  are printed with the normalised value of the previous locus (the variable
  is not updated). tidygensel includes them, as the paper defines (Andrea's
  decision, 4 November 2026). On selscan's example data (example2, 12,772
  loci, 44 with `freq1 == 1`) this changes the standardised values by up to
  0.0077, and 2 loci cross |z| = 2. iHH12 is not affected: its cores are
  polymorphic, so their frequency is below 1.
- Window outliers (`--bp-win`) are implemented as `windows_extreme_scores()`;
  I fixed three quirks of selscan's version (last window dropped,
  off-by-one in the bins, all-zero bins flagged as top 1%), documented in
  the function. Gene-based analyses (BED/GTF, max score per gene corrected for
  gene length) are not implemented.
- Nothing in the paper discusses `--max-gap` for phased iHS, the `--alt`
  normaliser, edge-before-cutoff, MAC = 1 or the unphased XP filters, so I
  kept v2's behaviour for these (I believe the v3 behaviours are side
  effects of the rewrite).

## 3. Algorithm and data structure

selscan extends haplotypes outward from each core (O(n_hap x L) per core,
where L is the number of loci until EHH decays). tidygensel sweeps each
chromosome once in each direction with a positional Burrows-Wheeler
transform (PBWT): the haplotypes are kept sorted by the sequence read
backwards from the current locus, with the divergence array (how far each
haplotype matches its predecessor). At a core, the match length of any pair
is the minimum divergence between them in the sorted order, so a monotone
stack gives, in O(n_hap), how many pairs stop matching at each distance; EHH
is a step function with < n_hap steps, and its trapezoid integral with all of
selscan's rules (cutoff freezing, gaps, max extension, edge) is computed from
the steps and cumulative scaled distances. Cost (sections 2.6 and 2.7 of
`dev_notes/implementation.md`): O(n_hap) per locus per direction (decoding and
PBWT update); per core, O(n_hap) to select the edges up to where EHH decays
(a cap guessed from the previous core, enlarged if too small; the later
edges never change the result), then the stack and the steps over those
edges only (the steps are read from a bitset of about L / 64 words); iHH12
adds O(n_hap + L) per scored core to build its groups. None of this grows
as n_hap x L.

Data: no new representation is needed. The sweep reads the `FBM.code256`
columns directly (memory-mapped), decoding each byte through look up tables
built from `phased_bytes` (phased) or `code256` (unphased). Memory per
sweep is O(n_hap) (PBWT state, decoded locus, edges and stack) plus
O(n_loci) for the geometry of the chromosome (cumulative distances, 20
bytes per locus, shared by the chunks of the sweep) and, at most, for the
event accumulators (sized by the largest offset used), plus the outputs;
the genotypes are never copied. Tasks (population x chromosome x direction)
run in parallel with OpenMP (`n_cores`).

Unphased statistics (selscan 2.0) use the same machinery with 3 alleles
(multilocus genotypes).

Correctness: a slow, independent R implementation of selscan v2.0's rules
(`tests/testthat/helper-reference.R`) agrees to 1e-10 on simulated data, for
phased and unphased iHS/nSL and XP-EHH/XP-nSL, over a grid of parameters
(cutoff, maf, keep_low_freq, trunc_ok, alt, gap_scale, max_gap,
max_extend), multiple chromosomes and groups. iHH12 is compared in the same
way with its own reference (`helper-reference-ihh12.R`), over a smaller
grid, and (since 4 November 2026) on 10 random small datasets with 6 random
sets of parameters each, besides the random comparison of the other
statistics (section 6). Tests added on that date also reach the paths of
the kernel that no test executed before: the comparison sort of the iHH12
steps, block sizes spanning several 64-bit words, missing genotypes in
every kind of sweep and in the pre-pass of chunked sweeps, and the `hets`
status.

## 4. API

- `loci_ihs()`, `loci_nsl()`: per locus, computed separately for each group
  if the gen_tibble is grouped (long tibble with a `group` column).
- `loci_xpehh()`, `loci_xpnsl()`: grouped gen_tibble, `pop_a` vs `pop_b`
  (defaults to the two groups if there are exactly two).
- All return one row per locus of the gen_tibble (in `show_loci()` order), with
  NA for loci without a score and a `status` column giving the reason
  (a factor: `not_core`, `ok`, `edge`, `gap`, `hets`, `too_few`,
  `zero_ihh`; section 11), plus unstandardised and
  standardised scores. Standardisation (`standardise_by_freq()`) follows
  selscan's `norm` (100 frequency bins, sample variance, bins with < 20 loci
  give NA; genome-wide for XP) and is done across all chromosomes in the
  input.
- Naming: I used tidypopgen's `loci_` prefix since results are per locus,
  even though they return tibbles rather than vectors. Alternatives:
  `gt_ihs()` etc. **[needs you: naming]**
- The alternate allele is treated as derived (selscan's "1"). There is no
  polarisation step: users with ancestral states should flip alleles first.
- Unphased output columns are named explicitly (`ihh2`, `ihh0`, `ihh_not2`,
  `ihh_not0`, `lr2`, `lr0`) instead of selscan's reuse of `ihh1`/`ihh0` for
  log ratios.
- `map = "physical"` replaces selscan's `--pmap`. With `map = "genetic"`
  (default) an all-zero `genetic_dist` is an error rather than a silent
  switch to physical distances.

## 5. Missing data

EHH statistics need complete data (selscan refuses missing genotypes). If any
retained locus has a missing genotype in the population analysed,
tidygensel stops with a message suggesting
`select_loci_if(loci_missingness(genotypes) == 0)` or imputation. Options for
later: drop such loci automatically (per population), or treat missing as a
mismatch. **[needs you]**

## 6. Code review (night of 2-3 November)

Two review agents (C++ kernel, R layer) and I fixed the following, each in
its own commit with a test that failed before the fix:

- kernel: non-integer or huge `max_extend` for nSL/XP-nSL (now rounded up;
  values beyond the number of loci mean no limit); first step with
  `max_extend <= 0` on a chromosome spanning 0 bp; `cutoff = 1` (now all
  integrals 0, as in selscan); empty samples (null pointer write); a
  randomised comparison with the reference (30 random small datasets, each
  with 3 random sets of parameters, for phased and unphased iHS, nSL,
  XP-EHH and XP-nSL; not iHH12) was added;
- R: `standardise_by_freq()` on small or constant bins (NaN warning, wrong
  values); `n_cores` and `n_bins` must be whole numbers (`n_cores = 1e10`
  aborted R); empty groups (`group_by(.drop = FALSE)`): XP scans error,
  single-population scans report `not_core`, `ehh_decay()` gives NA;
  `ehh_decay()` requires complete data only at the loci it uses, validates
  the focal locus, and keeps the `group` column for an NA group key;
  `show_haplotypes()` with an empty selection; allele counts with a single
  locus (from my tidypopgen refactor, found by the randomised test);
  chromosomes without a genetic map (silently zero integrals) are now an
  error; `maf = 0.5` is refused (it silently dropped every locus);
  `gen_tibble_phased()` refuses `ploidy`; `standardise_by_freq()` checks
  that frequencies are in [0, 1].

Behaviours decided in the process (tell me if you disagree):

- duplicated positions are refused (via
  `tidypopgen::is_loci_table_ordered()`; selscan v3 also drops them);
- unphased XP cores must have more than one genotype in the pooled sample
  (a locus where everyone is heterozygous is not a core);
- the output `group` column is always character and named `group` (it could
  keep the name and type of the grouping variable) **[needs you]**;
- `cutoff = 1` and non-integer `max_extend` are accepted (with selscan's
  meaning) rather than refused.

Known issues not fixed (internal, unreachable from the exported functions,
or minor): `show_haplotypes()` with character
indices gives NA row names; `standardise_by_freq()` with a huge `n_bins`
allocates a few doubles per bin (above `.Machine$integer.max` it is
refused); `ehh_decay()` reports EHH 0 (not 1) at the
focal locus for a category with a single haplotype (since section 10, NA,
"undefined", would be more consistent; not changed); distinct double group
keys could collide when converted to character.

## 7. iHH12 and the selscan manual

- iHH12 now stops when EHH12 decays below the cutoff, as the manual says
  and as selscan v3.1.0 does (section 2, update of 7 December 2026). v2.0
  to v3.0.1 stopped on EHH1 (the homozygosity of all haplotypes), and
  v3.0.1 applied the gap scale twice to iHH12; v2.0.0 reports only the
  upstream half (reset bug, fixed in v2.0.3).
- The manual says XP-nSL has no cutoff, but both versions' code applies the
  pooled EHH cutoff (tidygensel follows the code, and matches both).
- The manual says nSL stops after 200 loci; the default `--max-extend-nsl`
  is 100 (tidygensel uses 100).

## 8. Not done yet / ideas

- Standardisation against a reference (neutral simulations), as
  `norm --log-input`.
- Gene-based summaries from a BED file.
- Haploid data (each individual is one haplotype, e.g. selscan `.hap` files
  with an odd number of haplotypes): tidypopgen ploidy 1 could be accepted
  as phased by definition.
- Missing data (see 5).
- Plotting helpers (`autoplot()` methods for scan results and EHH decay).
- Phased VCF input/output and phase-aware allele flipping in tidypopgen (see
  1).

## 9. The C++ kernel is shared with gensel

The kernel is now split into `src/ehh_core.{h,cpp}` (pure C++17: standard
library and OpenMP only) and `src/ehh_scan.cpp` (a thin Rcpp wrapper with
the same R-callable function as before). The standalone command line
program `gensel`, which reads VCF files directly, includes tidygensel as a
git submodule and compiles `ehh_core.cpp` unchanged, so the two programs
compute the integrals with exactly the same code (`ehh_core.h` is its
interface: see `src/README.md` and section 3 of `dev_notes/implementation.md`).

With this split, the outputs of the R package were unchanged
(bit-identical on the benchmark datasets), and so was its speed overall
(total kernel time over all statistics, 1 and 4 threads, -1.6%; same
instruction counts within 1.6%; XP-EHH about 3% slower and XP-nSL about 7%
faster, from GCC inlining a helper of the XP sweep now that it has
internal linkage). On the development laptop the speed of the kernel
turned out to depend on code alignment (up to 8% on iHS, in either
direction, after unrelated edits): see section 3.1 of
`dev_notes/implementation.md` before comparing builds.

What the two programs do around the kernel was at first written twice, in
R and in gensel's C++, and kept in agreement by hand: which loci are
retained and which are cores, the parameters fixed per statistic, the
scores, the statuses and the standardisation. Andrea chose to move it into
a second shared file, `src/ehh_results.{h,cpp}` (pure C++17, no R), which
gensel compiles next to the kernel: `ehh::scan_params()`,
`ehh::locus_role()`, `ehh::LocusStatus` and `ehh::combine_status()`,
`ehh::locus_result()` and `ehh::standardise_by_freq()` (section 3 of
`dev_notes/implementation.md`). The R package calls them through thin Rcpp
wrappers (`src/ehh_results_rcpp.cpp`) and keeps only what is R's own (the
argument checks and messages, tidypopgen, groups and tibbles). Its outputs
are `identical()` to those of the R code it replaced (every scan, phased
and unphased, grouped or not, with several parameter sets), and so are
those of `standardise_by_freq()` on arbitrary input, since the C++ repeats
the R arithmetic (sums in input order, two-pass variance, no fused
multiply-add). The only change in the bytes is the sign of an NA: the
unphased iHS and nSL score of an unscored locus was `-NA` (from `-lr0`)
and is now `NA`, which `identical()` and every R function treat alike.
The status codes of the kernel are tied to the locus statuses by
`static_assert`s, and R takes the labels from C++, so a new status of the
kernel is added in one place. The R side also got lighter: the results of
the tasks are read in C++ without assembling matrices of all the loci, so
on 300,000 loci with 20 groups the R heap peak fell slightly (585 to 566
MB for phased iHS) and the peak RSS by 13-21% (e.g. 1096 to 870 MB), and
the scans were 18-40% faster; with a single group the R heap peak about
halved. The kernel itself is unchanged (same instructions), but the new
code moved it within the shared library: on the development laptop
unphased iHS then takes about 3% more cycles, an effect of code alignment
(section 3.1 of `dev_notes/implementation.md`), within the noise for the other
statistics.

Three of the known issues of section 6 were fixed in the process, since the
kernel is now called by a program without R's safety net: the tasks are
validated (lengths, row and column indices, `pop`), the error flag of a task
is an atomic (both sweeps and all the chunks of a sweep may set it), and
exceptions raised inside the OpenMP region (e.g. `std::bad_alloc`) are
caught there and rethrown afterwards instead of terminating the program.

## 10. Cores with too few haplotypes (`too_few`)

**Decision** (Andrea, 4 November 2026): skip every iHS and nSL core where a
class of haplotypes used by the statistic has fewer than 2 members (fewer
than 1 with `alt = TRUE`), with a new status, `too_few`.

**Why.** EHH is the fraction of the pairs of haplotypes of a class that are
identical (Rahman, Smith & Szpiech 2026, Eq. 1 for the whole sample, Eq. 3
for the haplotypes carrying core allele `c`):

    EHH_c(x_i) = sum over h in H_c(x_i) of C(n_h, 2) / C(n_c, 2),

which is undefined when `C(n_c, 2) = 0`, i.e. `n_c < 2`. Unphased iHS and
nSL (Eq. 9) need both homozygous classes, through `iHS2 = log(iHH2 /
ciHH2)` and `iHS0 = log(iHH0 / ciHH0)`. selscan still scores such cores,
because it sets EHH to 1 at the core: a class with a single haplotype then
gets an integral of half the first interval, and its score means nothing.
With `alt = TRUE`, homozygosity is the sum of squared frequencies, which is
defined (equal to 1) for a single haplotype, so the threshold is 1.

**The rule** (`ST_TOO_FEW = 5` in `src/ehh_core.h`, label `too_few`, code 5;
`zero_ihh` becomes code 6; `dev_notes/implementation.md`, section 2.4):

- phased iHS and nSL: fewer than 2 haplotypes carry the derived, or the
  ancestral, allele (a singleton; never with `alt`, since a core carries
  both alleles);
- unphased iHS and nSL: fewer than 2 individuals are homozygous for the
  derived, or for the ancestral, allele, including all-heterozygous cores
  (the complements used by ciHH then have enough members too). The rule of
  `hets` comes first, so an all-heterozygous core is `hets` when `maf > 0`,
  and `too_few` when `maf = 0`, with or without `alt` (it used to be scored);
- XP-EHH and XP-nSL: if a population has fewer than 2 haplotypes (unphased
  data from a single individual), every core. These cores used to be
  `zero_ihh` (the EHH of a single "haplotype" was 0), or scored with `alt`;
  tidygensel gives no other message (only empty groups are an error);
- iHH12 uses all the haplotypes of the sample: not affected;
- cores without both alleles keep status `not_core`, as before.

**Difference from selscan.** v2.0 scores all these cores, except the
unphased cores without any homozygous individual of an allele (an
apparently accidental check, section 2); v3.0.1 scores the unphased ones,
and skips the phased cores with minor allele count 1 (section 2). On
selscan's example data (default parameters), phased results are unchanged,
and 3360 of the 5574 unphased iHS and nSL cores are now `too_few`.

**How many cores change.** Cores that were `ok` and are now `too_few`, in
population `a` of the benchmark datasets (tiny: 50 individuals, 30,000
loci; M: 250 individuals, 30,000 loci), out of the cores scored before;
nothing else changes, except the standardised scores of the bins that lost
loci (and a few cores that were `edge`, now `too_few`):

| dataset | statistic | maf 0.05 phased | maf 0.05 unphased | maf 0 phased | maf 0 unphased |
|---------|-----------|-----------------|-------------------|--------------|----------------|
| tiny | iHS | 0 of 11277 | 5943 of 11605 (51%) | 3308 of 18919 (17%) | 13574 of 19241 (71%) |
| tiny | nSL | 0 of 11283 | 5832 of 11427 (51%) | 3288 of 19075 (17%) | 13465 of 19102 (70%) |
| M | iHS | 0 of 10981 | 2103 of 11243 (19%) | 3065 of 23472 (13%) | 14689 of 23969 (61%) |
| M | nSL | 0 of 10978 | 2045 of 10988 (19%) | 3054 of 23799 (13%) | 14570 of 23799 (61%) |

So the rule matters little for phased data at the default `maf` (a
singleton is a core only with at most 20 haplotypes), but a lot for
unphased data from small samples, where a locus with a minor allele
frequency of 0.1 has on average `n * 0.01` homozygotes for it.

**Checks.** The kernel's outputs were compared with those of the previous
kernel (659aed4) with `benchmarks/kernel/` on 34 captured scans of tiny and
M (default parameters, `maf = 0`, `alt`, `keep_low_freq`, groups, at 1
thread and chunked at 3 and 4 threads): every difference is at a core that
is now `ST_TOO_FEW` in both directions (with NaN values), and was `ok` or
`edge` before. The differential fuzzer gave the same on 440,000 random
cases (20,000 under AddressSanitizer and UndefinedBehaviorSanitizer):
51,206 cases differ, only at such cores (or, in a task stopped by a missing
genotype, in the one direction that was swept), and none otherwise. The R
reference implementation (`helper-reference.R`) applies the same rule, so
the reference comparisons hold, and `test-too_few.R` checks each case.

## 11. The `status` column is a factor

**Decision** (Andrea, 4 November 2026): the `status` column of every scan
(`loci_ihs()`, `loci_nsl()`, `loci_xpehh()`, `loci_xpnsl()`,
`loci_ihh12()`) is a factor, whose levels are the labels of the locus
statuses of the shared C++ code (`ehh::locus_status_label()`), in code
order, for every statistic: `not_core`, `ok`, `edge`, `gap`, `hets`,
`too_few`, `zero_ihh`. Its integer codes are those of `ehh::LocusStatus`
(as in gensel's output) plus 1; `ehh_results_cpp()` builds it directly, so
the labels are written only in C++. Comparisons such as `status == "ok"`,
`%in%`, `dplyr::filter()` and `dplyr::count()` work as before;
`table(status)` now lists the statuses that do not occur too. Groups are
bound with the same levels; binding with an older result, whose status
is character, gives a character column with `dplyr::bind_rows()` (and
adds the labels to the levels with `rbind()`). `ehh_decay()`, `windows_extreme_scores()` and
`standardise_by_freq()` do not use the status.

It saves 4 bytes per row of the output (a pointer to a string becomes an
integer). On 300,000 loci with 20 groups: phased iHS, result 428 to 405 MB
(75 to 71 B per row), R heap peak 566 to 556 MB, peak RSS 870 to 775 MB;
unphased iHS, 611 to 588 MB, 889 to 877 MB and 1292 to 1113 MB; iHH12,
337 to 314 MB, 465 to 466 MB and 833 to 775 MB. With a single group, the
result is 120 to 116 B per row; the times did not change.
