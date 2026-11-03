# tidygensel: implementation notes

This document explains how tidygensel computes its statistics: how it reads
genotypes from the tidypopgen backing file, and the algorithms used by the
C++ kernel (`src/ehh_core.cpp`, called through the thin Rcpp wrapper
`src/ehh_scan.cpp`; see section 3 for the layout of the C++ code and how the
standalone program gensel compiles the same kernel). The definitions of the
statistics, and the places where they differ from selscan, are in
`DECISIONS.md` and in the help pages; here we focus on how they are
computed.

## 1. Data: the tidypopgen backing file

### 1.1 What a gen_tibble contains

A `gen_tibble` is a tibble with one row per individual. Its `genotypes`
column is a `vctrs_bigSNP` vector whose data are the **row indices of the
individuals in a file backed matrix** (FBM), and whose attributes hold the
matrix and the loci:

- `attr(x$genotypes, "fbm")`: a `bigstatsr::FBM.code256`, a matrix of bytes
  stored column-major in a `.bk` file and memory-mapped (one column per
  locus, one row per individual of the *original* data; `fbm$code256` is the
  vector of 256 values translating each byte into a dosage);
- `attr(x$genotypes, "loci")`: the loci table, whose `big_index` column is
  the column of each locus in the FBM.

Subsetting a `gen_tibble` (filtering individuals, selecting or reordering
loci) never rewrites the FBM: it changes the row indices in the vector and
the rows of the loci table. tidygensel therefore always works through these
indices:

- individuals of a group: `vctrs::vec_data(x$genotypes)[dplyr::group_rows(x)[[k]]]`
  (`.group_rows()` in `R/utils.R`);
- loci, in the order of `show_loci(x)`: FBM columns `show_loci(x)$big_index`.

All outputs have one row per locus of `show_loci(x)` (and per group), so
they line up with the loci table whatever the subsetting.

### 1.2 Phased genotypes

Phased genotypes use the same matrix with one byte per diploid genotype:
`0|0` = 0, `0|1` = 1, `1|1` = 2, missing = 3 and `1|0` = 4. Bytes 0 to 3
mean the same as in unphased data (3 is the missing value written by
tidypopgen), and `code256 = code_phased = c(0, 1, 2, NA, 1, NA, ...)`
translates bytes into dosages, so that tidypopgen functions see phased data
as ordinary genotypes. A `gen_tibble` is phased if and only if its `code256`
is identical to `code_phased` (`is_phased()`): the code travels with the FBM
(it is saved in its `.rds`), so it survives subsetting, `gt_save()` and
`gt_load()`. The table `phased_bytes` gives, for each of the 256 bytes, the
alleles of the first and second haplotype; it is defined once in
`R/phased.R` and passed to the C++ code, which never hard-codes bytes.

### 1.3 What is computed in R, with tidypopgen

Before calling the kernel, the R wrappers (`R/scan_single.R`,
`R/scan_xp.R`, `R/scan_ihh12.R`, helpers in `R/utils.R`):

1. check the input: a diploid `gen_tibble`, loci sorted within contiguous
   chromosomes without duplicated positions and, when a genetic map is used,
   non-decreasing genetic positions
   (`tidypopgen::is_loci_table_ordered(error_on_false = TRUE)`), and a
   genetic map on every chromosome;
2. count alternate and valid alleles at every locus for every group with
   `tidypopgen::loci_alt_freq(as_counts = TRUE)` (one pass over the FBM,
   multithreaded in tidypopgen), giving allele frequencies and the number
   of missing genotypes;
3. choose, for each group, the **retained loci** (used to build haplotypes:
   minor allele frequency above `maf`, unless `keep_low_freq = TRUE`; all
   loci for XP statistics) and the **core loci** (where a score is computed:
   minor allele frequency at least `maf` and polymorphic; for XP, loci that
   segregate in the pooled sample), and stop if a retained locus has a
   missing genotype;
4. build one **task** per group (or pair of groups) and chromosome: the FBM
   rows of the individuals, the FBM columns, physical and genetic positions
   of the retained loci, and which of them are cores;
5. call the kernel, then assemble the per-direction results into scores and
   statuses, and standardise them (`standardise_by_freq()`).

`ehh_decay()` (a single focal locus) is computed in R from
`show_haplotypes()` or `tidypopgen::show_genotypes()`, and
`windows_extreme_scores()` uses `tidypopgen::windows_stats_generic()`.

### 1.4 How the kernel reads the FBM

The wrapper receives the FBM as an R environment and gets the address of the
memory-mapped file from it (`XPtr<FBM> xpBM = BM["address"]`; `FBM` is the
read-only memory map class of bigstatsr), which it passes to the kernel as an
`ehh::GenotypeMatrix` (a pointer, a number of rows and a number of columns).
The byte of individual (FBM row)
`i` at locus (FBM column) `j` is at `base + nrow_fbm * j + i`, so a locus is a
contiguous block of bytes and a sweep over loci reads the file column by
column, in order (forwards or backwards). Only the rows of the individuals of
the task are read, and each byte is decoded through look-up tables
(`ehh::ByteCode`) built once from `phased_bytes` (two alleles per byte) or
from `code256` (one dosage per byte, for unphased statistics). No genotype
matrix is ever copied into memory: a sweep holds O(number of haplotypes)
state.

Missing genotypes (bytes decoding to NA) stop the computation with an error;
the R wrappers check for them first with the counts from
`loci_alt_freq()`.

## 2. The algorithm

### 2.1 What has to be computed

For a core locus `c` and a set of haplotypes (those carrying one allele at
the core for iHS, all haplotypes of a population for XP-EHH), EHH at offset
`t` (the core plus the next `t` retained loci in one direction) is the
fraction of pairs of haplotypes that are identical over those `t + 1` loci:

    EHH(t) = P(t) / C(m, 2),

where `P(t)` is the number of such pairs and `m` the number of haplotypes
(with `alt = TRUE`, `(m + 2 P(t)) / m^2`, the sum of squared haplotype
frequencies). iHH is the trapezoid integral of EHH over the distances between
consecutive loci, with selscan's rules for stopping (section 2.5).

selscan extends the haplotypes outwards from each core, one locus at a time,
recomputing the haplotype groups: the cost of a core grows with `m` and with
the number of loci `L` that EHH needs to decay. tidygensel instead obtains,
for every pair of haplotypes, the length of their shared haplotype from a
positional Burrows-Wheeler transform, so that the whole curve `P(t)` of a
core is known at once.

### 2.2 The positional Burrows-Wheeler transform (PBWT)

Each chromosome is swept twice, once in each direction (forwards for the
extension towards lower positions, "downstream", and backwards for the
extension towards higher positions). During a sweep, after processing locus
`k`, the haplotypes are kept sorted by their sequence read backwards from
`k` (`x[k], x[k-1], ...`; Durbin 2014): the order `a` (a permutation of the
haplotypes) and the divergence array `d`, where `d[i]` is the first step of
the match between haplotypes `a[i-1]` and `a[i]` (they are identical from
step `d[i]` to `k`).

Adding locus `k` is a stable partition of the current order by the allele at
`k` (Durbin's algorithm 2), which also updates the divergences in the same
pass: O(number of haplotypes) per locus (`Pbwt::update()`; with two alleles
the partition is written without branches on the allele). With unphased data, the "alleles"
are genotypes (0, 1, 2) and the partition has three buckets (selscan 2.0
treats each individual's multilocus genotype as a haplotype).

At a core (step `q`), the match length of adjacent haplotypes, counted in
loci beyond the core, is `len[i] = q - d[i]`; `len[i] = -1` when they carry
different alleles at the core. Because the haplotypes are sorted, the match
length of any two haplotypes is the **minimum** of the adjacent match lengths
between them in the order (the longest common prefix of two sorted strings
is the minimum of the adjacent longest common prefixes). Haplotypes carrying
each allele at the core are contiguous in the order (the core allele is the
first character of the sort key).

### 2.3 From adjacent match lengths to the EHH curve

A pair of haplotypes is identical over the core and the next `t` loci if its
match length is at least `t`. With the haplotypes of a set at positions
`0..m-1` of the order, and `len[1..m-1]` the adjacent match lengths, each
pair `(i, j)` (`i < j`) is attributed to the edge holding the (rightmost)
minimum of `len[i+1..j]`. Edge `k` is the minimum for the pairs whose left
end is after the previous edge with a strictly smaller length (`p`) and whose
right end is before the next edge with a smaller or equal length (`q`):

    w[k] = (k - p) (q - k)

pairs, all with match length `len[k]`. The nearest smaller edges on both
sides are found in a single pass of a monotone stack, O(m) (`edge_events()`:
when edge `j` is popped by edge `k`, `k` is its right bound and the edge
below it in the stack its left bound); the weights sum to C(m, 2). The `w[k]` pairs stop matching at offset `len[k] + 1`, so

    P(t) = P(0) - sum of w[k] over edges with len[k] + 1 <= t,

a non-increasing step function with at most `m - 1` steps. The events
(offset `len[k] + 1`, weight `w[k]`) are accumulated without sorting
(`EventAccumulator`): the weights are summed as 64-bit integers in a dense
array indexed by offset, the offsets used are marked in a bitset, and the
step function is read in increasing order of offset from the bitset, in
O(events + largest offset / 64). Pair counts are integers, so the sums are
exact. Edges between
haplotypes with different core alleles have length -1: they are never
counted, so `P(0)` is the number of pairs sharing the core allele, and the
pairs within each allele are separated automatically. Edges whose length
exceeds the largest offset that can be reached from this core are never
needed as steps.

### 2.4 The statistics

- **iHS, nSL (phased)**: one curve per allele at the core, from the edges
  within each block of the order. nSL uses a distance of 1 per locus.
- **Unphased iHS, nSL**: blocks for genotypes 0, 1 and 2 at the core; the
  curves of homozygotes (0 and 2) and of the "non-homozygotes" (0 and 1, 1
  and 2), the latter by merging the steps of two blocks; EHH at the core is
  1 for all four curves, as in selscan 2.0.
- **XP-EHH, XP-nSL**: the PBWT sorts the haplotypes of both populations
  together. The match length of two haplotypes of one population is the
  minimum of the pooled adjacent lengths between them, i.e. the same edge to
  which the pooled stack attributes the pair. So a single stack pass over
  the pooled order gives the three curves (population A, population B,
  pooled): for edge `k` with bounds `p` and `q`, the pairs of population A
  attributed to it are (number of A haplotypes in positions `p..k-1`) x
  (number in `k..q-1`), from prefix counts of population membership
  (`edge_events_xp()`, `EventAccumulator3`). EHH at the
  core is the homozygosity at the core itself (pairs sharing the core
  allele), and integration stops when the pooled EHH decays.
- **iHH12**: EHH12 needs the sizes of the two largest groups of identical
  haplotypes at each offset. Groups at offset `t` are runs of the order
  joined by edges with length `>= t`; adding the edges in decreasing order of
  length (a counting sort of the edges by length; merging adjacent intervals
  is O(1) each) gives the groups at every offset from the largest to 0. The
  number of groups of each size and a bitset of the sizes present give the
  two largest groups (merges only create larger groups, so the largest size
  never decreases). EHH1 (all haplotypes) decides when to stop
  (`ehh12_steps()`, `BlockSizes`).

### 2.5 selscan's rules, applied to step functions

selscan integrates step by step; tidygensel computes the same quantities
from the steps of the curves:

- **gap scaling and distances**: in processing order, the scaled distance
  between consecutive retained loci is `d * min(1, gap_scale / gap)` (`d` is
  the genetic distance, or 1 for nSL and XP-nSL; `gap` the physical
  distance), and their cumulative sums `cum[r]` give the scaled distance
  between the core and any offset as `cum[q] - cum[q - t]`;
- **stopping**: for each curve, the first offset where EHH is at or below
  the cutoff is found from its steps; iHS (and unphased iHS) stop integrating
  each curve there ("freezing"), and the extension ends when both alleles
  have decayed; XP and iHH12 integrate every curve until the pooled (or
  total) EHH decays;
- **maximum extension**: the first offset at least `max_extend` bp from the
  core (binary search in the cumulative physical distances), or
  `max_extend` loci for nSL and XP-nSL; the extension stops after it;
- **gaps and edges**: the last gap longer than `max_gap` before each step is
  precomputed, so a core whose extension would cross such a gap is skipped
  in O(1); a core whose extension would go beyond the end of the chromosome
  is skipped (status `edge`), or integrated up to the end with
  `trunc_ok = TRUE`;
- **integral**: the trapezoid sum over the steps of a step function, using
  `cum`: within a run of offsets where EHH is constant, the sum of trapezoids
  is EHH times the scaled distance of the run, and at a step it is the
  average of the two values times the distance of that interval.

The result is the same as selscan's sum of trapezoids (to rounding, about
1e-15 relative), and the same decisions (stop, skip, truncate) are taken. The
pair counts are integers, exact in doubles, and EHH is computed as a single
ratio of integers, so ties between EHH and the cutoff are decided exactly
(selscan v2 sums floating point quotients, which can tip an exact tie the
other way; see `DECISIONS.md`).

### 2.6 Cost

- A sweep: O(number of haplotypes) per locus for decoding and the PBWT
  update.
- A core: O(number of haplotypes) for the stack, plus reading the steps of
  its curves (at most the number of haplotypes, plus the largest offset / 64
  words of the bitset), almost independently of how far EHH extends.
- Memory: O(number of haplotypes) per sweep, plus the outputs; the genotypes
  stay in the memory-mapped file.

So a scan costs O(haplotypes x loci), whereas extending each core costs
O(haplotypes x loci x L). The advantage grows with the extent of
linkage disequilibrium (and with `max_extend`).

### 2.7 Parallelism

Each task (population or pair of populations, times chromosome) has two
independent sweeps (one per direction), which run as OpenMP tasks
(`n_cores`). When there are fewer sweeps than threads (e.g. one population
and one chromosome), each sweep is also split into chunks of loci processed
in parallel: the PBWT state at the start of a chunk is exact, obtained by a
pass of PBWT updates only over the preceding loci, which launches each chunk
as soon as its starting state is known. The results therefore do not depend
on the number of threads or chunks (`test-parallel.R`). Results are written
into preallocated matrices, one row per locus and one column per direction
and quantity, so threads never write to the same memory; no R object is
touched inside the parallel region.

The only things shared between the parallel tasks are, per scan task, an
atomic flag set when a missing genotype is met (written only on that error
path, by either sweep or by any chunk of a sweep), and the first exception
raised inside the region: exceptions (e.g. `std::bad_alloc`) are caught
inside each OpenMP task and rethrown by `ehh::run_scan()` once the region
has finished, since letting one escape an OpenMP region terminates the
program.

## 3. Code layout: a kernel shared with gensel

The C++ code is split in two (see `src/README.md`):

- `src/ehh_core.h` and `src/ehh_core.cpp`: **pure C++17** (standard library
  and OpenMP only), with everything described in section 2: the PBWT
  sweeps, the EHH curves, the integrals, the parallelism. No Rcpp, no R
  headers, no bigstatsr, no R `NA` constants.
- `src/ehh_scan.cpp`: a thin Rcpp wrapper, the only R-callable entry point
  (`ehh_scan_cpp()`, called by `R/scan_single.R`, `R/scan_xp.R` and
  `R/scan_ihh12.R`). It reads the parameters and the tasks from R lists,
  gets the address of the memory-mapped matrix, allocates the output
  matrices (`NA_REAL` for the values, 0 for the statuses), calls the
  kernel, and turns its errors into R errors.

The interface of the kernel (`ehh_core.h`) is:

- `ehh::GenotypeMatrix`: the column-major bytes of the genotypes (pointer,
  rows, columns), read-only and read only at the rows and columns of the
  tasks;
- `ehh::ByteCode`: how each of the 256 byte values decodes, as the alleles
  of the two haplotypes (`hap1`, `hap2`, phased data) or as a dosage
  (`dosage`, unphased data), with `-1` for missing or invalid bytes; only
  the table used by the statistic has to be filled;
- `ehh::ScanParams`: the statistic and its rules (`stat`, `phased`,
  `cutoff`, `max_extend`, `gap_scale`, `max_gap`, `trunc_ok`, `alt`, `maf`,
  `xp`), and `min_chunk`, the minimum number of loci of a parallel chunk of
  a sweep;
- `ehh::ScanTask`: one chromosome for one population (or for a pair of
  populations): the rows and columns of the matrix, the positions, the
  genetic positions, which loci are cores, and the two output arrays,
  allocated by the caller: `out` (`n_loci` x `2 *
  ehh::values_per_direction(p)`, column-major) and `status` (`n_loci` x 2,
  downstream and upstream);
- `ehh::validate_tasks()`: the cheap checks (lengths, indices within the
  matrix, populations, allocated outputs, a valid statistic: iHH12 only
  for phased data and a single population), as an error code and a
  message;
- `ehh::run_scan()`: runs all the tasks, and returns 0 or the 1-based index
  of the first task where a missing genotype was found.

**gensel** (a standalone command line program that reads VCF files, in its
own repository) includes tidygensel as a git submodule and compiles
`src/ehh_core.cpp` from it, with its own build system and without any R
dependency; the rest of `src/` (and the R package) is ignored by its build.
gensel fills a `GenotypeMatrix` with the genotypes it has read (it uses the
same one byte per genotype layout, and its own `ByteCode`), builds the tasks
itself, allocates `out` (filled with `NaN`) and `status` (filled with 0),
and calls `ehh::run_scan()`. Anything the two programs must agree on
therefore lives in `ehh_core.h`: adding members or helpers to it is fine,
renaming or removing them breaks gensel. A change to the algorithms should
touch `ehh_core.*` only, and reach gensel by updating the submodule.

### 3.1 Benchmarking the kernel: code alignment

The split was checked to cost nothing (same outputs, bit for bit, and the
same speed: `benchmarks/`), but measuring this showed that on the
development laptop (Intel Core i7-10510U, a Skylake-derived CPU affected
by the "JCC erratum") the speed of the hot loops depends on **code
alignment**: with identical instructions, a build where `edge_events()`
and `EventAccumulator::extract()` (and, for unphased data,
`Pbwt::update_any()`) start at 0 mod 32 bytes instead of 16 runs iHS ~8%
slower (perf: same instruction count, 7.6% more cycles), because more of
their instructions are decoded by the legacy decoder instead of the uop
cache.
Where these functions land depends on everything the linker places before
them, including the cold code of the whole package (`.text.unlikely`), so
an unrelated edit (here, 13 lines of validation code) can flip it, in
either direction; `main` had the same sensitivity. Hence:

- compare builds with performance counters rather than wall clock alone,
  e.g. for one statistic at one thread,
  `perf stat -e instructions:u,cycles:u,idq.mite_uops:u,idq.dsb_uops:u
  Rscript benchmarks/profile_scan.R <data.gt> ihs 1 5`
  (equal instructions but more cycles and more `idq.mite_uops` means an
  alignment effect, not a change of the algorithm);
- `nm -S -C --defined-only tidygensel.so` gives the addresses of
  `edge_events`, `EventAccumulator::extract`, `Pbwt::update_any`,
  `integrate_curve` and the `sweep_*` functions (fast on that CPU with
  GCC 13: 16, 16, 16, 0 and 0 mod 32);
- forcing the alignment from C++ (64-byte aligned functions, or inlining
  the helpers into the sweeps) was tried and was slower;
- the robust fix is the assembler's mitigation for the erratum,
  `-Wa,-mbranches-within-32B-boundaries` (GNU as >= 2.34), which pads the
  code so that no jump crosses or ends on a 32-byte boundary. Measured on
  the same laptop (perf, whole process, 1 thread, dataset L): with the
  layout that was 7.5% slower than `main` on iHS, the flag made iHS 3.3%
  *faster* than `main` and XP-EHH 2.0% faster, with 3 to 5 times fewer
  uops from the legacy decoder. An R package cannot set it portably
  (users can add it to `CXXFLAGS` in `~/.R/Makevars` on x86-64), but a
  standalone build such as gensel can, and should when compiling for
  x86-64 with GCC or Clang.

## 4. Validation

- `tests/testthat/helper-reference.R` (and `helper-reference-ihh12.R`): a
  slow, transparent R implementation of the rules of the statistics, which
  extends haplotypes from each core and recomputes EHH from haplotype
  counts. The kernel agrees with it to 1e-10 over a grid of parameters,
  multiple chromosomes and groups, and on random small datasets
  (`test-kernel_edge_cases.R`).
- `tests/testthat/test-selscan.R`: comparison with selscan v2.0.0 and v3.0.1
  outputs on selscan's example data (fixtures built by the scripts in
  `data-raw/selscan/`); tidygensel gives the same scored loci and values
  wherever the two selscan versions agree (see `DECISIONS.md`).

## References

Durbin R (2014) Efficient haplotype matching and storage using the positional
Burrows-Wheeler transform (PBWT). Bioinformatics 30: 1266-1272.

Rahman A, Smith TQ, Szpiech ZA (2026) Selection scans and downstream analysis
with selscan. Human Population Genetics and Genomics 6(2): 0005.

Szpiech ZA, Hernandez RD (2014) selscan: an efficient multithreaded program to
perform EHH-based scans for positive selection. Molecular Biology and
Evolution 31: 2824-2827.

Szpiech ZA (2024) selscan 2.0: scanning for sweeps in unphased data.
Bioinformatics 40: btae006.
