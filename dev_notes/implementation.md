# tidygensel: implementation notes

This document explains how tidygensel computes its statistics: how it reads
genotypes from the tidypopgen backing file, and the algorithms used by the
C++ kernel (`src/ehh_core.cpp`, called through the thin Rcpp wrapper
`src/ehh_scan.cpp`; see section 3 for the layout of the C++ code, the rules
around the kernel in `src/ehh_results.cpp`, and how the standalone program
gensel compiles the same code). The definitions of the
statistics, and the places where they differ from selscan, are in
`dev_notes/decisions.md` and in the help pages; here we focus on how they are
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

Before and after calling the kernel, the R wrappers (`R/scan_single.R`,
`R/scan_xp.R`, `R/scan_ihh12.R`, helpers in `R/utils.R`; the rules of steps
3 and 5 are in the C++ shared with gensel, `src/ehh_results.cpp`, section
3):

1. check the input: a diploid `gen_tibble`, loci sorted within contiguous
   chromosomes without duplicated positions and, when a genetic map is used,
   non-decreasing genetic positions
   (`tidypopgen::is_loci_table_ordered(error_on_false = TRUE)`), and a
   genetic map on every chromosome;
2. count alternate and valid alleles at every locus for every group, in
   one multithreaded pass over the FBM (SSE2 byte matching when the
   `code256` has at most 4 non-missing values, all integer dosages, and the
   rows of the group are contiguous; a look-up table otherwise), giving
   allele frequencies and the number of missing genotypes;
3. choose, for each group, the **retained loci** (used to build haplotypes:
   minor allele frequency at least `maf`, unless `keep_low_freq = TRUE`; all
   loci for XP statistics) and the **core loci** (where a score is computed:
   minor allele frequency at least `maf` and polymorphic; for XP, loci that
   segregate in the pooled sample: `ehh::locus_role()`), and stop if a
   retained locus has a missing genotype (XP: any locus).
   The minor allele frequency is computed from the allele counts
   (`ehh::minor_allele_freq()`), so that a locus whose frequency equals
   `maf` is kept, as in selscan v3;
4. build one **task** per group (or pair of groups) and chromosome: the FBM
   rows of the individuals, the indices of the retained loci in the loci
   table, and which of them are cores. Steps 2-4 are one C++ call,
   `ehh_scan_loci_cpp()`, which returns only the frequencies and the tasks
   to R; `ehh_scan_cpp()` takes the FBM columns and positions of the loci
   of each task from the columns of the loci table (`.scan_loci()`);
5. call the kernel (with the parameters of `ehh::scan_params()`), then turn
   the per-direction results of the tasks of each group into the scores and
   statuses of its loci, and standardise them (`ehh::locus_result()` and
   `ehh::standardise_by_freq()`, through `ehh_results_cpp()`), and build
   the output tibble (`.scan_output()`; `.collect_groups()` binds the
   groups).

`ehh_decay()` (a single focal locus) is computed in R from
`show_haplotypes()` or `tidypopgen::show_genotypes()` (with the retained
loci of `ehh::locus_role()`), and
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
from `code256` (one dosage per byte, for unphased statistics). The kernel
turns them into a single table (`Decoder`) giving, for each byte value, the
two alleles to write as one 16-bit value (or the dosage), and detects a
missing genotype once per column, from the bitwise OR of the decoded values
(a valid allele has no bit set above the lowest). No genotype matrix is ever
copied into memory: a sweep holds the PBWT state and the decoded alleles of
one locus (O(number of haplotypes)), plus the cumulative distances of its
chromosome (O(number of loci); section 2.7).

Missing genotypes (bytes decoding to NA) stop the computation with an error;
the R wrappers check for them first with the counts from
`ehh_scan_loci_cpp()`.

### 1.5 Garbage collection: no R vectors of one value per locus

On whole chromosomes, R's garbage collection was most of the time spent
outside the kernel (December 2026, PR "scan preparation"): every full
collection marks the whole heap, including the 1.4M locus names of chr19
(about 0.15 s each on laptopX1gen14), and the scans allocated 150-270 MB of
R vectors of one value per locus (allele counts, roles, frequencies,
per-task copies of columns and positions, kernel output matrices),
setting off 3-4 full collections per call (0.42 s for `loci_ihs()` on
chr19, 0.64 s for `loci_xpehh()` on xp_chr1 with 1.33M loci; 23% and 40%
of the call at 8 threads on manica01). The counts, the roles and the
kernel's outputs (external pointers to `EhhTaskOutput`,
`src/ehh_task_output.h`) now stay in C++ memory, which R does not count
when it decides to collect: 1 full collection for `loci_ihs()` (0.16 s)
and 2 for `loci_xpehh()` (0.30 s). What is left is set off by the output
columns themselves and by the first allocation after `gt_load()`. Keep new
per-locus intermediates in C++.

Tried and dropped: software prefetching of the FBM column 8 KB ahead in
the allele counts (the hardware prefetchers stop at 4 KB pages): 5-8%
slower (0.75 s instead of 0.70 s for chr19, 1 thread).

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
pass: O(number of haplotypes) per locus (`Pbwt::update_2()`). The number of
haplotypes carrying each allele is counted first, eight bytes at a time in a
64-bit word (portable code, no intrinsics), so that each bucket is filled
through its own pointer; the branch on the allele is well predicted, since
the haplotypes carrying each allele come in runs of the sorted order. With
unphased data, the "alleles" are genotypes (0, 1, 2) and the partition has
three buckets (`Pbwt::update_3()`; selscan 2.0 treats each individual's
multilocus genotype as a haplotype). The counts are kept (`Pbwt::cnt`): they
are the allele counts at the locus and the sizes of the blocks of each
allele in the new order, so that a core needs no counting pass of its own.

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
end is after the previous edge with a strictly smaller length (`l`) and whose
right end is before the next edge with a smaller or equal length (`r`):

    w[k] = (k - l) (r - k)

pairs, all with match length `len[k]`. The nearest smaller edges on both
sides are found in a single pass of a monotone stack, O(m) (`edge_events()`:
when edge `j` is popped by edge `k`, `k` is its right bound and the edge
below it in the stack its left bound); the weights sum to C(m, 2). The
`w[k]` pairs stop matching at offset `t[k] = len[k] + 1`, so

    P(t) = P(0) - sum of w[k] over edges with t[k] <= t,

a non-increasing step function with at most `m - 1` steps. The events
(offset `t[k]`, weight `w[k]`) are accumulated without sorting
(`EventAccumulator`): the weights are summed as 64-bit integers in a dense
array indexed by offset, the offsets used are marked in a bitset, and the
step function is read in increasing order of offset from the bitset, in
O(events + largest offset / 64). Pair counts are integers, so the sums are
exact. The arrays start empty and grow (doubling) to the largest offset
actually used, which is bounded by the cap of the curve (below), not by the
length of the chromosome.

The stack reads the divergences of the PBWT directly: it works on the
offsets `t[k] = q + 1 - d[k]` (comparing offsets is comparing match
lengths), so no array of match lengths is written at a core. Its top is
kept in registers, and an end marker (position `m`, an offset below that of
any edge) pops the remaining edges.

The curves of a single population are built block by block: the haplotypes
carrying allele `b` at the core are a block of the order (section 2.2),
all the edges inside a block have `t >= 1`, the edges between blocks are
never read, and `P(0)` of a block of `m_b` haplotypes is `m_b (m_b - 1) / 2`
(all its pairs share the core allele) without summing any weight.

**Edges beyond a cap.** An edge with an offset above some cap `c` gives no
event at or below `c`, and never bounds an edge with offset at most `c`
(the bounds of an edge have a smaller or equal offset); dropping it leaves
the positions, hence the weights, of all the other edges unchanged. So a
first, branch-free pass over the block writes every edge into an array and
advances the end of the array only when `t <= c`, and the stack only sees
the edges kept. The cap is at most `t_cap`, the largest offset that can be
reached from the core (the number of loci between the core and the end of
the chromosome in the direction of the extension, or the first offset that
reaches `max_extend` if smaller), and usually much less: the decay cap of
section 2.6.

### 2.4 The statistics

- **iHS, nSL (phased)**: one curve per allele at the core, from the edges
  within each block of the order (section 2.3). nSL uses a distance of 1
  per locus.
- **Unphased iHS, nSL**: blocks for genotypes 0, 1 and 2 at the core; the
  curves of homozygotes (0 and 2) and of the "non-homozygotes" (0 and 1, 1
  and 2), the latter by merging the steps of two blocks; EHH at the core is
  1 for all four curves, as in selscan 2.0.
- **XP-EHH, XP-nSL**: the PBWT sorts the haplotypes of both populations
  together. The match length of two haplotypes of one population is the
  minimum of the pooled adjacent lengths between them, i.e. the same edge to
  which the pooled stack attributes the pair. So a single stack pass over
  the pooled order gives the three curves (population A, population B,
  pooled): for edge `k` with bounds `l` and `r`, the pairs of population A
  attributed to it are (number of A haplotypes in positions `l..k-1`) x
  (number in `k..r-1`), from prefix counts of population membership
  (`edge_events_xp()`, `EventAccumulator3`). A first, branch-free pass
  (`XpEdges::build()`) keeps the edges with `t` at most the cap (as above),
  each with its position, its offset and the number of haplotypes of
  population 1 before it, and the stack carries these prefix counts in its
  entries. The edges between the blocks of the alleles (`t = 0`) are kept:
  they give no event, but bound the others. `P(0)` of each curve is the sum,
  over the blocks of the alleles, of the pairs within the block, from the
  block sizes and the prefix counts at the block boundaries. The three
  weights of an offset are stored side by side in the accumulator (one
  cache line per event). A core must segregate in the pooled sample (from
  the PBWT counts); EHH at the core is the homozygosity at the core itself
  (pairs sharing the core allele), and integration stops when the pooled EHH
  decays.
- **iHH12**: EHH12 needs the sizes of the two largest groups of identical
  haplotypes at each offset. Groups at offset `t` are runs of the order
  joined by edges with length `>= t`. EHH12 itself decides when to stop (as
  selscan v3.1.0; v2.0 to v3.0.1 stopped on EHH1), and it is only needed up
  to a cap `T` at or beyond its decay (below), so `ehh12_steps()` first
  sets up the groups at offset `T` directly, as the runs of
  consecutive edges with length `>= T` (one pass, which also collects the
  edges with `0 <= len < T`), and then adds those edges in decreasing order
  of length (a counting sort of their lengths, or a comparison sort when
  `T > 8 M + 64`; merging adjacent intervals is O(1) each), which gives the
  groups at every offset from `T` down to 0. The number of groups of each
  size and a bitset of the sizes present give the two largest groups
  (merges only create larger groups, so the largest size never decreases;
  `BlockSizes`). `ehh12_steps()` runs at every core with `T` = the decay
  cap (section 2.6, a bound), and the decay is the first offset where the
  step function is at or below the cutoff (`first_decay_steps()`).

**Cores with too few haplotypes** (`ST_TOO_FEW`, status `too_few`). EHH is
a fraction of the pairs of haplotypes of a class, undefined for a class
with fewer than 2 members (Rahman et al. 2026, Eq. 1 and 3); selscan scores
such cores anyway, as it sets EHH to 1 at the core. tidygensel skips them,
decided from the block sizes of the PBWT at the core (`Pbwt::cnt`), before
any curve is built: for iHS and nSL, a core where fewer than `k` haplotypes
(phased) or homozygous individuals (unphased: Eq. 9 needs both homozygous
classes) carry the derived or the ancestral allele, with `k = 2`, or 1 with
`alt` (the sum of squared frequencies is defined for one haplotype). The
order of the checks at a core is: both alleles present (else status 0),
then, for unphased data, too many heterozygotes (`ST_HETS`, so that an
all-heterozygous core gets it when `maf > 0`), then too few. For XP, a
population with fewer than `k` haplotypes (unphased data from a single
individual) makes every core `ST_TOO_FEW`. iHH12 uses all the haplotypes
and is not affected. See `dev_notes/decisions.md`, section 10.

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
other way; see `dev_notes/decisions.md`).

### 2.6 Only the edges up to the decay of EHH

Only the steps of a curve up to the offset where EHH decays to the cutoff
are ever used: the decay is found by reading the steps in increasing order
of offset (`PairCurve::first_decay()`), and the integrals stop there or
earlier. Most edges are far beyond it: in the benchmark dataset L (two
populations of 500 individuals, 100,000 loci), 51% of the edges of iHS and
88% of those of XP-EHH, whose pooled EHH decays fast. So the curves of a
core are first built with only the edges up to a cap derived from the decay
found at the previous core of the same sweep (`DecayCap`), the other edges
being dropped before the stack (section 2.3). If EHH decays within the cap,
the curve up to the decay, and therefore every result, is the same as with
all the edges. If it does not, the curves are built again with a larger cap
(`4 c + 64` after a cap `c`), until EHH decays or the cap reaches `t_cap`,
which is the computation without any decay cap. The cap therefore changes
only the work done, never the results: they do not depend on which core
came before, nor on where the chunks of a sweep start (section 2.8, where
the first core of a chunk, like a core after one whose EHH did not decay,
starts directly from `t_cap`).

- **XP (pooled EHH) and iHH12 (EHH12)**: the curve covers all the
  haplotypes, with the same total number of pairs at every core, and EHH is
  an increasing function of the number of matching pairs. A pair that
  matches over offset `t` from the core at step `q` (steps `q - t` to `q`)
  also matches over offset `t - (q - q')` from an earlier core at step `q'`
  (steps `q - t` to `q'`, a subset). So if EHH from `q'` decays at offset
  `T'`, EHH from `q` is at or below it at offset `T' + (q - q')`, and
  decays there or earlier: that cap is a bound, never too small, and every
  core needs a single attempt. For EHH12 = (sum C(n,2) + n1 n2) / C(M,2),
  the same holds because the groups at offset `t` from `q` refine those at
  `t - (q - q')` from `q'`, and EHH12 never increases under refinement: its
  numerator counts the pairs within groups after merging the two largest;
  if these lie in one coarser group the result still refines the coarser
  grouping (at most P'), otherwise it refines the coarser grouping with
  their two coarser groups A and B merged (at most P' + |A||B| <=
  P' + n1' n2').
- **Alleles of a single population (iHS, nSL)**: the curve of an allele
  covers the haplotypes carrying it at the core, a different set at each
  core, so the cap is only a guess, `T' + T'/4 + 8` for each allele from the
  decay `T'` of the same allele at the previous core. On dataset L, a
  tighter margin is slower (18% of the iHS cores already need a second
  attempt), and a wider one keeps more edges. For unphased data the curves
  of the two homozygotes share the larger of the two caps, and since the
  merged curves are integrated up to the later of the two decays, every
  block finally has the edges up to `min(T*, t_cap)` (`T*` the later
  decay).

nSL uses a cutoff of 0 (EHH decays only when no pair matches any more),
which rarely happens within `max_extend` (100 loci): it gains only from
dropping the edges beyond `t_cap`.

This was checked bit for bit against the kernel without the cap: the R
test suite, all the outputs of `benchmarks/save_outputs.R` at 1 and 4
threads and with small chunks, and a differential fuzzer linking both
kernels into one program (about 423,000 random cases, 20,000 of them under
AddressSanitizer and UndefinedBehaviorSanitizer, counting the cores that
needed a second attempt; deliberately broken caps were all detected). See
`dev_notes/standalone_review_2026-11.md`.

### 2.7 Cost

- A sweep: O(number of haplotypes) per locus for decoding and the PBWT
  update.
- A core: O(number of haplotypes) for the branch-free pass selecting the
  edges, plus the stack over the edges kept (up to the decay cap), plus
  reading the steps of its curves (at most the number of edges kept, plus
  cap / 64 words of the bitset). A core whose guessed cap is too small pays
  the selection pass and the stack again. iHH12 adds, for each scored core,
  O(number of haplotypes + T) to build its groups. None of this depends much
  on how far EHH extends.
- Memory, per sweep (task and direction):
  - the PBWT (order and divergences, with the scratch arrays of the
    updates: 16 bytes per haplotype), the decoded locus, and the arrays of
    edges and of the stack: O(number of haplotypes);
  - the geometry of the chromosome in the order of the sweep (cumulative
    physical and scaled distances, last gap larger than `max_gap`: 20 bytes
    per locus), built once per sweep and shared by its chunks;
  - the event accumulators, which grow to the largest offset used (at most
    `t_cap`, usually the decay cap): 8 bytes per offset, 32 for XP;
  - a chunk waiting to start holds its own copy of the order and
    divergences (8 bytes per haplotype).

  Plus the outputs, allocated by the caller (per task, `n_loci` x 2 x
  `values_per_direction` doubles and `n_loci` x 2 statuses); the genotypes
  stay in the memory-mapped file. Before the geometry was shared and the
  accumulators sized lazily, each chunk held about 28 bytes per locus of the
  chromosome (44 for XP): for one XP-EHH task of 4 million loci at 4
  threads, the peak memory of the C++ benchmark driver fell from 998 to
  435 MB (of which about 270 MB are the driver's own inputs and outputs).

So a scan costs O(haplotypes x loci), whereas extending each core costs
O(haplotypes x loci x L). The advantage grows with the extent of
linkage disequilibrium (and with `max_extend`).

### 2.8 Parallelism

Each task (population or pair of populations, times chromosome) has two
independent sweeps (one per direction), which run as OpenMP tasks
(`n_cores`). When there are fewer than `2 x n_cores` sweeps (e.g. one
population and one chromosome: 2 sweeps), each sweep is also split into
chunks of consecutive loci, of at least `min_chunk` loci (R option
`tidygensel.min_chunk`, default 2000), processed in parallel.

**Independent warm-up chunks** (#16, December 2026; `run_scan()` in
`src/ehh_core.cpp`). No core extends beyond its maximum extension, and the
distances are non-decreasing along a sweep, so no core at or after the
first locus `r_begin` of a chunk uses a match that started before
`r_warm = r_begin - T_m`, where `T_m` is the offset of the maximum extension
of the core `r_begin` (`SweepGeometry::first_max_extend()`). Each chunk
therefore starts its own PBWT at `r_warm` with all its divergences equal to
`r_warm` (every haplotype matching), advances it to `r_begin` with PBWT
updates only (the warm-up: no curves, no integrals), then scans its cores.
Its order differs from that of a single pass only in matches that start
before `r_warm`, which none of its cores uses, so the results are
bit-identical and all the chunks start at once. With `t =
ceiling(n_cores / n_sweeps)` threads per sweep, a sweep has `2 t` chunks if
their warm-ups add at most `n / 3` loci (`n`: the loci of the sweep), else
`t` if they add at most `n`, else as many chunks of `min_chunk` loci as fit
if that is fewer than `t`. Chunk 0, which needs no warm-up, is made longer
by 0.45 times the warm-up of a chunk in mid-sweep (a warm-up locus costs
about 0.45 of a scanned one), so that the chunks finish together.

**Fallback: serial pre-pass.** When the warm-ups would be too long, in
particular when `max_extend` is unbounded (`T_m` infinite) or exceeds the
chromosome, the earlier scheme runs: up to `ceiling(4 n_cores / n_sweeps)`
chunks, whose exact starting states come from a serial pass of PBWT updates
over the preceding loci, which launches each chunk (with a copy of the
PBWT) as soon as its state is known and then processes the last chunk
itself. This pass decodes and updates the loci before the last chunk a
second time, and limits the speed-up with a single task.

Each chunk has its own PBWT, of 16 bytes per haplotype (the order, the
divergences and the two scratch arrays of the update). With 500,000
haplotypes, those of eight chunks running at once exceed the 36 MB L3 cache
of manica01's i9-13900, and phased iHS is faster with four threads than
with eight (`speed_2026-12.md`; the help of the scans says so since #18).

Each chunk starts its decay caps afresh (section 2.6), which changes only
the work done. The results therefore do not depend on the number of threads
or chunks (`test-parallel.R`). The geometry of a sweep is built once, inside
the OpenMP task of the sweep, and shared read-only by its chunks through a
`std::shared_ptr`. Results are written into preallocated matrices, one row
per locus and one column per direction and quantity, so threads never write
to the same memory; no R object is touched inside the parallel region.

This scheme needs OpenMP tasks (OpenMP 3.0, `_OPENMP >= 200805`). With an
older OpenMP, such as the default `/openmp` of MSVC (version 2.0), the
sweeps run instead in a parallel loop over the sweeps (`schedule(dynamic,
1)`), without chunks: the same results, with at most `n_sweeps` threads
busy. Defining `EHH_NO_OMP_TASKS` forces this path (to test it); outputs
are bit-identical. Without OpenMP, everything runs in one thread.

The only things shared between the parallel tasks are, per scan task, an
atomic flag set when a missing genotype is met (written only on that error
path, by either sweep or by any chunk of a sweep), and the first exception
raised inside the region: exceptions (e.g. `std::bad_alloc`) are caught
inside each OpenMP task and rethrown by `ehh::run_scan()` once the region
has finished, since letting one escape an OpenMP region terminates the
program. For the same reason, the PBWT state handed to a chunk is copied
inside the try block of its sweep, into a `std::shared_ptr` that the task
construct then copies (which cannot throw): a copy made by the task
construct itself (`firstprivate` of an object holding vectors) runs inside
the OpenMP runtime, where a `std::bad_alloc` cannot be caught and
terminates the program.

## 3. Code layout: C++ shared with gensel

The C++ code is split in four (see `src/README.md`):

- `src/ehh_core.h` and `src/ehh_core.cpp`, the kernel: **pure C++17**
  (standard library and OpenMP only, plus the bit-scan builtins of GCC and
  Clang or the intrinsics of MSVC, with a portable fallback), with
  everything described in section 2: the PBWT sweeps, the EHH curves, the
  integrals, the parallelism. No Rcpp, no R headers, no bigstatsr, no R
  `NA` constants.
- `src/ehh_results.h` and `src/ehh_results.cpp`, the rules around the
  kernel (below): also **pure C++17**, under the same rules (standard
  library only).
- `src/ehh_scan.cpp`: a thin Rcpp wrapper of the kernel (`ehh_scan_cpp()`,
  called by `R/scan_single.R`, `R/scan_xp.R` and `R/scan_ihh12.R`). It
  reads the parameters and the tasks from R lists, gets the address of the
  memory-mapped matrix, allocates the output matrices (`NA_REAL` for the
  values, 0 for the statuses), calls the kernel, and turns its errors into
  R errors.
- `src/ehh_results_rcpp.cpp`: the thin Rcpp wrappers of `ehh_results`
  (`ehh_loci_cpp()`, `ehh_results_cpp()`, `ehh_standardise_cpp()`,
  `ehh_status_labels_cpp()`), which convert R objects, allocate the output
  columns and pass `NA_REAL` as the missing value.

The interface of the kernel (`ehh_core.h`) is:

- `ehh::GenotypeMatrix`: the column-major bytes of the genotypes (pointer,
  rows, columns), read-only and read only at the rows and columns of the
  tasks;
- `ehh::ByteCode`: how each of the 256 byte values decodes, as the alleles
  of the two haplotypes (`hap1`, `hap2`, phased data) or as a dosage
  (`dosage`, unphased data), with `-1` for missing or invalid bytes; only
  the table used by the statistic has to be filled;
- `ehh::PackedGenotypeMatrix`: the other input, the genotypes packed two
  bits per individual (the two alleles of row `i` are bits `2i` and
  `2i + 1` of its column, in 64-bit words; unphased: the dosage is their
  sum), with a missing mask for each column that has a missing genotype,
  as gensel stores them (a quarter of the memory of the bytes). The
  overloads of `validate_tasks()` and `run_scan()` that take it (without a
  `ByteCode`) give the same results, errors and statuses as the bytes.
  Inside, the sweeps are templates on a column source (`ByteColumns`:
  `Decoder` and `RowAccess`; `PackedColumns`): the packed source copies
  the bits of the task's rows (run by run; a plain copy when they start
  at a word), counts the alleles with a population count, and either gives
  the bits to `Pbwt::update_2_bits()` (from `pack_min` haplotypes, as the
  bytes once packed) or expands them into bytes for `update_2()` (SIMD
  paths under `set_simd_level()`); unphased, it expands the dosages for
  `update_3()`. tidygensel itself scans the bytes of the FBM;
  `ehh_scan_cpp(packed = TRUE)` (the internal option
  `tidygensel.packed_input`) packs them first, for the tests that compare
  the two inputs (`test-kernel_edge_cases.R`, `test-scan_multi.R`);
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
  for phased data and a single population; numeric parameters in range,
  i.e. `cutoff` in [0, 1], `gap_scale > 0`, no NaN `max_extend` or
  `max_gap`, and `maf` in [0, 0.5] for unphased iHS and nSL; finite and
  non-decreasing `pos`, and `gpos` unless the statistic is nSL or XP-nSL;
  numbers of rows and loci that fit the `int` indices of the sweeps), as an
  error code and a message;
- `ehh::run_scan()`: runs all the tasks, and returns 0 or the 1-based index
  of the first task where a missing genotype was found.
- several statistics in one sweep (`loci_ehh_stats()`, gensel's comma
  lists): `ehh::MultiScanTask`, a `ScanTask` with one `ehh::ScanOutput`
  (`out`, `status`) per statistic, and the overloads of `validate_tasks()`
  and `run_scan()` that take a `std::vector<ScanParams>` (same `phased` and
  `xp` for all). Inside, one `run_sweep()` decodes and updates the PBWT
  once per locus and calls a scorer per statistic at each core
  (`SingleScorer`, `XpScorer`, `Ihh12Scorer`, the former per-core bodies of
  the sweeps); the single-statistic `run_scan()` is the same path with one
  scorer. Details in `multi_stat.md`. The scorers of one kind also share
  the EHH curves of a core (`CurveCache` for iHS and nSL, `XpCurveCache`
  for XP-EHH and XP-nSL): a curve built to a cap holds every event up to
  it whatever the statistic, so each scorer builds only what the shared
  curve lacks and reads it up to its own cap; they are called by
  increasing cutoff (nSL first). Details in `joint_curves.md`.

The kernel only returns, for each core and direction, the integrals and a
status code. Everything that both programs then do with them, and the
choices that both make before calling it, is in `ehh_results` (documented
in `ehh_results.h`), so that it is written once:

- `ehh::Statistic` (`IHS`, `NSL`, `IHH12`, `XPEHH`, `XPNSL`) and its names;
- the kernel's parameters of each statistic, `ehh::scan_params()`, from the
  user's choices (`ehh::ScanOptions`): `stat` and `xp`, a cutoff of 0 for
  nSL, `maf = 0` for XP-EHH and XP-nSL, and phased data without `alt` for
  iHH12;
- the loci used to build haplotypes and the cores, `ehh::locus_role()`,
  from the allele counts (`ehh::minor_allele_freq()`): minor allele
  frequency at least `maf` (unless `keep_low_freq`), and above 0 for a
  core; for XP, all loci, with the cores segregating in the pooled sample;
- the statuses of the loci, `ehh::LocusStatus`: the kernel's codes
  (`ehh::ST_*`, tied to them by `static_assert`s), followed by
  `LS_ZERO_IHH` (0 `not_core`, 1 `ok`, 2 `edge`, 3 `gap`, 4 `hets`, 5
  `too_few`, 6 `zero_ihh`); their labels, `ehh::locus_status_label()`, in
  code order (R takes them from there); and `ehh::combine_status()`, the
  first reason to skip a core, downstream first;
- the output columns of each statistic, in order (`freq_columns()`,
  `value_columns()`, `std_column()`, `detailed_columns()`), and the result
  of a locus, `ehh::locus_result()`: from the values and statuses of its two
  directions, its integrals, the log ratios of unphased data, the score
  (`log10` ratios; `lr2` or `-lr0` for unphased data; `pop_a`, population
  0, as the numerator for XP; the integral itself for iHH12), the
  detailed values, and its status, with `zero_ihh` for a scanned locus
  with an integral of zero (no such check for iHH12);
- the standardisation, `ehh::standardise_by_freq()`: within frequency bins
  (`ehh::frequency_bin()`, selscan's thresholds) for iHS and nSL,
  genome-wide for the others (`ehh::standardised_in_bins()`), with the same
  arithmetic as the R code it replaced, to the last bit (sums in double in
  the order of the loci, two-pass mean and variance, squares rounded
  before they are summed, and the test of a constant bin).

These functions are serial, keep no state, and write the missing value
given by the caller (`NA_REAL` in R, `NaN` in gensel). The R package uses
them for each group: `ehh_results_cpp()` reads the results of the tasks of
the group directly, without assembling matrices of all the loci, and
returns the output columns (the status as a factor, whose levels are the
labels of `ehh::locus_status_label()` in code order, so that its integer
codes are the codes of `ehh::LocusStatus` plus 1);
`standardise_by_freq()` checks its arguments in R and calls
`ehh::standardise_by_freq()` (keeping one R behaviour in its wrapper:
integer scores whose sums overflow an `int` give NA to their bin, as R's
`rowsum()` did). What stays in R is what is genuinely R's: the checks of
the arguments and their messages, the allele counts from tidypopgen, the
check of missing genotypes and its message, the groups, the tasks, the
tibbles and the `pop_a` and `pop_b` attributes. Likewise gensel keeps its
VCF reading, options, outputs and logs.

**gensel** (a standalone command line program that reads VCF files, in its
own repository) includes tidygensel as a git submodule and compiles
`src/ehh_core.cpp` and `src/ehh_results.cpp` from it, with its own build
system and without any R dependency; the rest of `src/` (and the R package)
is ignored by its build. gensel fills a `PackedGenotypeMatrix` with the
genotypes it has read (two bits per genotype, see gensel's
`dev_notes/packed_genotypes.md`; before tidygensel 0.1.2.9006 it used the
same one byte per genotype layout, with its own `ByteCode`), builds the tasks itself, allocates `out` (filled with `NaN`)
and `status` (filled with 0), and calls `ehh::run_scan()`. gensel is
written against `ehh_core.h` and `ehh_results.h`: adding members or
helpers to them is fine, renaming or removing them breaks gensel. A change
to the kernel (sections 2.2 to 2.8: the sweeps, the curves, the integrals
and selscan's rules) or to `ehh_results` reaches gensel when its submodule
is updated. A new kernel status code needs a locus status and a label in
`ehh_results.h`, whose `static_assert`s check the codes it knows.

The defaults of the parameters are still written on both sides (in the
arguments of the R functions and in gensel's options), as are the error
messages. gensel's tests check that the two programs agree: its regression
tests compare its outputs with tidygensel's results, saved in its
`tests/data/expected/` by `tests/data/make_expected.R` (run by hand), and
`tests/e2e/compare_tidygensel.R` (off by default: `-DGENSEL_E2E_TESTS=ON`)
runs both programs and compares every locus. In tidygensel,
`tests/testthat/test-results.R` compares the shared rules with the R code
they replaced (kept there as a reference).

### 3.1 Benchmarking the kernel: code alignment

The split was checked to cost nothing (same outputs, bit for bit, and the
same speed: `benchmarks/`), but measuring this showed that on the
development laptop (Intel Core i7-10510U, a Skylake-derived CPU affected
by the "JCC erratum") the speed of the hot loops depends on **code
alignment**: with identical instructions, a build where `edge_events()`
and `EventAccumulator::extract()` (and, for unphased data,
`Pbwt::update_any()`, since replaced by `Pbwt::update_3()`) start at 0 mod
32 bytes instead of 16 runs iHS ~8% slower (perf: same instruction count,
7.6% more cycles), because more of their instructions are decoded by the
legacy decoder instead of the uop cache. (The function names and offsets
in this section are those of the kernel at the time of the split; the later
changes of sections 2.3 to 2.8 were all measured with the mitigation below
in both builds.)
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
  wherever the two selscan versions agree (see `dev_notes/decisions.md`).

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
