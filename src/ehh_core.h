/******************************************************************************/
// EHH-based scans (iHS, nSL, XP-EHH, XP-nSL, iHH12) with a positional
// Burrows-Wheeler transform (PBWT): public interface of the computational
// kernel.
//
// THIS HEADER AND ehh_core.cpp MUST STAY FREE OF R DEPENDENCIES.
// They use only the C++17 standard library and (optionally) OpenMP: no
// Rcpp, no R headers, no bigstatsr, no R NA constants (ehh_core.cpp also
// uses the bit-scan builtins of GCC and Clang, or the intrinsics of MSVC,
// with a portable fallback for other compilers). They are shared,
// unchanged, with the standalone command line program gensel, which reads
// VCF files and calls the same functions. All R specific code (conversion
// of R objects, allocation of the outputs, R errors) lives in the thin
// wrapper src/ehh_scan.cpp, which is compiled only as part of the R
// package. See src/README.md and dev_notes/implementation.md.
//
// The algorithms are described in dev_notes/implementation.md; the
// definitions of the statistics follow selscan v2.0 (see
// dev_notes/decisions.md).
/******************************************************************************/

#ifndef EHH_CORE_H
#define EHH_CORE_H

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace ehh {

// status of a core locus in one direction (the kernel writes it only at the
// cores that segregate, see "Core loci" below; the other loci keep the
// caller's value, 0). The codes run from 0 without gaps: ehh_results.h
// gives each a locus status and a label, so a new code must be added there
// too (its static_asserts check the codes it knows). A core skipped in one
// direction for a reason decided at the core itself (ST_HETS, ST_TOO_FEW)
// is skipped in both.
enum ScanStatus {
  ST_NOT_CORE = 0, // not a core, or a core that does not segregate
  ST_OK = 1,       // scored: the values of this direction are written
  ST_EDGE = 2, // reached the end of the chromosome before EHH decayed (and
               // trunc_ok is false)
  ST_GAP = 3,  // reached a gap larger than max_gap before EHH decayed
  ST_HETS = 4, // unphased iHS and nSL only: too many heterozygotes at the
               // core (a fraction above 1 - maf)
  ST_TOO_FEW = 5 // a class of haplotypes used by the statistic has too few
                 // members for its EHH to be defined (see below)
};

// ST_TOO_FEW. EHH is the fraction of the pairs of haplotypes of a class
// that are identical (Rahman, Smith & Szpiech 2026, Eq. 1 and 3: a sum over
// haplotypes of C(n_h, 2) / C(n_c, 2)), which is undefined for a class with
// fewer than 2 members (C(n_c, 2) = 0). selscan (v2.0 and v3) still scores
// such cores, because it sets EHH to 1 at the core. tidygensel skips them
// (Andrea Manica's decision, 4 November 2026). Let k = 2, or k = 1 with
// alt (the sum of squared haplotype frequencies is defined for a single
// haplotype). A core gets ST_TOO_FEW in both directions:
// - phased iHS and nSL: if fewer than k haplotypes carry the derived, or
//   the ancestral, allele (so, without alt, a singleton);
// - unphased iHS and nSL (Eq. 9 needs both homozygous classes, through
//   iHS2 = log(iHH2 / ciHH2) and iHS0 = log(iHH0 / ciHH0)): if fewer than k
//   individuals are homozygous for the derived, or for the ancestral,
//   allele, including all-heterozygous cores. (The complements of the
//   homozygous classes, used by ciHH, then have at least k members too.)
//   The rule of ST_HETS comes first: at maf > 0 an all-heterozygous core
//   gets ST_HETS;
// - XP-EHH and XP-nSL: every core, if a population has fewer than k
//   haplotypes (unphased data from a single individual);
// - iHH12 is not affected: its classes are all the haplotypes of the
//   sample (at least 2 for any individual).
// Cores without both alleles keep status 0, as below.

// Parameters shared by all tasks of a scan. validate_tasks() refuses
// (VAL_PARAMS) a cutoff outside [0, 1], a gap_scale that is not > 0, a NaN
// max_extend or max_gap and, for unphased iHS and nSL (the only statistics
// that use it), a maf outside [0, 0.5]; infinite values of max_extend,
// gap_scale and max_gap are allowed. (The R package and gensel apply
// stricter rules of their own before calling the kernel.)
struct ScanParams {
  int stat;          // 0 = iHS / XP-EHH, 1 = nSL / XP-nSL, 2 = iHH12
  bool phased;       // phased haplotypes, or unphased multilocus genotypes
                     // (iHH12: phased only)
  double cutoff;     // EHH cutoff, used as given by every statistic: it is
                     // the caller who sets it to 0 for nSL, as selscan does
                     // (not for XP-nSL, which stops when the pooled EHH
                     // reaches the cutoff)
  double max_extend; // maximum extension from the core, in bp (stat 0, 2)
                     // or in loci (stat 1). <= 0 means the whole chromosome:
                     // in bp, as selscan, a limit equal to its span (no
                     // limit, except that a core at one end whose extension
                     // reaches the other end gets ST_OK, not ST_EDGE); in
                     // loci, no limit
  double gap_scale;  // in bp: the distance between consecutive loci g bp
                     // apart is multiplied by min(1, gap_scale / g)
  double max_gap;    // in bp: a core whose extension reaches a gap larger
                     // than max_gap is skipped (ST_GAP)
  bool trunc_ok;     // integrate up to the end of the chromosome, rather
                     // than skip the core (ST_EDGE)
  bool alt;          // homozygosity as the sum of squared frequencies
                     // (ignored for iHH12)
  double maf;        // unphased iHS and nSL only: the "too many hets" rule
                     // (ST_HETS); ignored otherwise
  bool xp;           // cross-population statistic
  int min_chunk = 2000; // minimum loci per parallel chunk of a sweep
  int pack_min = 1 << 15; // phased data: fewest haplotypes from which the
                          // PBWT update reads their alleles from one bit
                          // each rather than one byte (faster once the
                          // bytes no longer fit in the first level cache;
                          // the results are the same)
};

// One task: one chromosome for one population (or, for XP statistics, for a
// pair of populations). validate_tasks() refuses (VAL_POSITIONS) positions
// pos that are not finite or that decrease, and likewise for gpos, except
// for nSL and XP-nSL (stat 1), which do not use it.
struct ScanTask {
  std::vector<size_t> rows;   // 0-based rows (individuals) of the genotype matrix
  std::vector<int> pop;       // XP only: population (0 or 1) of each row.
                              // Population 0 is the numerator of the score
                              // (as pop_a in tidygensel): its ihh is the
                              // first value (see values_per_direction())
  std::vector<size_t> cols;   // 0-based columns (loci) of one chromosome, in order
  std::vector<double> pos;    // physical position of each locus, in bp (for
                              // gaps, gap scaling and max_extend)
  std::vector<double> gpos;   // position for the distances of iHS, XP-EHH and
                              // iHH12: genetic, or physical (e.g. in Mb, as
                              // selscan's --pmap). Ignored by nSL and XP-nSL
                              // (stat 1), whose distance is 1 per locus
  std::vector<int> is_core;   // whether each locus is a core (non-zero: yes;
                              // see "Core loci" below)
  double* out = nullptr;      // n_loci x (2 * values_per_direction) column-major,
                              // preallocated by the caller (filled with NaN);
                              // written only where the status is ST_OK
  int* status = nullptr;      // n_loci x 2 column-major (downstream, upstream),
                              // preallocated by the caller (filled with 0);
                              // written only at the cores that segregate
  int error = 0;              // set by run_scan(): 1 if a missing genotype was
                              // met, 0 otherwise
};

// Several statistics in one scan. The statistics of a scan share the
// decoding of the genotypes and the PBWT of each sweep, and each writes its
// own outputs: one ScanOutput per statistic (laid out as ScanTask::out and
// ScanTask::status, with values_per_direction() of its own ScanParams).
// All the statistics of a scan use the same tasks (rows, loci and cores),
// so the caller groups them by what decides those (e.g. the maf of the
// retained loci) and runs one scan per group.
struct ScanOutput {
  double* out = nullptr;
  int* status = nullptr;
};

// One task of a scan of several statistics: as ScanTask, with outputs[k]
// the outputs of statistic k (the k-th ScanParams given to run_scan())
struct MultiScanTask {
  std::vector<size_t> rows;
  std::vector<int> pop;
  std::vector<size_t> cols;
  std::vector<double> pos;
  std::vector<double> gpos;   // ignored only if every statistic is nSL or
                              // XP-nSL (stat 1)
  std::vector<int> is_core;
  std::vector<ScanOutput> outputs;
  int error = 0;
};

// Core loci. The caller chooses the cores (tidygensel and gensel: loci with
// a minor allele frequency > 0 and >= maf in the sample of the task; for XP,
// loci that segregate in the pooled sample). The kernel processes only the
// cores that segregate, and skips the others, leaving their status at 0
// (ST_NOT_CORE) in both directions:
// - iHS, nSL, iHH12: the core must carry both alleles in the sample of the
//   task (unphased: not all individuals homozygous for the same allele). An
//   all-heterozygous unphased core carries both alleles: it gets ST_HETS
//   if maf > 0 (as any core where the fraction of heterozygotes is above
//   1 - maf), and ST_TOO_FEW if maf = 0 (it has no homozygous individual);
// - XP-EHH, XP-nSL: the core must segregate in the pooled sample of the two
//   populations: phased, both alleles present; unphased, at least two
//   genotypes present (so an all-heterozygous core is skipped).
// Neither front end passes cores that the kernel skips (except, for
// unphased XP data, all-heterozygous cores).

// The genotypes: column-major bytes, one column per locus, one row per
// individual; the byte of individual i at locus j is base[nrow * j + i].
// The matrix is only read, and only at the rows and columns of the tasks.
struct GenotypeMatrix {
  const unsigned char* base;
  size_t nrow;
  size_t ncol;
};

// Decoding of each byte value. Bytes whose entry is -1 are missing (or
// invalid) and stop the sweeps of their task with an error (see
// run_scan()).
//
// hap1/hap2 are used for phased data (ScanParams::phased, always the case
// for iHH12), dosage for unphased data; the kernel reads only the tables
// that are used, so the other need not be filled. The encoding
// used by tidypopgen and tidygensel (see R/phased.R) is
//   byte 0 = 0|0, 1 = 0|1, 2 = 1|1, 3 = missing, 4 = 1|0,
// i.e. hap1 = {0, 0, 1, -1, 1, -1 ...}, hap2 = {0, 1, 1, -1, 0, -1 ...} and
// dosage = {0, 1, 2, -1, 1, -1 ...}, but any other byte encoding works, as
// long as the tables agree with the bytes of the matrix. Values outside
// 0..1 (haplotypes) or 0..2 (dosages) are treated as missing.
struct ByteCode {
  int hap1[256], hap2[256]; // phased: allele (0/1) of each haplotype
  int dosage[256];          // unphased: dosage (0/1/2)
};

// The genotypes packed two bits per individual (gensel stores them so, in a
// quarter of the memory of the bytes): column j is the words_per_col 64-bit
// words at base + j * words_per_col, and bits 2i and 2i + 1 of a column
// (bit b is bit b % 64 of word b / 64) are the two alleles (0 or 1) of row
// i: phased data, those of its first and second haplotype; unphased data,
// any order (the dosage is their sum). Missing genotypes: missing_index[j]
// is -1 if column j has none, otherwise the index k (0 <= k < n_masks) of
// its missing mask, the mask words (nrow + 63) / 64 at missing + k * mask
// words, in which bit i set means that the genotype of row i is missing
// (its two bits are then not read). missing_index may be null when no
// column has a missing genotype. As with the -1 entries of ByteCode, a
// missing genotype at a row and column of a task stops the sweeps of that
// task with an error (see run_scan()); elsewhere it is never read. The
// matrix is only read, and only at the rows and columns of the tasks.
struct PackedGenotypeMatrix {
  const uint64_t* base = nullptr;
  size_t nrow = 0;
  size_t ncol = 0;
  size_t words_per_col = 0;           // at least (2 * nrow + 63) / 64
  const int64_t* missing_index = nullptr; // ncol entries, or null
  const uint64_t* missing = nullptr;  // n_masks masks
  size_t n_masks = 0;
};

// Number of values written per locus and per direction: 2 for XP (one per
// population), 1 for iHH12, 2 for phased and 4 for unphased iHS/nSL. The
// values of a task are out[(dir * values_per_direction + k) * n_loci + s]
// for locus s, direction dir (0 = downstream, towards lower positions;
// 1 = upstream, towards higher positions).
// Single population, phased: ihh of the derived and of the ancestral allele;
// unphased: ihh of the homozygous derived, homozygous ancestral,
// non derived and non ancestral genotypes; XP: ihh of population 0 (the
// numerator: XP-EHH and XP-nSL are log10(ihh_0 / ihh_1), each ihh summed
// over both directions) and of population 1; iHH12: ihh12. The values of a
// locus in a direction are written only if its status there is ST_OK; the
// others keep the caller's value (NaN). The scores themselves (and how the
// two directions are combined) are left to the caller.
int values_per_direction(const ScanParams& p);

// Result of validate_tasks()
enum ValidationStatus {
  VAL_OK = 0,
  VAL_LENGTHS = 1,   // pos, gpos or is_core do not have one value per locus,
                     // or a task has too many rows (more than INT_MAX / 2 - 1)
                     // or loci (more than INT_MAX / (2 *
                     // values_per_direction(p)))
  VAL_ROW_RANGE = 2, // a row index is outside the matrix
  VAL_COL_RANGE = 3, // a column index is outside the matrix
  VAL_POP = 4,       // XP: pop is not one value of 0 or 1 per row
  VAL_OUTPUT = 5,    // out or status is null for a task with loci (or a
                     // MultiScanTask does not have one output per
                     // statistic)
  VAL_PARAMS = 6,    // stat is not 0, 1 or 2, iHH12 (stat 2) is asked for
                     // unphased data or as a cross-population statistic, or
                     // a numeric parameter is out of range (see ScanParams);
                     // or the statistics of a scan disagree on phased or xp,
                     // or there are none
  VAL_POSITIONS = 7, // pos (or, unless stat is 1, gpos) is not finite or
                     // decreases within a task
  VAL_MATRIX = 8     // a PackedGenotypeMatrix whose words_per_col is too
                     // small for nrow, whose base is null (with rows and
                     // columns), or whose missing_index names a mask
                     // beyond n_masks (or is set without missing)
};

// Check the tasks against the matrix and the parameters, without touching
// the genotypes. Returns VAL_OK, or one of the codes above for the first
// problem found; message (if not null) gets a description of it, and
// task_index (if not null) the 0-based index of the offending task.
int validate_tasks(const GenotypeMatrix& g, const std::vector<ScanTask>& tasks,
                   const ScanParams& p, std::string* message = nullptr,
                   int* task_index = nullptr);

// Run all the tasks (two sweeps each, in parallel with n_cores threads).
// Each task writes only into its own out and status arrays, which the
// caller allocates (values: NaN, status: 0, i.e. ST_NOT_CORE).
//
// n_cores (values below 1 mean 1): with OpenMP 3.0 or later, the sweeps
// run as OpenMP tasks on n_cores threads, and when there are fewer than
// 2 * n_cores sweeps each is also split into chunks of at least
// ScanParams::min_chunk loci. With an older OpenMP (e.g. the default
// /openmp of MSVC, OpenMP 2.0), the sweeps run in a parallel loop on
// n_cores threads, without chunks (so at most 2 * tasks.size() threads
// work, and min_chunk is not used). Without OpenMP, n_cores is ignored and
// the sweeps run one after the other. The results are the same in all
// cases.
//
// Returns 0 if all went well, or the 1-based index of the first task where a
// missing genotype was found. ScanTask::error is reset to 0 for every task
// when the work starts, and set to 1 for each task where a missing genotype
// was found (the sweeps of that task stop there, so its outputs are
// incomplete; the other tasks are not affected). Throws
// std::invalid_argument if validate_tasks() fails (before any work is
// started, and before error is reset); any other exception raised inside
// the parallel region (e.g. std::bad_alloc) is caught there and rethrown
// from here, once the region has finished (the outputs are then incomplete,
// and every error is 0).
//
// Reentrancy: the kernel has no global or static state (beyond constants,
// and an OpenMP critical section taken only when an exception is caught),
// so run_scan() and validate_tasks() can run concurrently in several
// threads, as long as they do not share tasks or outputs (the matrix and
// the byte code are only read). Called from inside an OpenMP parallel
// region, run_scan() opens a nested region, which runs on a single thread
// unless nested parallelism is enabled.
int run_scan(const GenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, const ByteCode& code, int n_cores);

// Several statistics in one scan (see MultiScanTask): ps[k] are the
// parameters of statistic k, whose outputs are outputs[k] of each task.
// The statistics must agree on phased and xp (VAL_PARAMS otherwise), and
// each must pass the checks of its own parameters; the same statistic can
// appear several times (e.g. with two cutoffs). min_chunk and pack_min are
// taken from ps[0]. The results of each statistic are the same as those of
// a scan of that statistic alone.
int validate_tasks(const GenotypeMatrix& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps,
                   std::string* message = nullptr, int* task_index = nullptr);
int run_scan(const GenotypeMatrix& g, std::vector<MultiScanTask>& tasks,
             const std::vector<ScanParams>& ps, const ByteCode& code,
             int n_cores);

// The vector paths of the kernel, for tests that compare them. level -1
// (the default) uses the best the CPU supports; 0 the portable scalar code;
// 1 at most SSE2; 2 at most AVX2 (detected at run time on x86-64 with GCC
// or Clang). idx32 makes the curve builders use their 32-bit index arrays,
// which otherwise serve only more than 65,534 kept edges. All paths give
// identical results. Not thread-safe: call it between scans, never during
// one. Returns the level now in use (the one asked for, capped by what the
// CPU and the build support).
int set_simd_level(int level, bool idx32 = false);

// The same scans on packed genotypes (PackedGenotypeMatrix): the tasks, the
// parameters, the checks (plus VAL_MATRIX), the errors and the results are
// those of the scans on bytes above, for genotypes with the same alleles
// (no ByteCode: the meaning of the bits is fixed). The PBWT reads the
// alleles from the bits, without decoding bytes; a task whose rows are
// consecutive reads one contiguous range of bits of each column.
int validate_tasks(const PackedGenotypeMatrix& g,
                   const std::vector<ScanTask>& tasks, const ScanParams& p,
                   std::string* message = nullptr, int* task_index = nullptr);
int run_scan(const PackedGenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, int n_cores);
int validate_tasks(const PackedGenotypeMatrix& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps,
                   std::string* message = nullptr, int* task_index = nullptr);
int run_scan(const PackedGenotypeMatrix& g,
             std::vector<MultiScanTask>& tasks,
             const std::vector<ScanParams>& ps, int n_cores);

} // namespace ehh

#endif // EHH_CORE_H
