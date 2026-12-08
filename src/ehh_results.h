/******************************************************************************/
// From the integrals of the kernel to the results of a scan: public
// interface of the code that tidygensel and gensel share around the kernel.
//
// THIS HEADER AND ehh_results.cpp MUST STAY FREE OF R DEPENDENCIES, under
// the same rules as ehh_core.h: only the C++17 standard library, no Rcpp, no
// R headers, no R NA constants. They are compiled unchanged by the R package
// (whose thin wrappers are in src/ehh_results_rcpp.cpp) and by the
// standalone program gensel, so that the rules below are written once.
//
// The kernel (ehh_core.h) returns, for each core and each direction, only
// integrals and a status (ehh::ScanStatus). This file holds what both
// programs do around it:
//   - the statistics (ehh::Statistic), and the kernel's parameters of each
//     (ehh::scan_params());
//   - which loci are used to build haplotypes and which are cores
//     (ehh::locus_role());
//   - the statuses of the loci in the outputs, and how the statuses of the
//     two directions are combined;
//   - the output columns of each statistic, and the result of a locus (its
//     integrals, log ratios, score and status) from the kernel's values of
//     its two directions;
//   - the standardisation of the scores (within frequency bins, or
//     genome-wide).
//
// None of these functions uses global or static state (beyond constant
// tables), so they can be called concurrently from several threads. None of
// them is parallel. Missing values: the functions that write doubles take
// the value that stands for "missing" from the caller (`na`: NA_REAL in R,
// a quiet NaN in gensel), and write exactly that value.
//
// The definitions of the statistics follow selscan (see
// dev_notes/decisions.md); how the two programs use this file is described
// in dev_notes/implementation.md, section 3.
/******************************************************************************/

#ifndef EHH_RESULTS_H
#define EHH_RESULTS_H

#include <cstddef>
#include <string>
#include <vector>

#include "ehh_core.h"

namespace ehh {

/******************************************************************************/
// Statistics
/******************************************************************************/

// The statistics. The kernel knows them as ScanParams::stat (0, 1 or 2)
// plus ScanParams::xp; each of them can be phased or unphased, except iHH12
// (phased only).
enum class Statistic { IHS, NSL, IHH12, XPEHH, XPNSL };

// Name of a statistic: "ihs", "nsl", "ihh12", "xpehh" or "xpnsl" (the name
// of its score column, and of the statistic in tidygensel's R code).
const char* statistic_name(Statistic s);

// The statistic with that name (as statistic_name()): returns false, and
// leaves *s unchanged, if there is none.
bool statistic_from_name(const std::string& name, Statistic* s);

// cross-population statistic (XP-EHH, XP-nSL)
bool is_xp(Statistic s);

// number of populations of a statistic: 2 for XP-EHH and XP-nSL (pop_a
// and pop_b, i.e. populations 0 and 1 of ScanTask::pop), 1 otherwise
int n_populations(Statistic s);

/******************************************************************************/
// Parameters of the kernel
/******************************************************************************/

// The choices of the user that reach the kernel (tidygensel's arguments,
// gensel's options). Set every field: the zeros below are not defaults of
// either program, whose defaults are their own (min_chunk's is that of
// ScanParams). The ranges are checked by the callers (both are stricter
// than validate_tasks()).
struct ScanOptions {
  double maf = 0;        // minimum minor allele frequency (iHS, nSL, iHH12;
                         // the kernel uses it for the "hets" rule of
                         // unphased iHS and nSL)
  double cutoff = 0;     // EHH cutoff (not used by nSL)
  double max_extend = 0; // in bp (iHS, XP-EHH, iHH12) or in loci (nSL,
                         // XP-nSL); <= 0 for no limit (see ScanParams)
  double gap_scale = 0;  // in bp
  double max_gap = 0;    // in bp
  bool trunc_ok = false;
  bool alt = false;      // not used by iHH12
  int min_chunk = 2000;  // minimum loci per parallel chunk of a sweep
};

// The kernel's parameters for statistic s (phased or not), with the fixed
// settings of each statistic, as selscan's:
//   - nSL: cutoff = 0, so that EHH is integrated until all haplotypes are
//     distinct (XP-nSL keeps the cutoff, applied to the pooled EHH);
//   - XP-EHH and XP-nSL: maf = 0 (they have no maf: see locus_role());
//   - iHH12: phased = true (it is only defined for phased data: the callers
//     refuse unphased data, or use phased statistics) and alt = false.
// stat (0 for iHS and XP-EHH, 1 for nSL and XP-nSL, 2 for iHH12) and xp
// are set from s; the other fields are copied from o.
ScanParams scan_params(Statistic s, bool phased, const ScanOptions& o);

/******************************************************************************/
// Loci used to build haplotypes, and cores
/******************************************************************************/

// Minor allele frequency from allele counts, min(n_alt, n_valid - n_alt) /
// n_valid (NaN if n_valid is 0). It is computed from the counts, rather
// than as min(f, 1 - f), so that a frequency equal to maf is compared
// exactly (a locus at maf is kept, as in selscan v3).
double minor_allele_freq(double n_alt, double n_valid);

// The role of a locus in a scan, from its allele counts:
//   retained: used to build haplotypes (it must then have no missing
//     genotype in the individuals of the task: the callers check it, and
//     the kernel stops on a missing genotype);
//   core: a score is computed there (a core is always retained).
struct LocusRole {
  bool retained;
  bool core;
};

// The role of a locus for statistic s. n_alt and n_valid hold the numbers
// of alternate and of valid (non-missing) alleles of the locus in each
// population (n_populations(s) values: the population of the task, or
// populations 0 and 1 for XP), and m = minor_allele_freq() of each:
//   - iHS, nSL, iHH12: retained if m >= maf, or always if keep_low_freq
//     (selscan's --keep-low-freq, with which selscan v3.1.0 also keeps the
//     loci that do not segregate in the sample); a core if retained, m > 0
//     and m >= maf. A locus without valid alleles (m is NaN) is neither,
//     unless keep_low_freq makes it retained;
//   - XP-EHH, XP-nSL: retained, and a core, if it segregates in the two
//     populations pooled: 0 < n_alt[0] + n_alt[1] < n_valid[0] +
//     n_valid[1]. Loci that do not segregate in the pooled sample split no
//     haplotypes, but would count in XP-nSL's distance and change the gap
//     scaling: they are not used, as in selscan v3.1.0 (v2.0 and v3.0.1
//     kept them). maf and keep_low_freq are not used.
// (The kernel itself skips the cores that do not segregate in the sample
// of their task: see "Core loci" in ehh_core.h.)
LocusRole locus_role(Statistic s, const double* n_alt, const double* n_valid,
                     double maf, bool keep_low_freq);

/******************************************************************************/
// Statuses of the loci
/******************************************************************************/

// Status of a locus in the outputs (the `status` column of tidygensel and
// gensel), as a code from 0 to n_locus_status - 1. The codes are those of
// the kernel's statuses of a direction (ehh::ScanStatus, which run from 0 to
// last_kernel_status without gaps), followed by the statuses that only
// combine_status() gives (LS_ZERO_IHH), whose codes follow the last kernel
// status.
//
// To add a kernel status: add its LS_ value (equal to its ST_ code) before
// LS_ZERO_IHH, update last_kernel_status and the static_assert below, and
// add its label in locus_status_label() (ehh_results.cpp), in code order.
// LS_ZERO_IHH and n_locus_status follow by themselves. The R package takes
// its labels, in code order, from locus_status_label().
enum LocusStatus {
  LS_NOT_CORE = ST_NOT_CORE, // not a core (not used to build haplotypes,
                             // below maf, or not segregating)
  LS_OK = ST_OK,             // scored
  LS_EDGE = ST_EDGE,         // the end of the chromosome was reached before
                             // EHH decayed (and trunc_ok is false)
  LS_GAP = ST_GAP,           // a gap larger than max_gap was reached before
                             // EHH decayed
  LS_HETS = ST_HETS,         // unphased iHS and nSL: too many heterozygotes
                             // at the core
  LS_TOO_FEW = ST_TOO_FEW,   // iHS, nSL: fewer than 2 (1 with alt)
                             // haplotypes, or homozygous individuals, carry
                             // the derived or the ancestral allele, so that
                             // their EHH is undefined; XP: a population has
                             // fewer than 2 (1) haplotypes (ehh_core.h)
  // (statuses given by combine_status() only, after the kernel's)
  LS_ZERO_IHH                // scanned, but an integral is zero, so there is
                             // no score (iHS, nSL, XP-EHH and XP-nSL; iHH12
                             // has no such check)
};

// the last (largest) status code of the kernel
constexpr int last_kernel_status = ST_TOO_FEW;
// number of locus statuses (their codes are 0 to n_locus_status - 1)
constexpr int n_locus_status = LS_ZERO_IHH + 1;

// the kernel's codes are 0, 1, ..., last_kernel_status, and so are the
// locus statuses tied to them; the others follow
static_assert(int(ST_NOT_CORE) == 0 && int(ST_OK) == 1 &&
                int(ST_EDGE) == 2 && int(ST_GAP) == 3 && int(ST_HETS) == 4 &&
                int(ST_TOO_FEW) == 5 && int(ST_TOO_FEW) == last_kernel_status,
              "the kernel's status codes must be 0 to last_kernel_status, "
              "each with a locus status");
static_assert(int(LS_ZERO_IHH) == last_kernel_status + 1,
              "the statuses of combine_status() follow the kernel's");

// Label of a locus status, as in the outputs: "not_core", "ok", "edge",
// "gap", "hets", "too_few", "zero_ihh" for codes 0 to n_locus_status - 1,
// in that order; nullptr for any other value.
const char* locus_status_label(int status);

// Status of a locus from the kernel's statuses of its two directions
// (st_down, st_up: the two columns of ScanTask::status) and from whether
// its values give a score (values_ok; see locus_result()):
//   - LS_NOT_CORE if both are ST_NOT_CORE;
//   - otherwise the first reason to skip the core, downstream first (as in
//     selscan): st_down if it is above ST_OK, else st_up if it is above
//     ST_OK;
//   - otherwise LS_OK, or LS_ZERO_IHH if values_ok is false.
// A status code unknown to locus_status_label() is returned unchanged.
int combine_status(int st_down, int st_up, bool values_ok);

/******************************************************************************/
// Results of a locus
/******************************************************************************/

// The output of a scan has one row per locus, with the columns
//   name, chromosome, position        (the locus; not handled here)
//   freq_columns()                    alternate allele frequencies
//   value_columns()                   locus_result(): integrals, log ratios
//                                     and the unstandardised score (always
//                                     the last value column)
//   std_column()                      the standardised score
//   status                            the label of the LocusStatus
//   detailed_columns()                optional (tidygensel's `detailed =
//                                     TRUE`): the integrals of each
//                                     direction
// (tidygensel adds a first column, `group`, when the data are grouped).
//
// The columns of each statistic (for nSL and XP-nSL, "ihh" becomes "sl"):
//   iHS, nSL, phased:    freq | ihh1 ihh0 ihs
//   iHS, nSL, unphased:  freq | ihh2 ihh0 ihh_not2 ihh_not0 lr2 lr0 ihs
//   XP-EHH, XP-nSL:      freq_a freq_b | ihh_a ihh_b xpehh
//   iHH12:               freq | ihh12
// then <name>_std (e.g. ihs_std, xpnsl_std), status, and the detailed
// columns <integral>_down and <integral>_up for each integral, in the
// order of the integrals (e.g. ihh1_down ihh1_up ihh0_down ihh0_up).
//
// The integrals are, in the kernel's order (see values_per_direction()):
// phased iHS and nSL, those of the haplotypes carrying the alternate (1)
// and the reference (0) allele at the core; unphased, those of the
// individuals homozygous for the alternate (2) and the reference (0) allele,
// and of those not homozygous for the alternate and for the reference
// allele; XP, those of population 0 (pop_a, the numerator) and population
// 1; iHH12, iHH12 itself.

// number of integrals of a locus per direction: values_per_direction() of
// the kernel for this statistic (1 to 4)
int n_integrals(Statistic s, bool phased);
// number of value columns (1 to 7)
int n_value_columns(Statistic s, bool phased);

// names of the columns (see above)
std::vector<std::string> freq_columns(Statistic s);
std::vector<std::string> value_columns(Statistic s, bool phased);
std::string std_column(Statistic s);
std::vector<std::string> detailed_columns(Statistic s, bool phased);

// The result of a locus, from the kernel's results for its two directions:
//   down, up: its values downstream and upstream (n_integrals() each: for
//     row r of a task with n loci, down[k] = out[k * n + r] and
//     up[k] = out[(n_integrals() + k) * n + r]); they are read only if both
//     statuses are ST_OK, and may otherwise be null (e.g. for a locus that
//     is not in any task);
//   st_down, st_up: its kernel statuses (status[r] and status[n + r]);
//   na: the value written for missing values;
//   values: receives n_value_columns() values, in the order of
//     value_columns();
//   detailed: if not null, receives 2 * n_integrals() values, in the order
//     of detailed_columns().
// Returns the status of the locus (LocusStatus, from combine_status()).
//
// The rules (as selscan's): a locus is scanned if both statuses are ST_OK;
// all its values are `na` unless it is scanned. Each integral is the sum of
// its two directions, and the detailed values are those of the kernel. The
// score is
//   - phased iHS and nSL: log10(ihh1 / ihh0);
//   - unphased iHS and nSL: lr2 = log10(ihh2 / ihh_not2) if lr2 > lr0,
//     and -lr0 otherwise, where lr0 = log10(ihh0 / ihh_not0) (Szpiech
//     2024);
//   - XP-EHH and XP-nSL: log10(ihh_a / ihh_b);
//   - iHH12: the integral itself.
// Except for iHH12, a scanned locus has a score (and its log ratios) only
// if all its integrals are > 0; otherwise its status is LS_ZERO_IHH and
// its score and log ratios are `na` (its integrals are kept).
int locus_result(Statistic s, bool phased, const double* down,
                 const double* up, int st_down, int st_up, double na,
                 double* values, double* detailed = nullptr);

/******************************************************************************/
// Standardisation
/******************************************************************************/

// Whether the scores of a statistic are standardised within bins of the
// alternate allele frequency (iHS and nSL, with freq_columns()[0]), or
// genome-wide (XP-EHH, XP-nSL and iHH12: freq = nullptr below; for XP, as
// Rahman et al. 2026, Eq. 15). The standardisation should use all the loci
// of the genome (of a population): all the chromosomes of a scan.
bool standardised_in_bins(Statistic s);

// The frequency bin of a locus (0 to n_bins - 1), or -1 if it has none.
// [0, 1) is split into n_bins bins of equal width, with the thresholds
// t_k = k * (1.0 / n_bins), k = 1..n_bins, computed in double as selscan's
// norm does, so that frequencies on the boundaries fall in the same bins:
// the bin of freq is the number of thresholds at or below it (R's
// findInterval()). -1 if n_bins < 1, if freq is NaN or outside [0, 1], or
// if freq >= t_n (in particular freq = 1, usually: loci where the
// alternate allele is fixed are not standardised).
int frequency_bin(double freq, int n_bins);

// Standardise n scores within frequency bins, as tidygensel's
// standardise_by_freq() and selscan's norm: out[i] = (score[i] - mean) /
// sd, where mean and sd (the sample standard deviation) are those of the
// scores of the bin of locus i (frequency_bin(freq[i], n_bins)).
//   - freq == nullptr: genome-wide, all the loci in a single bin (n_bins is
//     then ignored; note that this is not the same as n_bins = 1 with
//     frequencies, which leaves out the loci with freq >= 1 or NaN);
//   - only finite scores are used; a locus whose score is not finite (NaN
//     or infinite) or whose frequency has no bin gets `na`;
//   - the loci of a bin with fewer than min_n finite scores, or whose
//     scores are all equal, get `na` (min_n need not be a whole number:
//     tidygensel's R function allows any min_n >= 2);
//   - the arithmetic is that of the R function, so the results are the
//     same to the last bit: the sums of a bin are accumulated in double, in
//     the order of the loci; the mean and variance are computed in two
//     passes (sum of the scores / count, then sum of the squared deviations
//     / (count - 1)); the squares are rounded before they are summed (no
//     fused multiply-add).
// out must hold n values and must not overlap score or freq (it is also
// used as scratch space). Returns the number of loci whose output was
// computed (a finite score in a bin that is standardised), i.e. that did
// not get `na` (a computed value is infinite or NaN only if the variance
// of its bin underflows to 0 although its scores differ, e.g. scores of
// 1e-200 and 0). Throws std::invalid_argument if n_bins < 1 and freq is
// not null. Memory: one int per locus, and a few doubles per bin.
std::size_t standardise_by_freq(const double* score, const double* freq,
                                std::size_t n, int n_bins, double min_n,
                                double na, double* out);

// The same on vectors (freq: nullptr, or one frequency per score; throws
// std::invalid_argument if the lengths differ)
std::vector<double> standardise_by_freq(const std::vector<double>& score,
                                        const std::vector<double>* freq,
                                        int n_bins, double min_n, double na);

} // namespace ehh

#endif // EHH_RESULTS_H
