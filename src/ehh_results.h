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
//   - the statistics (ehh::Statistic);
//   - the statuses of the loci in the outputs, and how the statuses of the
//     two directions are combined;
//   - the output columns of each statistic, and the result of a locus (its
//     integrals, log ratios, score and status) from the kernel's values of
//     its two directions.
//
// None of these functions uses global or static state (beyond constant
// tables), so they can be called concurrently from several threads. None of
// them is parallel. Missing values: the functions that write doubles take
// the value that stands for "missing" from the caller (`na`: NA_REAL in R,
// a quiet NaN in gensel), and write exactly that value.
//
// The definitions of the statistics follow selscan (see DECISIONS.md); how
// the two programs use this file is described in dev/implementation.md,
// section 3.
/******************************************************************************/

#ifndef EHH_RESULTS_H
#define EHH_RESULTS_H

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
  // (statuses given by combine_status() only, after the kernel's)
  LS_ZERO_IHH                // scanned, but an integral is zero, so there is
                             // no score (iHS, nSL, XP-EHH and XP-nSL; iHH12
                             // has no such check)
};

// the last (largest) status code of the kernel
constexpr int last_kernel_status = ST_HETS;
// number of locus statuses (their codes are 0 to n_locus_status - 1)
constexpr int n_locus_status = LS_ZERO_IHH + 1;

// the kernel's codes are 0, 1, ..., last_kernel_status, and so are the
// locus statuses tied to them; the others follow
static_assert(int(ST_NOT_CORE) == 0 && int(ST_OK) == 1 &&
                int(ST_EDGE) == 2 && int(ST_GAP) == 3 && int(ST_HETS) == 4 &&
                int(ST_HETS) == last_kernel_status,
              "the kernel's status codes must be 0 to last_kernel_status, "
              "each with a locus status");
static_assert(int(LS_ZERO_IHH) == last_kernel_status + 1,
              "the statuses of combine_status() follow the kernel's");

// Label of a locus status, as in the outputs: "not_core", "ok", "edge",
// "gap", "hets", "zero_ihh" for codes 0 to n_locus_status - 1, in that
// order; nullptr for any other value.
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
// The rules (as selscan's): a locus is scanned if both statuses are ST_OK,
// and every value is then `na` unless it is scanned. Each integral is the
// sum of its two directions, and the detailed values are those of the
// kernel. The score is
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

} // namespace ehh

#endif // EHH_RESULTS_H
