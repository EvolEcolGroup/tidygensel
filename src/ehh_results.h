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
//   - the statuses of the loci in the outputs, and how the statuses of the
//     two directions are combined.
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

#include "ehh_core.h"

namespace ehh {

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

} // namespace ehh

#endif // EHH_RESULTS_H
