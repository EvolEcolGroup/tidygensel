/******************************************************************************/
// From the integrals of the kernel to the results of a scan, shared by
// tidygensel and gensel. Pure C++17: see ehh_results.h, which documents
// every function, and src/README.md.
/******************************************************************************/

#include "ehh_results.h"

namespace ehh {

/******************************************************************************/
// Statuses of the loci
/******************************************************************************/

const char* locus_status_label(int status) {
  // in code order (LocusStatus)
  static const char* const labels[] = {
    "not_core", "ok", "edge", "gap", "hets", "zero_ihh"};
  static_assert(sizeof(labels) / sizeof(labels[0]) == n_locus_status,
                "one label per locus status");
  if (status < 0 || status >= n_locus_status) return nullptr;
  return labels[status];
}

int combine_status(int st_down, int st_up, bool values_ok) {
  if (st_down == ST_NOT_CORE && st_up == ST_NOT_CORE) return LS_NOT_CORE;
  int reason = (st_down > ST_OK) ? st_down : ((st_up > ST_OK) ? st_up : ST_OK);
  if (reason == ST_OK && !values_ok) return LS_ZERO_IHH;
  return reason;
}

} // namespace ehh
