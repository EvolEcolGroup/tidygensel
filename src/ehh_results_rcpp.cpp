/******************************************************************************/
// R interface of the code shared with gensel around the kernel
// (ehh_results.h / ehh_results.cpp, pure C++17): thin wrappers that convert
// R objects, allocate the outputs (with NA_REAL as the missing value) and
// turn errors into R errors. The rules themselves are all in
// ehh_results.cpp (see src/README.md).
/******************************************************************************/

#include <Rcpp.h>

#include "ehh_results.h"

using namespace Rcpp;

//' Labels of the locus statuses (internal)
//'
//' @returns the labels of the status codes 0, 1, ... (ehh::LocusStatus)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
CharacterVector ehh_status_labels_cpp() {
  CharacterVector out(ehh::n_locus_status);
  for (int i = 0; i < ehh::n_locus_status; i++) {
    out[i] = ehh::locus_status_label(i);
  }
  return out;
}

//' Combine the statuses of the two directions (internal)
//'
//' @param status integer matrix of the kernel's statuses (downstream,
//'   upstream), one row per locus
//' @param values_ok logical, whether the values of each locus give a score
//' @returns the status code of each locus (ehh::combine_status())
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
IntegerVector ehh_combine_status_cpp(IntegerMatrix status,
                                     LogicalVector values_ok) {
  R_xlen_t n = status.nrow();
  if (status.ncol() != 2 || values_ok.size() != n) {
    stop("ehh_combine_status_cpp: inconsistent dimensions");
  }
  IntegerVector out(no_init(n));
  for (R_xlen_t i = 0; i < n; i++) {
    out[i] = ehh::combine_status(status[i], status[n + i], values_ok[i] != 0);
  }
  return out;
}
