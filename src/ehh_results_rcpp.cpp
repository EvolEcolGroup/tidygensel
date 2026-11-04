/******************************************************************************/
// R interface of the code shared with gensel around the kernel
// (ehh_results.h / ehh_results.cpp, pure C++17): thin wrappers that convert
// R objects, allocate the outputs (with NA_REAL as the missing value) and
// turn errors into R errors. The rules themselves are all in
// ehh_results.cpp (see src/README.md).
/******************************************************************************/

#include <Rcpp.h>
#include <string>
#include <vector>

#include "ehh_results.h"

using namespace Rcpp;

namespace {

ehh::Statistic get_statistic(const std::string& name) {
  ehh::Statistic s;
  if (!ehh::statistic_from_name(name, &s)) {
    stop("unknown statistic \"%s\"", name.c_str());
  }
  return s;
}

} // namespace

//' Results of the loci of a scan (internal)
//'
//' The scores and statuses of all the loci of one group (or of the pair of
//' groups of an XP scan) from the kernel's results of its tasks, with
//' ehh::locus_result().
//'
//' @param res the results of the tasks of the group (elements of the value
//'   of ehh_scan_cpp(): lists with elements values and status)
//' @param task_loci for each task, the (1-based) indices of its loci among
//'   the n_loci loci of the output
//' @param n_loci the number of loci (rows) of the output
//' @param stat the name of the statistic (ehh::statistic_name())
//' @param phased whether the statistic is phased
//' @param freqs list of the frequency columns (one per name of
//'   ehh::freq_columns()), returned unchanged
//' @param detailed whether to add the detailed columns
//' @returns a named list of the columns of the output after name,
//'   chromosome and position (ehh_results.h), except the standardised
//'   score, with the status as integer codes (ehh::LocusStatus)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_results_cpp(List res, List task_loci, double n_loci, std::string stat,
                     bool phased, List freqs, bool detailed) {
  const ehh::Statistic s = get_statistic(stat);
  const int ni = ehh::n_integrals(s, phased);
  const int nv = ehh::n_value_columns(s, phased);
  const int nd = detailed ? 2 * ni : 0;
  const std::vector<std::string> fnames = ehh::freq_columns(s);
  const std::vector<std::string> vnames = ehh::value_columns(s, phased);
  const std::vector<std::string> dnames = ehh::detailed_columns(s, phased);
  if (!(n_loci >= 0 && n_loci <= R_XLEN_T_MAX)) stop("invalid n_loci");
  const R_xlen_t n = static_cast<R_xlen_t>(n_loci);
  if (freqs.size() != static_cast<R_xlen_t>(fnames.size()) ||
      res.size() != task_loci.size() ||
      static_cast<int>(vnames.size()) != nv) {
    stop("ehh_results_cpp: inconsistent arguments");
  }

  // the output columns
  std::vector<NumericVector> vcol, dcol;
  std::vector<double*> vp(nv), dp(nd);
  for (int c = 0; c < nv; c++) {
    vcol.push_back(NumericVector(no_init(n)));
    vp[c] = vcol[c].begin();
  }
  for (int c = 0; c < nd; c++) {
    dcol.push_back(NumericVector(no_init(n)));
    dp[c] = dcol[c].begin();
  }
  IntegerVector status(no_init(n));
  int* sp = status.begin();

  std::vector<double> v(nv), d(2 * ni), down(ni), up(ni);
  // every locus is first a locus that is not a core (not in any task)
  int st = ehh::locus_result(s, phased, nullptr, nullptr, ehh::ST_NOT_CORE,
                             ehh::ST_NOT_CORE, NA_REAL, v.data(), d.data());
  for (R_xlen_t i = 0; i < n; i++) {
    for (int c = 0; c < nv; c++) vp[c][i] = v[c];
    for (int c = 0; c < nd; c++) dp[c][i] = d[c];
    sp[i] = st;
  }
  // then the loci of each task
  for (R_xlen_t t = 0; t < res.size(); t++) {
    List r = res[t];
    NumericMatrix vals = r["values"];
    IntegerMatrix kst = r["status"];
    IntegerVector li = task_loci[t];
    const R_xlen_t m = li.size();
    if (vals.nrow() != m || vals.ncol() != 2 * ni || kst.nrow() != m ||
        kst.ncol() != 2) {
      stop("ehh_results_cpp: the results of task %d do not match its loci",
           static_cast<int>(t + 1));
    }
    const double* pv = vals.begin();
    const int* ps = kst.begin();
    for (R_xlen_t j = 0; j < m; j++) {
      const int l = li[j];
      if (l == NA_INTEGER || l < 1 || l > n) {
        stop("ehh_results_cpp: locus index out of bounds");
      }
      const R_xlen_t i = l - 1;
      for (int k = 0; k < ni; k++) {
        down[k] = pv[k * m + j];
        up[k] = pv[(ni + k) * m + j];
      }
      sp[i] = ehh::locus_result(s, phased, down.data(), up.data(), ps[j],
                                ps[m + j], NA_REAL, v.data(), d.data());
      for (int c = 0; c < nv; c++) vp[c][i] = v[c];
      for (int c = 0; c < nd; c++) dp[c][i] = d[c];
    }
  }

  // the columns, in order
  const R_xlen_t nf = freqs.size();
  List out(nf + nv + 1 + nd);
  CharacterVector names(out.size());
  R_xlen_t k = 0;
  for (R_xlen_t c = 0; c < nf; c++, k++) {
    out[k] = freqs[c];
    names[k] = fnames[c];
  }
  for (int c = 0; c < nv; c++, k++) {
    out[k] = vcol[c];
    names[k] = vnames[c];
  }
  out[k] = status;
  names[k++] = "status";
  for (int c = 0; c < nd; c++, k++) {
    out[k] = dcol[c];
    names[k] = dnames[c];
  }
  out.names() = names;
  return out;
}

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
