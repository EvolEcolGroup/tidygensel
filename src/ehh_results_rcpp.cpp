/******************************************************************************/
// R interface of the code shared with gensel around the kernel
// (ehh_results.h / ehh_results.cpp, pure C++17): thin wrappers that convert
// R objects, allocate the outputs (with NA_REAL as the missing value) and
// turn errors into R errors. The rules themselves are all in
// ehh_results.cpp (see src/README.md).
/******************************************************************************/

#include <Rcpp.h>
#include <climits>
#include <cstring>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#include "ehh_results.h"
#include "ehh_task_output.h"

using namespace Rcpp;

namespace {

ehh::Statistic get_statistic(const std::string& name) {
  ehh::Statistic s;
  if (!ehh::statistic_from_name(name, &s)) {
    stop("unknown statistic \"%s\"", name.c_str());
  }
  return s;
}

// n_bins as an int (R's checks allow any whole number >= 1, so that a
// value too large for an int is refused here; the R code used before
// failed on it too, when allocating or in tabulate())
int get_n_bins(double n_bins) {
  if (!(n_bins >= 1 && n_bins <= INT_MAX)) {
    stop("`n_bins` should be at most %d", INT_MAX);
  }
  return static_cast<int>(n_bins);
}

// The kernel's outputs of a task, and the loci of the task: pointers into R
// objects or C++ memory, read before any parallel code (no R API is called
// on them afterwards).
struct TaskView {
  const double* values = nullptr; // m x (2 * n_integrals), column-major
  const int* status = nullptr;    // m x 2, column-major
  const int* loci = nullptr;      // the (1-based) indices of the m loci
  R_xlen_t m = 0;
};

// Reads the outputs of a task (an R list with the matrices values and
// status, or an external pointer to an EhhTaskOutput: ehh_scan_cpp(external
// = TRUE)) and its loci; `task` is its 1-based number, for the messages.
TaskView task_view(SEXP rt, SEXP loci, int ni, R_xlen_t task) {
  TaskView v;
  R_xlen_t nr_v, nc_v, nr_s, nc_s;
  if (TYPEOF(rt) == EXTPTRSXP) {
    XPtr<EhhTaskOutput> o(rt);
    if (o.get() == nullptr) stop("ehh_results_cpp: invalid task outputs");
    v.values = o->values.data();
    v.status = o->status.data();
    nr_v = nr_s = static_cast<R_xlen_t>(o->n);
    nc_v = o->ncol;
    nc_s = 2;
  } else {
    List r(rt);
    SEXP vals = r["values"];
    SEXP kst = r["status"];
    if (TYPEOF(vals) != REALSXP || TYPEOF(kst) != INTSXP ||
        !Rf_isMatrix(vals) || !Rf_isMatrix(kst)) {
      stop("ehh_results_cpp: invalid task outputs");
    }
    v.values = REAL(vals);
    v.status = INTEGER(kst);
    nr_v = Rf_nrows(vals);
    nc_v = Rf_ncols(vals);
    nr_s = Rf_nrows(kst);
    nc_s = Rf_ncols(kst);
  }
  if (TYPEOF(loci) != INTSXP) stop("ehh_results_cpp: invalid task loci");
  v.loci = INTEGER(loci);
  v.m = XLENGTH(loci);
  if (nr_v != v.m || nc_v != 2 * ni || nr_s != v.m || nc_s != 2) {
    stop("ehh_results_cpp: the results of task %d do not match its loci",
         static_cast<int>(task));
  }
  return v;
}

// Errors found while filling the results (reported after any parallel code)
enum FillError { FILL_OK = 0, FILL_STATUS = 1, FILL_INDEX = 2 };

// The values, detailed values and status codes (1-based, as the codes of
// the factor) of the n loci of one group, from the outputs of its tasks:
// vp, dp and sp point to the n rows of the group in each column. Pure C++
// (no R API), so that groups can be filled in parallel.
int fill_group(ehh::Statistic s, bool phased, int ni, int nv, int nd,
               const TaskView* tasks, size_t n_tasks, R_xlen_t n,
               double* const* vp, double* const* dp, int* sp) {
  std::vector<double> v(nv), d(2 * ni), down(ni), up(ni);
  int err = FILL_OK;
  // every locus is first a locus that is not a core (not in any task)
  int st = ehh::locus_result(s, phased, nullptr, nullptr, ehh::ST_NOT_CORE,
                             ehh::ST_NOT_CORE, NA_REAL, v.data(), d.data());
  if (st < 0 || st >= ehh::n_locus_status) err = FILL_STATUS;
  // fill each output column contiguously rather than striding across columns
  for (int c = 0; c < nv; c++) std::fill(vp[c], vp[c] + n, v[c]);
  for (int c = 0; c < nd; c++) std::fill(dp[c], dp[c] + n, d[c]);
  std::fill(sp, sp + n, st + 1);
  // then the loci of each task
  for (size_t t = 0; t < n_tasks; t++) {
    const TaskView& tk = tasks[t];
    const R_xlen_t m = tk.m;
    for (R_xlen_t j = 0; j < m; j++) {
      const int l = tk.loci[j];
      if (l == NA_INTEGER || l < 1 || l > n) {
        err = FILL_INDEX;
        continue;
      }
      const R_xlen_t i = l - 1;
      for (int k = 0; k < ni; k++) {
        down[k] = tk.values[k * m + j];
        up[k] = tk.values[(ni + k) * m + j];
      }
      const int code = ehh::locus_result(s, phased, down.data(), up.data(),
                                         tk.status[j], tk.status[m + j],
                                         NA_REAL, v.data(), d.data());
      if (code < 0 || code >= ehh::n_locus_status) err = FILL_STATUS;
      sp[i] = code + 1;
      for (int c = 0; c < nv; c++) vp[c][i] = v[c];
      for (int c = 0; c < nd; c++) dp[c][i] = d[c];
    }
  }
  return err;
}

void stop_fill_error(int err) {
  if (err == FILL_STATUS) stop("ehh_results_cpp: unknown status code");
  if (err == FILL_INDEX) stop("ehh_results_cpp: locus index out of bounds");
}

} // namespace

CharacterVector ehh_status_labels_cpp();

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
//'   ehh::freq_columns()), returned unchanged; the first is used to
//'   standardise the scores of iHS and nSL
//' @param n_bins,min_n the number of frequency bins (iHS and nSL) and the
//'   minimum number of scores in a bin, to standardise the scores
//'   (ehh::standardise_by_freq())
//' @param detailed whether to add the detailed columns
//' @returns a named list of the columns of the output after name,
//'   chromosome and position (ehh_results.h), with the status as a factor
//'   whose levels are the labels of the locus statuses in code order
//'   (ehh::LocusStatus, ehh::locus_status_label())
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_results_cpp(List res, List task_loci, double n_loci, std::string stat,
                     bool phased, List freqs, double n_bins, double min_n,
                     bool detailed) {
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

  // (the status column is a factor: the codes of its levels, 1-based, are
  // the codes of ehh::LocusStatus plus 1)
  std::vector<TaskView> views(res.size());
  for (R_xlen_t t = 0; t < res.size(); t++) {
    views[t] = task_view(res[t], task_loci[t], ni, t + 1);
  }
  stop_fill_error(fill_group(s, phased, ni, nv, nd, views.data(),
                             views.size(), n, vp.data(), dp.data(), sp));

  // the standardised score (the score is the last value column)
  NumericVector std_score(no_init(n));
  const double* fp = nullptr;
  int nb = 1;
  if (ehh::standardised_in_bins(s)) {
    NumericVector f = freqs[0];
    if (f.size() != n) stop("ehh_results_cpp: freq has the wrong length");
    fp = f.begin();
    nb = get_n_bins(n_bins);
  }
  ehh::standardise_by_freq(vp[nv - 1], fp, n, nb, min_n, NA_REAL,
                           std_score.begin());

  // the columns, in order
  const R_xlen_t nf = freqs.size();
  List out(nf + nv + 2 + nd);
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
  out[k] = std_score;
  names[k++] = ehh::std_column(s);
  status.attr("levels") = ehh_status_labels_cpp();
  status.attr("class") = "factor";
  out[k] = status;
  names[k++] = "status";
  for (int c = 0; c < nd; c++, k++) {
    out[k] = dcol[c];
    names[k] = dnames[c];
  }
  out.names() = names;
  return out;
}

//' Results of the loci of a scan of several groups (internal)
//'
//' As ehh_results_cpp() for each group, with the columns of the groups one
//' after the other (the rows of group g are (g - 1) * n_loci + 1 to g *
//' n_loci): the long columns are allocated once and each group fills its
//' rows, the groups in parallel. Building one table per group and binding
//' them in R copied every column twice, in serial code, which took as long
//' as the scan itself with many groups (26 populations of chromosome 19).
//'
//' @param res,task_loci the results and the loci of every task, as in
//'   ehh_results_cpp()
//' @param task_group the (1-based) group of each task
//' @param n_loci the number of loci (rows) of each group
//' @param freqs list of the frequencies of each group (the single frequency
//'   column of the statistic)
//' @param stat,phased,n_bins,min_n,detailed as in ehh_results_cpp()
//' @param n_cores number of threads
//' @returns a named list of columns of n_loci * n_groups rows, as
//'   ehh_results_cpp()
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_results_groups_cpp(List res, List task_loci, IntegerVector task_group,
                            double n_loci, std::string stat, bool phased,
                            List freqs, double n_bins, double min_n,
                            bool detailed, int n_cores) {
  const ehh::Statistic s = get_statistic(stat);
  const int ni = ehh::n_integrals(s, phased);
  const int nv = ehh::n_value_columns(s, phased);
  const int nd = detailed ? 2 * ni : 0;
  const std::vector<std::string> fnames = ehh::freq_columns(s);
  const std::vector<std::string> vnames = ehh::value_columns(s, phased);
  const std::vector<std::string> dnames = ehh::detailed_columns(s, phased);
  const R_xlen_t ng = freqs.size();
  if (!(n_loci >= 0 && n_loci <= R_XLEN_T_MAX)) stop("invalid n_loci");
  const R_xlen_t n = static_cast<R_xlen_t>(n_loci);
  if (fnames.size() != 1 || res.size() != task_loci.size() ||
      res.size() != task_group.size() ||
      static_cast<int>(vnames.size()) != nv || ng < 1) {
    stop("ehh_results_groups_cpp: inconsistent arguments");
  }
  if (static_cast<double>(n) * static_cast<double>(ng) >
      static_cast<double>(R_XLEN_T_MAX)) {
    stop("ehh_results_groups_cpp: too many rows");
  }
  const R_xlen_t n_all = n * ng;

  // the tasks of each group, and the frequencies of the groups
  std::vector<std::vector<TaskView> > views(ng);
  for (R_xlen_t t = 0; t < res.size(); t++) {
    const int g = task_group[t];
    if (g == NA_INTEGER || g < 1 || g > ng) {
      stop("ehh_results_groups_cpp: group out of bounds");
    }
    views[g - 1].push_back(task_view(res[t], task_loci[t], ni, t + 1));
  }
  std::vector<const double*> fp(ng);
  for (R_xlen_t g = 0; g < ng; g++) {
    SEXP f = freqs[g];
    if (TYPEOF(f) != REALSXP || XLENGTH(f) != n) {
      stop("ehh_results_groups_cpp: freq has the wrong length");
    }
    fp[g] = REAL(f);
  }
  const bool binned = ehh::standardised_in_bins(s);
  const int nb = binned ? get_n_bins(n_bins) : 1;

  // the output columns
  NumericVector freq(no_init(n_all)), std_score(no_init(n_all));
  std::vector<NumericVector> vcol, dcol;
  std::vector<double*> vp0(nv), dp0(nd);
  for (int c = 0; c < nv; c++) {
    vcol.push_back(NumericVector(no_init(n_all)));
    vp0[c] = vcol[c].begin();
  }
  for (int c = 0; c < nd; c++) {
    dcol.push_back(NumericVector(no_init(n_all)));
    dp0[c] = dcol[c].begin();
  }
  IntegerVector status(no_init(n_all));
  int* sp0 = status.begin();
  double* freq0 = freq.begin();
  double* std0 = std_score.begin();

  // each group fills its rows (no R API in the loop)
  if (n_cores < 1) n_cores = 1;
  int err = FILL_OK;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_cores) if (n_cores > 1 && ng > 1)
#endif
  for (R_xlen_t g = 0; g < ng; g++) {
    const R_xlen_t off = g * n;
    std::vector<double*> vp(nv), dp(nd);
    for (int c = 0; c < nv; c++) vp[c] = vp0[c] + off;
    for (int c = 0; c < nd; c++) dp[c] = dp0[c] + off;
    int e = fill_group(s, phased, ni, nv, nd, views[g].data(),
                       views[g].size(), n, vp.data(), dp.data(), sp0 + off);
    if (n > 0) {
      std::memcpy(freq0 + off, fp[g], static_cast<size_t>(n) * sizeof(double));
    }
    // the standardised score (the score is the last value column)
    ehh::standardise_by_freq(vp[nv - 1], binned ? fp[g] : nullptr, n, nb,
                             min_n, NA_REAL, std0 + off);
    if (e != FILL_OK) {
#ifdef _OPENMP
#pragma omp critical(ehh_results_groups_error)
#endif
      err = e;
    }
  }
  stop_fill_error(err);

  // the columns, in order
  List out(1 + nv + 2 + nd);
  CharacterVector names(out.size());
  R_xlen_t k = 0;
  out[k] = freq;
  names[k++] = fnames[0];
  for (int c = 0; c < nv; c++, k++) {
    out[k] = vcol[c];
    names[k] = vnames[c];
  }
  out[k] = std_score;
  names[k++] = ehh::std_column(s);
  status.attr("levels") = ehh_status_labels_cpp();
  status.attr("class") = "factor";
  out[k] = status;
  names[k++] = "status";
  for (int c = 0; c < nd; c++, k++) {
    out[k] = dcol[c];
    names[k] = dnames[c];
  }
  out.names() = names;
  return out;
}

//' Repeat a vector several times (internal)
//'
//' As rep(x, times = times), keeping the attributes of factors: the copies
//' of integer, double and logical vectors are made in parallel.
//'
//' @param x an integer (or factor), double, logical or character vector
//' @param times the number of copies
//' @param n_cores number of threads
//' @returns x repeated `times` times
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
SEXP ehh_rep_times_cpp(SEXP x, int times, int n_cores) {
  const R_xlen_t n = XLENGTH(x);
  if (times == NA_INTEGER || times < 0 ||
      static_cast<double>(n) * times > static_cast<double>(R_XLEN_T_MAX)) {
    stop("ehh_rep_times_cpp: invalid times");
  }
  const int type = TYPEOF(x);
  if (type != INTSXP && type != REALSXP && type != LGLSXP && type != STRSXP) {
    stop("ehh_rep_times_cpp: unsupported type");
  }
  Shield<SEXP> out(Rf_allocVector(type, n * times));
  if (type == STRSXP) {
    for (int t = 0; t < times; t++) {
      const R_xlen_t off = static_cast<R_xlen_t>(t) * n;
      for (R_xlen_t i = 0; i < n; i++) {
        SET_STRING_ELT(out, off + i, STRING_ELT(x, i));
      }
    }
  } else if (n > 0) {
    const size_t size = type == REALSXP ? sizeof(double) : sizeof(int);
    // (typed accessors: R 4.6 no longer declares DATAPTR())
    const void* src_p = type == REALSXP ? static_cast<const void*>(REAL(x))
      : type == INTSXP ? static_cast<const void*>(INTEGER(x))
      : static_cast<const void*>(LOGICAL(x));
    void* dst_p = type == REALSXP ? static_cast<void*>(REAL(out))
      : type == INTSXP ? static_cast<void*>(INTEGER(out))
      : static_cast<void*>(LOGICAL(out));
    const char* src = static_cast<const char*>(src_p);
    char* dst = static_cast<char*>(dst_p);
    if (n_cores < 1) n_cores = 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_cores) if (n_cores > 1 && times > 1)
#endif
    for (int t = 0; t < times; t++) {
      std::memcpy(dst + static_cast<size_t>(t) * n * size, src, n * size);
    }
  }
  // (factors: levels and class; names are not kept, as vctrs::vec_rep())
  SEXP levels = Rf_getAttrib(x, R_LevelsSymbol);
  if (!Rf_isNull(levels)) {
    Rf_setAttrib(out, R_LevelsSymbol, levels);
    Rf_setAttrib(out, R_ClassSymbol, Rf_getAttrib(x, R_ClassSymbol));
  }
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

//' Standardise scores within frequency bins (internal)
//'
//' ehh::standardise_by_freq(), for standardise_by_freq(), which checks the
//' arguments.
//'
//' @param score numeric (double or integer) scores
//' @param freq numeric frequencies, or NULL to standardise genome-wide
//' @param n_bins the number of frequency bins (ignored if freq is NULL)
//' @param min_n the minimum number of scores in a bin
//' @returns the standardised scores
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
NumericVector ehh_standardise_cpp(SEXP score, SEXP freq, double n_bins,
                                  double min_n) {
  const bool binned = !Rf_isNull(freq);
  const int nb = binned ? get_n_bins(n_bins) : 1;
  NumericVector x = as<NumericVector>(score);
  NumericVector f;
  if (binned) f = as<NumericVector>(freq);
  const R_xlen_t n = x.size();
  if (binned && f.size() != n) {
    stop("`score` and `freq` should have the same length");
  }
  const double* fp = binned ? f.begin() : nullptr;
  NumericVector out(no_init(n));
  ehh::standardise_by_freq(x.begin(), fp, n, nb, min_n, NA_REAL, out.begin());
  if (TYPEOF(score) == INTSXP) {
    // The sums of integer scores were integer sums in R (rowsum()), which
    // become NA, silently, as soon as a partial sum leaves the range of an
    // int: all the scores of that bin were then NA. Keep it so.
    const int* xi = INTEGER(score);
    std::vector<long long> sum(nb, 0);
    std::vector<char> over(nb, 0);
    bool any_over = false;
    for (R_xlen_t i = 0; i < n; i++) {
      if (xi[i] == NA_INTEGER) continue;
      const int b = binned ? ehh::frequency_bin(fp[i], nb) : 0;
      if (b < 0 || over[b]) continue;
      const long long t = sum[b] + xi[i];
      if (t <= INT_MIN || t > INT_MAX) {
        over[b] = 1;
        any_over = true;
      } else {
        sum[b] = t;
      }
    }
    if (any_over) {
      for (R_xlen_t i = 0; i < n; i++) {
        const int b = binned ? ehh::frequency_bin(fp[i], nb) : 0;
        if (b >= 0 && over[b]) out[i] = NA_REAL;
      }
    }
  }
  return out;
}

//' Retained loci and cores (internal)
//'
//' ehh::locus_role() of each locus.
//'
//' @param stat the name of the statistic (ehh::statistic_name())
//' @param n_alt,n_valid numeric matrices of the numbers of alternate and
//'   valid alleles, one row per locus and one column per group
//' @param cols the (1-based) columns of the population(s) of the scan: one,
//'   or two for XP statistics (pop_a and pop_b)
//' @param maf,keep_low_freq the parameters of the scan (single population
//'   statistics only)
//' @returns a list of two logical vectors, retained and is_core
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_loci_cpp(std::string stat, NumericMatrix n_alt, NumericMatrix n_valid,
                  IntegerVector cols, double maf, bool keep_low_freq) {
  const ehh::Statistic s = get_statistic(stat);
  const int np = ehh::n_populations(s);
  const R_xlen_t n = n_alt.nrow();
  if (cols.size() != np || n_valid.nrow() != n ||
      n_valid.ncol() != n_alt.ncol()) {
    stop("ehh_loci_cpp: inconsistent arguments");
  }
  std::vector<const double*> pa(np), pv(np);
  for (int g = 0; g < np; g++) {
    if (cols[g] == NA_INTEGER || cols[g] < 1 || cols[g] > n_alt.ncol()) {
      stop("ehh_loci_cpp: column out of bounds");
    }
    pa[g] = n_alt.begin() + static_cast<R_xlen_t>(cols[g] - 1) * n;
    pv[g] = n_valid.begin() + static_cast<R_xlen_t>(cols[g] - 1) * n;
  }
  LogicalVector retained(no_init(n)), is_core(no_init(n));
  double a[2], v[2];
  for (R_xlen_t i = 0; i < n; i++) {
    for (int g = 0; g < np; g++) {
      a[g] = pa[g][i];
      v[g] = pv[g][i];
    }
    ehh::LocusRole r = ehh::locus_role(s, a, v, maf, keep_low_freq);
    retained[i] = r.retained;
    is_core[i] = r.core;
  }
  return List::create(_["retained"] = retained, _["is_core"] = is_core);
}
