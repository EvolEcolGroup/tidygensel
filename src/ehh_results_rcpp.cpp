/******************************************************************************/
// R interface of the code shared with gensel around the kernel
// (ehh_results.h / ehh_results.cpp, pure C++17): thin wrappers that convert
// R objects, allocate the outputs (with NA_REAL as the missing value) and
// turn errors into R errors. The rules themselves are all in
// ehh_results.cpp (see src/README.md).
/******************************************************************************/

#include <Rcpp.h>
#include <climits>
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

// n_bins as an int (R's checks allow any whole number >= 1, so that a
// value too large for an int is refused here; the R code used before
// failed on it too, when allocating or in tabulate())
int get_n_bins(double n_bins) {
  if (!(n_bins >= 1 && n_bins <= INT_MAX)) {
    stop("`n_bins` should be at most %d", INT_MAX);
  }
  return static_cast<int>(n_bins);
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

  std::vector<double> v(nv), d(2 * ni), down(ni), up(ni);
  // (the status column is a factor: the codes of its levels, 1-based, are
  // the codes of ehh::LocusStatus plus 1)
  auto factor_code = [](int code) {
    if (code < 0 || code >= ehh::n_locus_status) {
      stop("ehh_results_cpp: unknown status code %d", code);
    }
    return code + 1;
  };
  // every locus is first a locus that is not a core (not in any task)
  int st = factor_code(ehh::locus_result(s, phased, nullptr, nullptr,
                                         ehh::ST_NOT_CORE, ehh::ST_NOT_CORE,
                                         NA_REAL, v.data(), d.data()));
  // fill each output column contiguously rather than striding across columns
  for (int c = 0; c < nv; c++) std::fill(vp[c], vp[c] + n, v[c]);
  for (int c = 0; c < nd; c++) std::fill(dp[c], dp[c] + n, d[c]);
  std::fill(sp, sp + n, st);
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
      sp[i] = factor_code(ehh::locus_result(s, phased, down.data(),
                                            up.data(), ps[j], ps[m + j],
                                            NA_REAL, v.data(), d.data()));
      for (int c = 0; c < nv; c++) vp[c][i] = v[c];
      for (int c = 0; c < nd; c++) dp[c][i] = d[c];
    }
  }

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
//' @param n_alleles optional: the number of alleles (2 x the number of
//'   individuals) of each population of `cols`, to also get the frequency of
//'   the alternate allele in each population and the number of loci with
//'   missing genotypes (computed here rather than in R, whose vectors of
//'   one value per locus made the scans of large data sets spend much time
//'   in garbage collection)
//' @returns a list of two logical vectors, retained and is_core; with
//'   n_alleles, also freq (a list of the frequency of the alternate allele
//'   in each population of `cols`, n_alt / n_valid), n_missing_retained (the
//'   number of retained loci with missing genotypes in any population of
//'   `cols`) and n_missing (the number of loci where the populations of
//'   `cols` together have missing genotypes); the counts are integers if
//'   they fit
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_loci_cpp(std::string stat, NumericMatrix n_alt, NumericMatrix n_valid,
                  IntegerVector cols, double maf, bool keep_low_freq,
                  NumericVector n_alleles = NumericVector::create()) {
  const ehh::Statistic s = get_statistic(stat);
  const int np = ehh::n_populations(s);
  const R_xlen_t n = n_alt.nrow();
  const bool with_freq = n_alleles.size() > 0;
  if (cols.size() != np || n_valid.nrow() != n ||
      n_valid.ncol() != n_alt.ncol() ||
      (with_freq && n_alleles.size() != np)) {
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
  if (!with_freq) {
    return List::create(_["retained"] = retained, _["is_core"] = is_core);
  }
  // the frequencies (as R's n_alt / n_valid) and the loci with missing
  // genotypes (fewer valid alleles than n_alleles), in one population
  // (n_missing_retained, among the retained loci) or in the pooled
  // populations (n_missing, among all loci)
  List freq(np);
  for (int g = 0; g < np; g++) {
    NumericVector f(no_init(n));
    double* fp = f.begin();
    for (R_xlen_t i = 0; i < n; i++) fp[i] = pa[g][i] / pv[g][i];
    freq[g] = f;
  }
  double n_all = 0;
  for (int g = 0; g < np; g++) n_all += n_alleles[g];
  R_xlen_t n_miss_ret = 0, n_miss = 0;
  for (R_xlen_t i = 0; i < n; i++) {
    bool miss_any = false;
    double v_all = 0;
    for (int g = 0; g < np; g++) {
      miss_any = miss_any || (n_alleles[g] - pv[g][i] > 0);
      v_all += pv[g][i];
    }
    if (miss_any && retained[i]) n_miss_ret++;
    if (n_all - v_all > 0) n_miss++;
  }
  auto count = [](R_xlen_t k) -> SEXP {
    return (k <= INT_MAX) ? wrap(static_cast<int>(k)) :
      wrap(static_cast<double>(k));
  };
  return List::create(_["retained"] = retained, _["is_core"] = is_core,
                      _["freq"] = freq,
                      _["n_missing_retained"] = count(n_miss_ret),
                      _["n_missing"] = count(n_miss));
}
