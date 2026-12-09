/******************************************************************************/
// From the integrals of the kernel to the results of a scan, shared by
// tidygensel and gensel. Pure C++17: see ehh_results.h, which documents
// every function, and src/README.md.
/******************************************************************************/

#include "ehh_results.h"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace ehh {

namespace {

// prefix of the names of the integrals: "sl" for the statistics whose
// distance is one per locus (nSL, XP-nSL), "ihh" otherwise
std::string integral_prefix(Statistic s) {
  return (s == Statistic::NSL || s == Statistic::XPNSL) ? "sl" : "ihh";
}

} // namespace

/******************************************************************************/
// Statistics
/******************************************************************************/

const char* statistic_name(Statistic s) {
  switch (s) {
  case Statistic::IHS: return "ihs";
  case Statistic::NSL: return "nsl";
  case Statistic::IHH12: return "ihh12";
  case Statistic::XPEHH: return "xpehh";
  case Statistic::XPNSL: return "xpnsl";
  }
  return "";
}

bool statistic_from_name(const std::string& name, Statistic* s) {
  for (Statistic t : {Statistic::IHS, Statistic::NSL, Statistic::IHH12,
                      Statistic::XPEHH, Statistic::XPNSL}) {
    if (name == statistic_name(t)) {
      *s = t;
      return true;
    }
  }
  return false;
}

bool is_xp(Statistic s) {
  return s == Statistic::XPEHH || s == Statistic::XPNSL;
}

int n_populations(Statistic s) { return is_xp(s) ? 2 : 1; }

/******************************************************************************/
// Parameters of the kernel
/******************************************************************************/

ScanParams scan_params(Statistic s, bool phased, const ScanOptions& o) {
  ScanParams p{};
  p.stat = (s == Statistic::NSL || s == Statistic::XPNSL) ? 1 :
           ((s == Statistic::IHH12) ? 2 : 0);
  p.xp = is_xp(s);
  p.phased = (s == Statistic::IHH12) ? true : phased;
  p.cutoff = (s == Statistic::NSL) ? 0.0 : o.cutoff;
  p.max_extend = o.max_extend;
  p.gap_scale = o.gap_scale;
  p.max_gap = o.max_gap;
  p.trunc_ok = o.trunc_ok;
  p.alt = (s == Statistic::IHH12) ? false : o.alt;
  p.maf = p.xp ? 0.0 : o.maf;
  p.min_chunk = o.min_chunk;
  return p;
}

/******************************************************************************/
// Loci used to build haplotypes, and cores
/******************************************************************************/

double minor_allele_freq(double n_alt, double n_valid) {
  double minor = (n_alt < n_valid - n_alt) ? n_alt : n_valid - n_alt;
  return minor / n_valid;
}

LocusRole locus_role(Statistic s, const double* n_alt, const double* n_valid,
                     double maf, bool keep_low_freq) {
  LocusRole r;
  if (is_xp(s)) {
    double alt = n_alt[0] + n_alt[1];
    double valid = n_valid[0] + n_valid[1];
    r.retained = alt > 0 && alt < valid;
    r.core = r.retained;
  } else {
    // (comparisons with a NaN frequency are false)
    double m = minor_allele_freq(n_alt[0], n_valid[0]);
    r.retained = keep_low_freq || m >= maf;
    r.core = r.retained && m > 0 && m >= maf;
  }
  return r;
}

/******************************************************************************/
// Statuses of the loci
/******************************************************************************/

const char* locus_status_label(int status) {
  // in code order (LocusStatus)
  static const char* const labels[] = {
    "not_core", "ok", "edge", "gap", "hets", "too_few", "zero_ihh"};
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

/******************************************************************************/
// Results of a locus
/******************************************************************************/

int n_integrals(Statistic s, bool phased) {
  return is_xp(s) ? 2 : (s == Statistic::IHH12 ? 1 : (phased ? 2 : 4));
}

int n_value_columns(Statistic s, bool phased) {
  // the integrals, lr2 and lr0 (unphased iHS and nSL) and the score (except
  // for iHH12, whose score is its integral)
  if (s == Statistic::IHH12) return n_integrals(s, true);
  bool log_ratios = !is_xp(s) && !phased;
  return n_integrals(s, phased) + (log_ratios ? 2 : 0) + 1;
}

std::vector<std::string> freq_columns(Statistic s) {
  if (is_xp(s)) return {"freq_a", "freq_b"};
  return {"freq"};
}

std::vector<std::string> value_columns(Statistic s, bool phased) {
  const std::string p = integral_prefix(s);
  const std::string score = statistic_name(s);
  if (s == Statistic::IHH12) return {score};
  if (is_xp(s)) return {p + "_a", p + "_b", score};
  if (phased) return {p + "1", p + "0", score};
  return {p + "2", p + "0", p + "_not2", p + "_not0", "lr2", "lr0", score};
}

std::string std_column(Statistic s) {
  return std::string(statistic_name(s)) + "_std";
}

std::vector<std::string> detailed_columns(Statistic s, bool phased) {
  std::vector<std::string> v = value_columns(s, phased);
  std::vector<std::string> out;
  for (int k = 0; k < n_integrals(s, phased); k++) {
    out.push_back(v[k] + "_down");
    out.push_back(v[k] + "_up");
  }
  return out;
}

int locus_result(Statistic s, bool phased, const double* down,
                 const double* up, int st_down, int st_up, double na,
                 double* values, double* detailed) {
  const bool ok = (st_down == ST_OK && st_up == ST_OK);
  const int ni = n_integrals(s, phased);
  // the integrals, summed over the two directions (down and up are not
  // read unless the locus was scanned)
  for (int k = 0; k < ni; k++) values[k] = ok ? down[k] + up[k] : na;
  if (detailed != nullptr) {
    for (int k = 0; k < ni; k++) {
      detailed[2 * k] = ok ? down[k] : na;
      detailed[2 * k + 1] = ok ? up[k] : na;
    }
  }
  // whether the values give a score (only checked at scanned loci)
  bool nonzero = ok;
  for (int k = 0; k < ni; k++) nonzero = nonzero && values[k] > 0;
  bool values_ok = nonzero || !ok;
  if (s == Statistic::IHH12) {
    // the score is the integral, without a check for zero
    values_ok = true;
  } else if (is_xp(s) || phased) {
    values[2] = nonzero ? std::log10(values[0] / values[1]) : na;
  } else {
    // unphased: lr2 if lr2 > lr0, -lr0 otherwise
    double lr2 = nonzero ? std::log10(values[0] / values[2]) : na;
    double lr0 = nonzero ? std::log10(values[1] / values[3]) : na;
    values[4] = lr2;
    values[5] = lr0;
    values[6] = nonzero ? ((lr2 > lr0) ? lr2 : -lr0) : na;
  }
  return combine_status(st_down, st_up, values_ok);
}

/******************************************************************************/
// Standardisation
/******************************************************************************/

bool standardised_in_bins(Statistic s) {
  return s == Statistic::IHS || s == Statistic::NSL;
}

int frequency_bin(double freq, int n_bins) {
  if (n_bins < 1 || !(freq >= 0 && freq <= 1)) return -1;
  const double h = 1.0 / n_bins;
  // the number g of thresholds t_k = k * h (k = 1..n_bins) at or below
  // freq: the thresholds do not decrease with k, so it is the g such that
  // t_g <= freq (or g = 0) and t_(g+1) > freq (or g = n_bins). The guess
  // floor(freq * n_bins) is at most one or two away from it.
  long long g = static_cast<long long>(freq * n_bins);
  if (g > n_bins) g = n_bins;
  while (g < n_bins && static_cast<double>(g + 1) * h <= freq) g++;
  while (g > 0 && static_cast<double>(g) * h > freq) g--;
  return (g < n_bins) ? static_cast<int>(g) : -1;
}

std::size_t standardise_by_freq(const double* score, const double* freq,
                                std::size_t n, int n_bins, double min_n,
                                double na, double* out) {
  if (freq == nullptr) {
    n_bins = 1;
  } else if (n_bins < 1) {
    throw std::invalid_argument("standardise_by_freq: n_bins should be at "
                                "least 1");
  }
  if (n == 0) return 0;
  const std::size_t nb = static_cast<std::size_t>(n_bins);
  // the bin of each locus with a finite score (-1: none), and the number of
  // finite scores in each bin
  std::vector<int> bin(n);
  std::vector<double> count(nb, 0.0);
  for (std::size_t i = 0; i < n; i++) {
    int b = -1;
    if (std::isfinite(score[i])) {
      b = (freq == nullptr) ? 0 : frequency_bin(freq[i], n_bins);
    }
    bin[i] = b;
    if (b >= 0) count[b] += 1;
  }
  // only the bins with at least min_n scores are standardised: in those,
  // the sum of the scores (in the order of the loci) and their smallest and
  // largest values
  std::vector<char> used(nb);
  for (std::size_t b = 0; b < nb; b++) used[b] = count[b] >= min_n;
  std::vector<double> mean(nb, 0.0);
  std::vector<double> lo(nb, std::numeric_limits<double>::infinity());
  std::vector<double> hi(nb, -std::numeric_limits<double>::infinity());
  for (std::size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0) continue;
    if (!used[b]) {
      bin[i] = -1;
      continue;
    }
    const double x = score[i];
    mean[b] += x;
    if (x < lo[b]) lo[b] = x;
    if (x > hi[b]) hi[b] = x;
  }
  for (std::size_t b = 0; b < nb; b++) {
    if (used[b]) mean[b] /= count[b];
  }
  // the sum of the squared deviations from the mean. The squares are
  // written to out first and summed in a second loop, so that each is
  // rounded before it is added (as in R, which computes them as a vector):
  // a compiler could otherwise fuse the product and the sum into one fma.
  for (std::size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0) continue;
    const double d = score[i] - mean[b];
    out[i] = d * d;
  }
  std::vector<double> sd(nb, 0.0);
  for (std::size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b >= 0) sd[b] += out[i];
  }
  // a bin whose scores are all equal is not standardised (its computed
  // variance need not be exactly 0)
  for (std::size_t b = 0; b < nb; b++) {
    if (!used[b]) continue;
    if (lo[b] == hi[b]) {
      used[b] = 0;
    } else {
      sd[b] = std::sqrt(sd[b] / (count[b] - 1));
    }
  }
  std::size_t n_std = 0;
  for (std::size_t i = 0; i < n; i++) {
    int b = bin[i];
    if (b < 0 || !used[b]) {
      out[i] = na;
    } else {
      out[i] = (score[i] - mean[b]) / sd[b];
      n_std++;
    }
  }
  return n_std;
}

std::vector<double> standardise_by_freq(const std::vector<double>& score,
                                        const std::vector<double>* freq,
                                        int n_bins, double min_n, double na) {
  if (freq != nullptr && freq->size() != score.size()) {
    throw std::invalid_argument("standardise_by_freq: score and freq should "
                                "have the same length");
  }
  std::vector<double> out(score.size());
  standardise_by_freq(score.data(), (freq == nullptr) ? nullptr : freq->data(),
                      score.size(), n_bins, min_n, na, out.data());
  return out;
}

} // namespace ehh
