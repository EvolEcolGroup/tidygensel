/******************************************************************************/
// From the integrals of the kernel to the results of a scan, shared by
// tidygensel and gensel. Pure C++17: see ehh_results.h, which documents
// every function, and src/README.md.
/******************************************************************************/

#include "ehh_results.h"

#include <cmath>

namespace ehh {

namespace {

// the kernel's parameters that say which statistic is computed (enough for
// values_per_direction())
ScanParams statistic_params(Statistic s, bool phased) {
  ScanParams p{};
  p.stat = (s == Statistic::NSL || s == Statistic::XPNSL) ? 1 :
           ((s == Statistic::IHH12) ? 2 : 0);
  p.xp = is_xp(s);
  p.phased = (s == Statistic::IHH12) ? true : phased;
  return p;
}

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

/******************************************************************************/
// Results of a locus
/******************************************************************************/

int n_integrals(Statistic s, bool phased) {
  return values_per_direction(statistic_params(s, phased));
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

} // namespace ehh
