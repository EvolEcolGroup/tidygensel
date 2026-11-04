/******************************************************************************/
// R interface of the EHH-based scans: a thin wrapper around the pure C++
// kernel in ehh_core.h / ehh_core.cpp.
//
// Everything R specific lives here: reading the parameters and the tasks
// from R lists, getting the address of the memory-mapped matrix of the
// tidypopgen gen_tibble (a bigstatsr FBM.code256), allocating the output
// matrices, and turning the errors of the kernel into R errors. The kernel
// itself knows nothing about R (see src/README.md), so that the standalone
// program gensel can compile ehh_core.cpp unchanged.
/******************************************************************************/

#include <Rcpp.h>
#include <bigstatsr/BMAcc.h>
#include <algorithm>
#include <string>
#include <vector>

#include "ehh_core.h"
#include "ehh_results.h"

using namespace Rcpp;

// [[Rcpp::depends(bigstatsr, rmio)]]

namespace {

// The kernel's parameters from the list of parameters of ehh_scan_cpp():
// with stat the name of a statistic (ehh::statistic_name(), as the scans
// do), those of ehh::scan_params(), which applies the fixed settings of the
// statistic (alt and maf are then optional, FALSE and 0 by default); with
// stat the kernel's code (0, 1 or 2), the values as given, with xp, so that
// the tests can reach the kernel's own checks (test-kernel_contract.R)
ehh::ScanParams kernel_params(List params) {
  ehh::ScanOptions o;
  o.cutoff = as<double>(params["cutoff"]);
  o.max_extend = as<double>(params["max_extend"]);
  o.gap_scale = as<double>(params["gap_scale"]);
  o.max_gap = as<double>(params["max_gap"]);
  o.trunc_ok = as<bool>(params["trunc_ok"]);
  o.alt = params.containsElementNamed("alt") ? as<bool>(params["alt"]) : false;
  o.maf = params.containsElementNamed("maf") ? as<double>(params["maf"]) : 0;
  // minimum number of steps in a chunk of a sweep
  o.min_chunk = params.containsElementNamed("min_chunk") ?
    std::max(1, as<int>(params["min_chunk"])) : 2000;
  const bool phased = as<bool>(params["phased"]);
  ehh::ScanParams p;
  if (TYPEOF(params["stat"]) == STRSXP) {
    // a statistic: the kernel's parameters, with its fixed settings
    ehh::Statistic stat;
    std::string stat_name = as<std::string>(params["stat"]);
    if (!ehh::statistic_from_name(stat_name, &stat)) {
      stop("unknown statistic \"%s\"", stat_name.c_str());
    }
    p = ehh::scan_params(stat, phased, o);
  } else {
    // the kernel's parameters as given (tests of the kernel's checks)
    p.stat = as<int>(params["stat"]);
    p.xp = as<bool>(params["xp"]);
    p.phased = phased;
    p.cutoff = o.cutoff;
    p.max_extend = o.max_extend;
    p.gap_scale = o.gap_scale;
    p.max_gap = o.max_gap;
    p.trunc_ok = o.trunc_ok;
    p.alt = o.alt;
    p.maf = o.maf;
    p.min_chunk = o.min_chunk;
  }
  return p;
}

} // namespace

//' The kernel's parameters of a scan (internal)
//'
//' @param params a list of parameters, as for ehh_scan_cpp()
//' @returns the kernel's parameters (ehh::ScanParams) used by
//'   ehh_scan_cpp(), as a list: stat (the kernel's code), phased, cutoff,
//'   max_extend, gap_scale, max_gap, trunc_ok, alt, maf, xp and min_chunk
//'   (for benchmarks/kernel/capture_args.R and the tests)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_kernel_params_cpp(List params) {
  const ehh::ScanParams p = kernel_params(params);
  return List::create(
    _["stat"] = p.stat, _["phased"] = p.phased, _["cutoff"] = p.cutoff,
    _["max_extend"] = p.max_extend, _["gap_scale"] = p.gap_scale,
    _["max_gap"] = p.max_gap, _["trunc_ok"] = p.trunc_ok, _["alt"] = p.alt,
    _["maf"] = p.maf, _["xp"] = p.xp, _["min_chunk"] = p.min_chunk);
}

//' Scan for EHH-based statistics (internal)
//'
//' @param BM the FBM.code256 (an environment)
//' @param tasks a list of tasks, each a list with elements rows (1-based FBM
//'   rows), pop (0/1 population of each row, for XP statistics), cols
//'   (1-based FBM columns), pos, gpos and is_core
//' @param lut_phased integer matrix 256 x 2 of haplotype alleles per byte
//' @param lut_unphased integer vector of 256 dosages per byte
//' @param params a list of parameters: stat, phased, cutoff, max_extend,
//'   gap_scale, max_gap, trunc_ok, alt, maf and min_chunk (optional). With
//'   stat the name of a statistic (ehh::statistic_name(), as the scans
//'   do), the kernel's parameters are those of ehh::scan_params(), which
//'   applies the fixed settings of the statistic (alt and maf are then
//'   optional, FALSE and 0 by default). With stat the kernel's code (0, 1
//'   or 2), they are taken as given, with xp, so that the tests can reach
//'   the kernel's own checks (test-kernel_contract.R). See
//'   ehh_kernel_params_cpp()
//' @param n_cores number of threads
//' @returns a list (one element per task) of lists with elements values
//'   (matrix) and status (matrix, downstream and upstream)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_scan_cpp(Environment BM, List tasks, IntegerMatrix lut_phased,
                  IntegerVector lut_unphased, List params, int n_cores) {
  XPtr<FBM> xpBM = BM["address"];
  ehh::GenotypeMatrix gm;
  gm.base = static_cast<const unsigned char*>(xpBM->matrix());
  gm.nrow = xpBM->nrow();
  gm.ncol = xpBM->ncol();

  const ehh::ScanParams p = kernel_params(params);

  // decoding of each byte: NA (and anything out of range) means missing
  ehh::ByteCode code;
  for (int b = 0; b < 256; b++) {
    int v1 = lut_phased(b, 0);
    int v2 = lut_phased(b, 1);
    int g = lut_unphased[b];
    code.hap1[b] = (v1 == NA_INTEGER) ? -1 : v1;
    code.hap2[b] = (v2 == NA_INTEGER) ? -1 : v2;
    code.dosage[b] = (g == NA_INTEGER) ? -1 : g;
  }

  int n_tasks = tasks.size();
  int n_val = ehh::values_per_direction(p);
  std::vector<ehh::ScanTask> tk(n_tasks);
  List res(n_tasks);
  for (int i = 0; i < n_tasks; i++) {
    List ti = tasks[i];
    IntegerVector rows = ti["rows"];
    IntegerVector cols = ti["cols"];
    NumericVector pos = ti["pos"];
    NumericVector gpos = ti["gpos"];
    LogicalVector is_core = ti["is_core"];
    int n = cols.size();
    ehh::ScanTask& t = tk[i];
    t.rows.resize(rows.size());
    for (int j = 0; j < rows.size(); j++) {
      // NA and negative indices (the upper bound is checked by the kernel)
      if (rows[j] == NA_INTEGER || rows[j] < 1) stop("row index out of bounds");
      t.rows[j] = static_cast<size_t>(rows[j]) - 1;
    }
    if (p.xp) {
      IntegerVector pop = ti["pop"];
      t.pop.assign(pop.begin(), pop.end());
    }
    t.cols.resize(n);
    for (int j = 0; j < n; j++) {
      if (cols[j] == NA_INTEGER || cols[j] < 1) {
        stop("column index out of bounds");
      }
      t.cols[j] = static_cast<size_t>(cols[j]) - 1;
    }
    t.pos.assign(pos.begin(), pos.end());
    t.gpos.assign(gpos.begin(), gpos.end());
    t.is_core.assign(is_core.begin(), is_core.end());
    NumericMatrix vals(n, 2 * n_val);
    std::fill(vals.begin(), vals.end(), NA_REAL);
    IntegerMatrix status(n, 2);
    t.out = vals.begin();
    t.status = status.begin();
    res[i] = List::create(_["values"] = vals, _["status"] = status);
  }

  // cheap checks of the tasks (lengths, indices, populations), reported as
  // R errors before any work is started
  std::string msg;
  if (ehh::validate_tasks(gm, tk, p, &msg, nullptr) != ehh::VAL_OK) {
    stop("%s", msg.c_str());
  }

  int bad = ehh::run_scan(gm, tk, p, code, n_cores);
  if (bad > 0) {
    stop("missing genotypes found in task %d; EHH-based statistics "
         "require complete data", bad);
  }
  return res;
}
