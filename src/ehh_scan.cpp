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
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "ehh_core.h"
#include "ehh_results.h"
#include "ehh_task_output.h"

using namespace Rcpp;

// [[Rcpp::depends(bigstatsr, rmio)]]

namespace {

// The byte values of a code256 that are not missing, when there are at most
// 4 of them and all are integer dosages (0..2): bytes 0, 1, 2 and 4 of the
// phased gen_tibbles, 0, 1 and 2 of the unphased ones. Allele counts then
// only need the number of bytes equal to each value, which SSE2 counts 16
// bytes at a time (count_values()).
struct ValueSet {
  int n = 0;                  // number of values (0 if not usable)
  unsigned char value[4] = {0, 0, 0, 0};
  int dosage[4] = {0, 0, 0, 0};
};

// the number of bytes c[0..n) equal to each of the N values of vs (added to
// cnt[0..N)), N = vs.n (a template parameter, so that the loops over the
// values are unrolled)
template <int N>
void count_values(const unsigned char* c, size_t n, const ValueSet& vs,
                  uint64_t cnt[4]) {
  size_t i = 0;
#if defined(__SSE2__)
  // one named accumulator per value, kept in registers (with arrays
  // indexed by k, GCC does not unroll the loop over the values for N >= 3,
  // and keeps the accumulators on the stack: a store and a load per value
  // and block); the values beyond N are not used (N is a constant)
  const __m128i val0 = _mm_set1_epi8(static_cast<char>(vs.value[0]));
  const __m128i val1 = _mm_set1_epi8(static_cast<char>(vs.value[1]));
  const __m128i val2 = _mm_set1_epi8(static_cast<char>(vs.value[2]));
  const __m128i val3 = _mm_set1_epi8(static_cast<char>(vs.value[3]));
  const __m128i zero = _mm_setzero_si128();
  while (i + 16 <= n) {
    // at most 255 blocks of 16 bytes before the 8-bit counters (one per
    // byte lane, decremented by the -1 of each match) overflow
    size_t n_blk = std::min((n - i) / 16, static_cast<size_t>(255));
    __m128i acc0 = zero, acc1 = zero, acc2 = zero, acc3 = zero;
    for (size_t b = 0; b < n_blk; b++, i += 16) {
      __m128i v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(c + i));
      acc0 = _mm_sub_epi8(acc0, _mm_cmpeq_epi8(v, val0));
      if (N > 1) acc1 = _mm_sub_epi8(acc1, _mm_cmpeq_epi8(v, val1));
      if (N > 2) acc2 = _mm_sub_epi8(acc2, _mm_cmpeq_epi8(v, val2));
      if (N > 3) acc3 = _mm_sub_epi8(acc3, _mm_cmpeq_epi8(v, val3));
    }
    // horizontal sums of the 16 lanes (two 64-bit halves)
    const __m128i acc[4] = {acc0, acc1, acc2, acc3};
    for (int k = 0; k < N; k++) {
      __m128i s = _mm_sad_epu8(acc[k], zero);
      cnt[k] += static_cast<uint64_t>(_mm_cvtsi128_si32(s)) +
        static_cast<uint64_t>(_mm_cvtsi128_si32(_mm_unpackhi_epi64(s, s)));
    }
  }
#endif
  for (; i < n; i++) {
    for (int k = 0; k < N; k++) cnt[k] += (c[i] == vs.value[k]);
  }
}

// the alternate and valid allele counts of the bytes c[0..n), for a code
// with a ValueSet
inline void count_contig(const unsigned char* c, size_t n, const ValueSet& vs,
                         uint64_t& n_alt, uint64_t& n_valid) {
  uint64_t cnt[4] = {0, 0, 0, 0};
  switch (vs.n) {
  case 1: count_values<1>(c, n, vs, cnt); break;
  case 2: count_values<2>(c, n, vs, cnt); break;
  case 3: count_values<3>(c, n, vs, cnt); break;
  default: count_values<4>(c, n, vs, cnt); break;
  }
  n_alt = 0;
  n_valid = 0;
  for (int k = 0; k < vs.n; k++) {
    n_alt += static_cast<uint64_t>(vs.dosage[k]) * cnt[k];
    n_valid += 2 * cnt[k];
  }
}

// An integer or double vector of one value per locus (the columns of the
// loci table), read without the copy that a conversion to the other type
// would allocate in R
struct NumVec {
  const int* pi = nullptr;
  const double* pd = nullptr;
  R_xlen_t n = 0;
  NumVec() {}
  NumVec(SEXP x, const char* name) {
    if (TYPEOF(x) == INTSXP) {
      pi = INTEGER(x);
    } else if (TYPEOF(x) == REALSXP) {
      pd = REAL(x);
    } else {
      stop("`loci$%s` should be an integer or double vector", name);
    }
    n = XLENGTH(x);
  }
  // as as.numeric(): NA_integer_ becomes NA_real_
  double as_double(R_xlen_t i) const {
    if (pi) return (pi[i] == NA_INTEGER) ? NA_REAL : static_cast<double>(pi[i]);
    return pd[i];
  }
  // as as.integer() (truncation; NA if not finite or out of range)
  int as_int(R_xlen_t i) const {
    if (pi) return pi[i];
    const double v = pd[i];
    if (!(v > -2147483649.0 && v < 2147483648.0)) return NA_INTEGER;
    const int k = static_cast<int>(v);
    return (k == NA_INTEGER) ? NA_INTEGER : k;
  }
};

void allele_counts(Environment BM, List rows_list, IntegerVector cols,
                   int n_cores, double* alt_p, double* val_p);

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
  // (optional, for the tests: see ehh::ScanParams)
  if (params.containsElementNamed("pack_min")) {
    p.pack_min = std::max(0, as<int>(params["pack_min"]));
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

//' Choose the vector paths of the kernel (internal, for tests)
//'
//' @param level -1 for the best the CPU supports (the default), 0 for the
//'   portable scalar code, 1 for at most SSE2, 2 for at most AVX2
//' @param idx32 use the 32-bit index arrays of the curve builders even for
//'   fewer than 65,535 kept edges
//' @returns the level now in use (the one asked for, capped by what the CPU
//'   and the build support). Call it between scans only: see
//'   ehh::set_simd_level() in ehh_core.h
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
int ehh_simd_level_cpp(int level, bool idx32) {
  return ehh::set_simd_level(level, idx32);
}

namespace {

// The genotypes of a matrix of bytes packed two bits per individual, for
// the packed input of the kernel (ehh::PackedGenotypeMatrix): the alleles
// of each byte from the tables of the byte input (code: hap1 and hap2 for
// phased data, dosage for unphased data: 0 -> 00, 1 -> 0 then 1, 2 -> 11),
// and a missing mask for each column with a byte that the tables mark as
// missing (or out of range), as the kernel's Decoder does
struct PackedCopy {
  std::vector<uint64_t> words, masks;
  std::vector<int64_t> index;
  ehh::PackedGenotypeMatrix g;

  PackedCopy(const ehh::GenotypeMatrix& gm, const ehh::ByteCode& code,
             bool phased) {
    // the two bits of each byte value, or -1 if it is missing
    int bits[256];
    for (int b = 0; b < 256; b++) {
      if (phased) {
        const int v1 = code.hap1[b], v2 = code.hap2[b];
        const bool ok = v1 >= 0 && v1 <= 1 && v2 >= 0 && v2 <= 1;
        bits[b] = ok ? (v1 | (v2 << 1)) : -1;
      } else {
        const int d = code.dosage[b];
        bits[b] = (d == 0) ? 0 : (d == 1) ? 2 : (d == 2) ? 3 : -1;
      }
    }
    const size_t nrow = gm.nrow, ncol = gm.ncol;
    const size_t wpc = (2 * nrow + 63) / 64, mw = (nrow + 63) / 64;
    words.assign(wpc * ncol, 0);
    index.assign(ncol, -1);
    std::vector<uint64_t> mask(mw);
    for (size_t j = 0; j < ncol; j++) {
      const unsigned char* c = gm.base + nrow * j;
      uint64_t* w = words.data() + wpc * j;
      std::fill(mask.begin(), mask.end(), 0);
      bool any = false;
      for (size_t i = 0; i < nrow; i++) {
        const int v = bits[c[i]];
        if (v < 0) {
          mask[i / 64] |= 1ULL << (i % 64);
          any = true;
        } else {
          w[i / 32] |= static_cast<uint64_t>(v) << (2 * (i % 32));
        }
      }
      if (any) {
        index[j] = static_cast<int64_t>(masks.size() / mw);
        masks.insert(masks.end(), mask.begin(), mask.end());
      }
    }
    g.base = words.data();
    g.nrow = nrow;
    g.ncol = ncol;
    g.words_per_col = wpc;
    g.missing_index = index.data();
    g.missing = masks.data();
    g.n_masks = mw > 0 ? masks.size() / mw : 0;
  }
};

} // namespace

//' Scan for EHH-based statistics (internal)
//'
//' @param BM the FBM.code256 (an environment)
//' @param tasks a list of tasks, each a list with elements rows (1-based FBM
//'   rows), pop (0/1 population of each row, for XP statistics), cols
//'   (1-based FBM columns), pos, gpos and is_core; or, with `loci`,
//'   loci_index (1-based indices of the loci of the task in `loci`)
//'   instead of cols, pos and gpos
//' @param lut_phased integer matrix 256 x 2 of haplotype alleles per byte
//' @param lut_unphased integer vector of 256 dosages per byte
//' @param params a list of parameters (or a list of such lists, one per
//'   statistic of a scan of several statistics, see below): stat, phased,
//'   cutoff, max_extend,
//'   gap_scale, max_gap, trunc_ok, alt, maf and min_chunk (optional). With
//'   stat the name of a statistic (ehh::statistic_name(), as the scans
//'   do), the kernel's parameters are those of ehh::scan_params(), which
//'   applies the fixed settings of the statistic (alt and maf are then
//'   optional, FALSE and 0 by default). With stat the kernel's code (0, 1
//'   or 2), they are taken as given, with xp, so that the tests can reach
//'   the kernel's own checks (test-kernel_contract.R). See
//'   ehh_kernel_params_cpp()
//' @param n_cores number of threads
//' @param loci NULL, or a list of the vectors cols, pos and gpos of all the
//'   loci (integer or double), from which the values of the loci of each
//'   task (loci_index) are taken: the scans pass the columns of the loci
//'   table (.scan_loci()), rather than copies of them for each task (R
//'   vectors of one value per locus that made the scans of large data sets
//'   spend much time in garbage collection)
//' @param external if TRUE, the outputs of each task are kept in C++
//'   memory (an external pointer, read by ehh_results_cpp()), which R does
//'   not count when it decides to collect garbage
//' @param packed if TRUE, the genotypes are first packed two bits per
//'   individual (through the same tables, with missing masks) and scanned
//'   with the packed input of the kernel (ehh::PackedGenotypeMatrix), as
//'   gensel does: for the tests, which compare it with the byte input (the
//'   packed copy of the whole matrix takes a quarter of its size)
//' @returns a list (one element per task) of lists with elements values
//'   (matrix) and status (matrix, downstream and upstream), or, with
//'   external = TRUE, of external pointers to the same (EhhTaskOutput).
//'   With a list of parameter lists, the statistics share the decoding and
//'   the PBWT of each sweep (ehh::run_scan() with several ScanParams; they
//'   must agree on phased and xp), and the value is a list with one such
//'   list per statistic
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_scan_cpp(Environment BM, List tasks, IntegerMatrix lut_phased,
                  IntegerVector lut_unphased, List params, int n_cores,
                  SEXP loci = R_NilValue, bool external = false,
                  bool packed = false) {
  XPtr<FBM> xpBM = BM["address"];
  ehh::GenotypeMatrix gm;
  gm.base = static_cast<const unsigned char*>(xpBM->matrix());
  gm.nrow = xpBM->nrow();
  gm.ncol = xpBM->ncol();

  // one statistic (a list with stat), or several (a list of such lists)
  const bool single = params.containsElementNamed("stat");
  std::vector<ehh::ScanParams> ps;
  if (single) {
    ps.push_back(kernel_params(params));
  } else {
    if (params.size() == 0) stop("no statistic to scan");
    for (R_xlen_t k = 0; k < params.size(); k++) {
      ps.push_back(kernel_params(params[k]));
    }
  }
  const int n_stat = static_cast<int>(ps.size());
  const ehh::ScanParams& p = ps[0]; // (xp: the same for all, checked below)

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
  std::vector<ehh::MultiScanTask> tk(n_tasks);
  // the outputs of each statistic, one per task
  std::vector<List> res_k;
  for (int k = 0; k < n_stat; k++) res_k.push_back(List(n_tasks));
  // the columns and positions of all the loci (with `loci`)
  const bool by_index = !Rf_isNull(loci);
  NumVec loci_cols, loci_pos, loci_gpos;
  if (by_index) {
    List lv(loci);
    loci_cols = NumVec(lv["cols"], "cols");
    loci_pos = NumVec(lv["pos"], "pos");
    loci_gpos = NumVec(lv["gpos"], "gpos");
    if (loci_pos.n != loci_cols.n || loci_gpos.n != loci_cols.n) {
      stop("`loci` should have vectors of the same length");
    }
  }
  for (int i = 0; i < n_tasks; i++) {
    List ti = tasks[i];
    IntegerVector rows = ti["rows"];
    LogicalVector is_core = ti["is_core"];
    ehh::MultiScanTask& t = tk[i];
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
    int n;
    if (by_index) {
      // the values of the loci of the task (as as.integer() and
      // as.numeric() of their subsets did in R)
      IntegerVector li = ti["loci_index"];
      n = li.size();
      t.cols.resize(n);
      t.pos.resize(n);
      t.gpos.resize(n);
      for (int j = 0; j < n; j++) {
        if (li[j] == NA_INTEGER || li[j] < 1 || li[j] > loci_cols.n) {
          stop("locus index out of bounds");
        }
        const R_xlen_t l = li[j] - 1;
        int c = loci_cols.as_int(l);
        if (c == NA_INTEGER || c < 1) stop("column index out of bounds");
        t.cols[j] = static_cast<size_t>(c) - 1;
        t.pos[j] = loci_pos.as_double(l);
        t.gpos[j] = loci_gpos.as_double(l);
      }
    } else {
      IntegerVector cols = ti["cols"];
      NumericVector pos = ti["pos"];
      NumericVector gpos = ti["gpos"];
      n = cols.size();
      t.cols.resize(n);
      for (int j = 0; j < n; j++) {
        if (cols[j] == NA_INTEGER || cols[j] < 1) {
          stop("column index out of bounds");
        }
        t.cols[j] = static_cast<size_t>(cols[j]) - 1;
      }
      t.pos.assign(pos.begin(), pos.end());
      t.gpos.assign(gpos.begin(), gpos.end());
    }
    t.is_core.assign(is_core.begin(), is_core.end());
    t.outputs.resize(n_stat);
    for (int k = 0; k < n_stat; k++) {
      const int n_val = ehh::values_per_direction(ps[k]);
      if (external) {
        // (owned by the external pointer from the start, so that nothing
        // leaks if a later step fails)
        XPtr<EhhTaskOutput> o(new EhhTaskOutput, true);
        res_k[k][i] = o;
        o->n = static_cast<size_t>(n);
        o->ncol = 2 * n_val;
        o->values.assign(static_cast<size_t>(n) * 2 * n_val, NA_REAL);
        o->status.assign(static_cast<size_t>(n) * 2, 0);
        t.outputs[k].out = o->values.data();
        t.outputs[k].status = o->status.data();
      } else {
        NumericMatrix vals(n, 2 * n_val);
        std::fill(vals.begin(), vals.end(), NA_REAL);
        IntegerMatrix status(n, 2);
        t.outputs[k].out = vals.begin();
        t.outputs[k].status = status.begin();
        res_k[k][i] = List::create(_["values"] = vals, _["status"] = status);
      }
    }
  }

  // cheap checks of the tasks (lengths, indices, populations), reported as
  // R errors before any work is started
  std::string msg;
  if (ehh::validate_tasks(gm, tk, ps, &msg, nullptr) != ehh::VAL_OK) {
    stop("%s", msg.c_str());
  }

  int bad;
  if (packed) {
    PackedCopy pc(gm, code, p.phased);
    if (ehh::validate_tasks(pc.g, tk, ps, &msg, nullptr) != ehh::VAL_OK) {
      stop("%s", msg.c_str());
    }
    bad = ehh::run_scan(pc.g, tk, ps, n_cores);
  } else {
    bad = ehh::run_scan(gm, tk, ps, code, n_cores);
  }
  if (bad > 0) {
    stop("missing genotypes found in task %d; EHH-based statistics "
         "require complete data", bad);
  }
  if (single) return res_k[0];
  List res(n_stat);
  for (int k = 0; k < n_stat; k++) res[k] = res_k[k];
  return res;
}

namespace {

// The numbers of alternate and valid (non-missing) alleles of each locus
// (FBM column `cols`, 1-based) in each group of rows (rows_list, 1-based FBM
// rows), from one parallel pass over the bytes of the memory-mapped
// FBM.code256, written to alt_p and val_p (loci x groups, column-major)
void allele_counts(Environment BM, List rows_list, IntegerVector cols,
                   int n_cores, double* alt_p, double* val_p) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* base = static_cast<const unsigned char*>(xpBM->matrix());
  const size_t nrow_fbm = xpBM->nrow();
  const size_t ncol_fbm = xpBM->ncol();
  NumericVector code = BM["code256"];
  if (code.size() != 256) stop("allele counts: invalid code256");

  // Check whether all non-missing entries of code256 are integer dosages in
  // 0..2 (true for all standard phased and unphased gen_tibbles).
  bool int_dosage = true;
  uint16_t lut_int[256];
  double lut_dbl[256];
  unsigned char lut_ok[256];
  for (int b = 0; b < 256; b++) {
    double v = code[b];
    if (NumericVector::is_na(v) || std::isnan(v)) {
      lut_int[b] = 0;
      lut_dbl[b] = 0.0;
      lut_ok[b] = 0;
    } else {
      lut_dbl[b] = v;
      lut_ok[b] = 1;
      if (v >= 0.0 && v <= 2.0 && v == std::floor(v)) {
        // low byte: alternate dosage (0..2); high byte: valid alleles (2)
        lut_int[b] = static_cast<uint16_t>(static_cast<int>(v) | (2 << 8));
      } else {
        int_dosage = false;
        lut_int[b] = 0;
      }
    }
  }
  // the values that are not missing, if there are at most 4 (counted with
  // count_contig() for groups of contiguous rows; with SSE2 only: without
  // it, the look-up table below is cheaper than comparing each byte with
  // each value)
  ValueSet vs;
#if defined(__SSE2__)
  const bool use_values = int_dosage;
#else
  const bool use_values = false;
#endif
  if (use_values) {
    for (int b = 0; b < 256; b++) {
      if (!lut_ok[b]) continue;
      if (vs.n == 4) {
        vs.n = 0;
        break;
      }
      vs.value[vs.n] = static_cast<unsigned char>(b);
      vs.dosage[vs.n] = lut_int[b] & 0xFF;
      vs.n++;
    }
  }

  const R_xlen_t n_loci = cols.size();
  const int n_groups = rows_list.size();
  std::vector<size_t> col_idx(static_cast<size_t>(n_loci));
  for (R_xlen_t j = 0; j < n_loci; j++) {
    int c = cols[j];
    if (c == NA_INTEGER || c < 1 || static_cast<size_t>(c) > ncol_fbm) {
      stop("allele counts: column index out of bounds");
    }
    col_idx[static_cast<size_t>(j)] = static_cast<size_t>(c - 1);
  }

  struct GroupRows {
    std::vector<size_t> idx;
    size_t row0 = 0;
    size_t n = 0;
    bool contig = true;
  };
  std::vector<GroupRows> groups(n_groups);
  for (int g = 0; g < n_groups; g++) {
    IntegerVector rv = rows_list[g];
    GroupRows& gr = groups[g];
    gr.n = static_cast<size_t>(rv.size());
    gr.idx.resize(gr.n);
    for (size_t i = 0; i < gr.n; i++) {
      int r = rv[static_cast<R_xlen_t>(i)];
      if (r == NA_INTEGER || r < 1 || static_cast<size_t>(r) > nrow_fbm) {
        stop("allele counts: row index out of bounds");
      }
      gr.idx[i] = static_cast<size_t>(r - 1);
    }
    gr.row0 = (gr.n > 0) ? gr.idx[0] : 0;
    gr.contig = true;
    for (size_t i = 1; i < gr.n; i++) {
      if (gr.idx[i] != gr.row0 + i) {
        gr.contig = false;
        break;
      }
    }
  }

  if (n_loci == 0 || n_groups == 0) return;

  if (n_cores < 1) n_cores = 1;
  const size_t nl = static_cast<size_t>(n_loci);
  const size_t* col_p = col_idx.data();
  const GroupRows* grp_p = groups.data();

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_cores) if (n_cores > 1 && nl >= 512)
#endif
  for (size_t j = 0; j < nl; j++) {
    const unsigned char* col = base + nrow_fbm * col_p[j];
    for (int g = 0; g < n_groups; g++) {
      const GroupRows& gr = grp_p[g];
      const size_t ni = gr.n;
      double a_sum = 0.0, v_sum = 0.0;
      if (int_dosage && gr.contig && vs.n > 0) {
        uint64_t ia = 0, iv = 0;
        count_contig(col + gr.row0, ni, vs, ia, iv);
        a_sum = static_cast<double>(ia);
        v_sum = static_cast<double>(iv);
      } else if (int_dosage) {
        uint64_t ia = 0, iv = 0;
        size_t i = 0;
        if (gr.contig) {
          const unsigned char* c = col + gr.row0;
          while (i < ni) {
            const size_t end = std::min(ni, i + static_cast<size_t>(127));
            uint32_t acc = 0;
            for (; i < end; i++) acc += lut_int[c[i]];
            ia += (acc & 0xFFu);
            iv += (acc >> 8);
          }
        } else {
          const size_t* rp = gr.idx.data();
          while (i < ni) {
            const size_t end = std::min(ni, i + static_cast<size_t>(127));
            uint32_t acc = 0;
            for (; i < end; i++) acc += lut_int[col[rp[i]]];
            ia += (acc & 0xFFu);
            iv += (acc >> 8);
          }
        }
        a_sum = static_cast<double>(ia);
        v_sum = static_cast<double>(iv);
      } else {
        if (gr.contig) {
          const unsigned char* c = col + gr.row0;
          for (size_t i = 0; i < ni; i++) {
            unsigned char b = c[i];
            a_sum += lut_dbl[b];
            v_sum += 2.0 * lut_ok[b];
          }
        } else {
          const size_t* rp = gr.idx.data();
          for (size_t i = 0; i < ni; i++) {
            unsigned char b = col[rp[i]];
            a_sum += lut_dbl[b];
            v_sum += 2.0 * lut_ok[b];
          }
        }
      }
      const size_t off = static_cast<size_t>(g) * nl + j;
      alt_p[off] = a_sum;
      val_p[off] = v_sum;
    }
  }
}

} // namespace

//' Find contiguous chromosomes whose genetic_dist is constant (internal)
//'
//' Assumes chromosomes are contiguous and `gpos` is non-decreasing within each
//' chromosome (already verified by `.check_loci_order()`).
//'
//' @param chrom character, factor, or integer vector of chromosomes
//' @param gpos numeric vector of genetic positions (no NAs)
//' @returns character vector of chromosome names that have >1 locus and equal
//'   first and last genetic position
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
CharacterVector ehh_flat_chroms_cpp(SEXP chrom, NumericVector gpos) {
  const R_xlen_t n = gpos.size();
  if (n <= 1) return CharacterVector(0);
  const double* gp = gpos.begin();
  std::vector<R_xlen_t> flat_starts;
  if (TYPEOF(chrom) == STRSXP) {
    R_xlen_t start = 0;
    SEXP cur = STRING_ELT(chrom, 0);
    for (R_xlen_t i = 1; i < n; i++) {
      SEXP s = STRING_ELT(chrom, i);
      if (s != cur) {
        if (i - 1 > start && gp[i - 1] == gp[start]) flat_starts.push_back(start);
        start = i;
        cur = s;
      }
    }
    if (n - 1 > start && gp[n - 1] == gp[start]) flat_starts.push_back(start);
    CharacterVector out(flat_starts.size());
    for (size_t k = 0; k < flat_starts.size(); k++) {
      SET_STRING_ELT(out, k, STRING_ELT(chrom, flat_starts[k]));
    }
    return out;
  } else if (TYPEOF(chrom) == INTSXP) {
    const int* cp = INTEGER(chrom);
    R_xlen_t start = 0;
    int cur = cp[0];
    for (R_xlen_t i = 1; i < n; i++) {
      if (cp[i] != cur) {
        if (i - 1 > start && gp[i - 1] == gp[start]) flat_starts.push_back(start);
        start = i;
        cur = cp[i];
      }
    }
    if (n - 1 > start && gp[n - 1] == gp[start]) flat_starts.push_back(start);
    if (flat_starts.empty()) return CharacterVector(0);
    SEXP lvls = Rf_getAttrib(chrom, R_LevelsSymbol);
    CharacterVector out(flat_starts.size());
    if (!Rf_isNull(lvls) && TYPEOF(lvls) == STRSXP) {
      for (size_t k = 0; k < flat_starts.size(); k++) {
        int code = cp[flat_starts[k]];
        SET_STRING_ELT(out, k,
          (code == NA_INTEGER) ? NA_STRING : STRING_ELT(lvls, code - 1));
      }
    } else {
      for (size_t k = 0; k < flat_starts.size(); k++) {
        int code = cp[flat_starts[k]];
        if (code == NA_INTEGER) {
          SET_STRING_ELT(out, k, NA_STRING);
        } else {
          out[k] = std::to_string(code);
        }
      }
    }
    return out;
  }
  stop("ehh_flat_chroms_cpp: unsupported chromosome vector type");
}

namespace {

// The runs of retained loci on the same chromosome (chromosomes are
// contiguous, as checked by .check_loci_order()): a list of tasks, each a
// list of loci_index (1-based indices of its retained loci) and is_core
// (whether each is a core), and the 1-based index of the first retained
// locus of each run (first). retained and is_core are R logicals (TRUE,
// FALSE or NA), one per locus.
List task_runs(SEXP chrom, R_xlen_t n, const int* rp, const int* cp) {
  if (Rf_xlength(chrom) != n) stop("task_runs: inconsistent arguments");
  if (n > INT_MAX) stop("task_runs: too many loci");
  // whether loci i and j are on the same chromosome, as R's != compared the
  // subsets of a character, factor or integer vector (a comparison with NA
  // is NA, which is not a change of chromosome)
  const int type = TYPEOF(chrom);
  if (type != STRSXP && type != INTSXP) {
    stop("task_runs: unsupported chromosome vector type");
  }
  auto same = [&](R_xlen_t i, R_xlen_t j) -> bool {
    if (type == STRSXP) {
      SEXP a = STRING_ELT(chrom, i), b = STRING_ELT(chrom, j);
      return a == NA_STRING || b == NA_STRING || a == b ||
        std::strcmp(CHAR(a), CHAR(b)) == 0;
    }
    const int a = INTEGER(chrom)[i], b = INTEGER(chrom)[j];
    return a == NA_INTEGER || b == NA_INTEGER || a == b;
  };
  // the runs (as which(retained) and the changes of chromosome between
  // consecutive retained loci)
  std::vector<R_xlen_t> first, len;
  R_xlen_t prev = -1;
  for (R_xlen_t i = 0; i < n; i++) {
    if (rp[i] != TRUE) continue;
    if (prev < 0 || !same(prev, i)) {
      first.push_back(i);
      len.push_back(0);
    }
    len.back()++;
    prev = i;
  }
  const R_xlen_t n_runs = static_cast<R_xlen_t>(first.size());
  List out(n_runs);
  IntegerVector first_locus(n_runs);
  for (R_xlen_t k = 0; k < n_runs; k++) {
    IntegerVector li(len[k]);
    LogicalVector ic(len[k]);
    R_xlen_t m = 0;
    for (R_xlen_t i = first[k]; m < len[k]; i++) {
      if (rp[i] != TRUE) continue;
      li[m] = static_cast<int>(i) + 1;
      ic[m] = cp[i];
      m++;
    }
    first_locus[k] = static_cast<int>(first[k]) + 1;
    out[k] = List::create(_["loci_index"] = li, _["is_core"] = ic);
  }
  return List::create(_["tasks"] = out, _["first"] = first_locus);
}

// a count of loci, as an R integer if it fits
SEXP count_sexp(R_xlen_t k) {
  return (k <= INT_MAX) ? wrap(static_cast<int>(k)) :
    wrap(static_cast<double>(k));
}

} // namespace

//' Loci of the scans of a gen_tibble (internal)
//'
//' Everything the scans need about the loci before the kernel runs, from
//' one parallel pass over the genotypes: the numbers of alternate and valid
//' alleles of each locus in each group, the roles of the loci
//' (ehh::locus_role(), as ehh_loci_cpp()), the frequency of the alternate
//' allele, the loci with missing genotypes, and the tasks. The counts and
//' the roles stay in C++: as R vectors of one value per locus, they made
//' the scans of large data sets spend much time in garbage collection.
//'
//' @param BM the FBM.code256 (an environment)
//' @param rows_list list of 1-based FBM row integer vectors, one per group
//'   (for XP statistics, the two populations, pop_a first)
//' @param cols 1-based FBM column of each locus
//' @param chrom character, factor or integer vector of the chromosome of
//'   each locus
//' @param stat the name of the statistic (ehh::statistic_name())
//' @param maf,keep_low_freq the parameters of the scan (single population
//'   statistics only): vectors of the same length, one value per set of
//'   roles (a scan of several statistics with different maf, see
//'   .scan_multi()), all computed from the same counts
//' @param n_cores number of threads (for the counts)
//' @returns for single population statistics, a list with one element per
//'   group; for XP statistics, a list of one element (the two populations
//'   pooled). Each element is a list of freq (a list of the frequency of
//'   the alternate allele, n_alt / n_valid, in each population: one, or two
//'   for XP statistics), n_missing (the number of loci with missing
//'   genotypes in its populations pooled) and roles, a list with one element
//'   per value of maf, each a list of tasks (one per chromosome with
//'   retained loci, each a list of loci_index, the 1-based indices of its
//'   retained loci, and is_core, whether each is a core), first (the
//'   1-based index of the first retained locus of each task) and
//'   n_missing_retained (the number of retained loci with missing genotypes
//'   in any of its populations); the counts are integers if they fit
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_scan_loci_cpp(Environment BM, List rows_list, IntegerVector cols,
                       SEXP chrom, std::string stat, NumericVector maf,
                       LogicalVector keep_low_freq, int n_cores) {
  ehh::Statistic s;
  if (!ehh::statistic_from_name(stat, &s)) {
    stop("unknown statistic \"%s\"", stat.c_str());
  }
  const int np = ehh::n_populations(s);
  const R_xlen_t n = cols.size();
  const int n_groups = rows_list.size();
  if (np == 2 && n_groups != 2) {
    stop("ehh_scan_loci_cpp: XP statistics need two groups");
  }
  const int n_roles = maf.size();
  if (Rf_xlength(chrom) != n || n_roles < 1 ||
      keep_low_freq.size() != n_roles) {
    stop("ehh_scan_loci_cpp: inconsistent arguments");
  }
  // the counts, loci x groups (column-major)
  std::vector<double> alt(static_cast<size_t>(n) * n_groups);
  std::vector<double> val(static_cast<size_t>(n) * n_groups);
  allele_counts(BM, rows_list, cols, n_cores, alt.data(), val.data());
  // the sets of groups of the tasks: each group, or the two populations
  const int n_sets = (np == 2) ? 1 : n_groups;
  List out(n_sets);
  std::vector<int> retained(n), is_core(n);
  for (int k = 0; k < n_sets; k++) {
    int g0 = (np == 2) ? 0 : k;
    const double* pa[2];
    const double* pv[2];
    double n_alleles[2];
    for (int g = 0; g < np; g++) {
      pa[g] = alt.data() + static_cast<size_t>(g0 + g) * n;
      pv[g] = val.data() + static_cast<size_t>(g0 + g) * n;
      n_alleles[g] = 2.0 * Rf_xlength(rows_list[g0 + g]);
    }
    // the roles (for each maf), and the loci with missing genotypes (as
    // R's 2 * length(rows) - n_valid > 0)
    double n_all = 0;
    for (int g = 0; g < np; g++) n_all += n_alleles[g];
    R_xlen_t n_miss = 0;
    List roles(n_roles);
    double a[2], v[2];
    for (int j = 0; j < n_roles; j++) {
      const double maf_j = maf[j];
      const bool klf_j = keep_low_freq[j] == TRUE;
      R_xlen_t n_miss_ret = 0;
      for (R_xlen_t i = 0; i < n; i++) {
        bool miss_any = false;
        double v_all = 0;
        for (int g = 0; g < np; g++) {
          a[g] = pa[g][i];
          v[g] = pv[g][i];
          miss_any = miss_any || (n_alleles[g] - v[g] > 0);
          v_all += v[g];
        }
        ehh::LocusRole r = ehh::locus_role(s, a, v, maf_j, klf_j);
        retained[i] = r.retained;
        is_core[i] = r.core;
        if (miss_any && r.retained) n_miss_ret++;
        if (j == 0 && n_all - v_all > 0) n_miss++;
      }
      List runs = task_runs(chrom, n, retained.data(), is_core.data());
      roles[j] = List::create(_["tasks"] = runs["tasks"],
                              _["first"] = runs["first"],
                              _["n_missing_retained"] = count_sexp(n_miss_ret));
    }
    // the frequencies (as R's n_alt / n_valid)
    List freq(np);
    for (int g = 0; g < np; g++) {
      NumericVector f(no_init(n));
      double* fp = f.begin();
      for (R_xlen_t i = 0; i < n; i++) fp[i] = pa[g][i] / pv[g][i];
      freq[g] = f;
    }
    out[k] = List::create(_["freq"] = freq, _["roles"] = roles,
                          _["n_missing"] = count_sexp(n_miss));
  }
  return out;
}
