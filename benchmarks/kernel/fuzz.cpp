// Differential fuzzer of the kernel: two versions of src/ehh_core.cpp
// ("old" and "new", built by build_fuzz.sh with their namespaces renamed to
// ehh_old and ehh_new) run on the same random inputs, and their return
// codes, exceptions, task errors, statuses and output doubles are compared
// byte for byte (memcmp). For changes that must not change any result
// (refactoring, optimisation); a change of behaviour shows up as mismatches,
// which are dumped to mismatch_<seed>.txt.
//
// usage: fuzz <seed0> <n_iter> [verbose=0] [maxcores=4] [big=0]
//   big = 1: fewer, larger cases (up to 300 individuals x 12,000 loci)
//
// The inputs go beyond what the R wrappers pass: monomorphic and
// non-segregating cores, empty populations in XP, 0 to 330 individuals,
// duplicated rows and columns, positions out of order, missing genotypes,
// odd byte codes and parameters (NaN cutoff, max_extend <= 0 or infinite).
// Kernel versions that validate or skip such inputs differently therefore
// differ on them by design.
//
// g_cnt: counters that an instrumented scratch copy of a kernel may
// increment (extern std::atomic<long long> g_cnt[64]), e.g. to check that a
// rarely taken path was exercised; printed at the end.
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <vector>

std::atomic<long long> g_cnt[64];

#define ehh ehh_old
#include "old/ehh_core.h"
#undef ehh
#undef EHH_CORE_H
#define ehh ehh_new
#include "new/ehh_core.h"
#undef ehh

struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ULL + 12345) {}
  uint64_t next() {
    uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double u() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  int ir(int lo, int hi) { // inclusive
    if (hi <= lo) return lo;
    return lo + static_cast<int>(next() % static_cast<uint64_t>(hi - lo + 1));
  }
  bool coin(double p) { return u() < p; }
  template <class T> const T& pick(const std::vector<T>& v) {
    return v[next() % v.size()];
  }
};

struct Case {
  // matrix
  size_t nrow = 0, ncol = 0;
  std::vector<unsigned char> mat; // column-major
  // params
  int stat = 0;
  bool phased = true, trunc_ok = false, alt = false, xp = false;
  double cutoff = 0.05, max_extend = 1e6, gap_scale = 20000, max_gap = 2e5,
         maf = 0.05;
  int min_chunk = 2000;
  int n_cores = 1;
  int hap1[256], hap2[256], dosage[256];
  struct T {
    std::vector<size_t> rows;
    std::vector<int> pop;
    std::vector<size_t> cols;
    std::vector<double> pos, gpos;
    std::vector<int> is_core;
  };
  std::vector<T> tasks;
};

static double pick_cutoff(Rng& r) {
  int k = r.ir(0, 14);
  switch (k) {
  case 0: case 1: case 2: return 0.05;
  case 3: return 0.0;
  case 4: return r.u();
  case 5: return r.u() * 0.2;
  case 6: return 1.0;
  case 7: return 1.0 + r.u() * 0.5;
  case 8: return -0.01;
  case 9: case 10: { // exactly an EHH value P / Z
    int m = r.ir(2, 40);
    double Z = m * (m - 1.0) / 2.0;
    int P = r.ir(0, static_cast<int>(Z));
    return P / Z;
  }
  case 11: { // exactly an alt EHH value (m + 2P) / m^2
    int m = r.ir(1, 40);
    double Z = m * (m - 1.0) / 2.0;
    int P = r.ir(0, static_cast<int>(Z));
    return (m + 2.0 * P) / (static_cast<double>(m) * m);
  }
  case 12: { // an EHH value nudged up or down by one ulp
    int m = r.ir(2, 30);
    double Z = m * (m - 1.0) / 2.0;
    int P = r.ir(0, static_cast<int>(Z));
    double v = P / Z;
    return r.coin(0.5) ? std::nextafter(v, 2.0) : std::nextafter(v, -1.0);
  }
  case 13: return std::numeric_limits<double>::quiet_NaN();
  default: return 0.5;
  }
}

static int g_big = 0;
static void gen(Rng& r, Case& c, int maxcores) {
  // ---- sizes
  int n_ind;
  double z = r.u();
  if (z < 0.03) n_ind = 0;
  else if (z < 0.40) n_ind = r.ir(1, 6);
  else if (z < 0.70) n_ind = r.ir(7, 30);
  else if (z < 0.92) n_ind = r.ir(31, 100);
  else n_ind = r.ir(100, 330);
  int n_loc;
  z = r.u();
  if (z < 0.45) n_loc = r.ir(1, 60);
  else if (z < 0.85) n_loc = r.ir(60, 300);
  else n_loc = r.ir(300, 1200);
  if (g_big) { n_ind = r.ir(1, 300); n_loc = r.ir(1500, 12000); }
  int M = 2 * n_ind;
  int sweep_len = g_big ? 4000 : 400;
  // ---- haplotypes: founders, copying with switches and mutations
  std::vector<std::vector<unsigned char>> H(M, std::vector<unsigned char>(n_loc));
  int nf = r.coin(0.3) ? r.ir(1, 3) : r.ir(1, 12);
  std::vector<double> freq(n_loc);
  int fmode = r.ir(0, 3);
  for (int j = 0; j < n_loc; j++) {
    if (fmode == 0) freq[j] = r.u();
    else if (fmode == 1) freq[j] = r.coin(0.5) ? r.u() * 0.1 : 1 - r.u() * 0.1;
    else if (fmode == 2) freq[j] = r.coin(0.2) ? (r.coin(0.5) ? 0.0 : 1.0) : r.u();
    else freq[j] = 0.5;
  }
  std::vector<std::vector<unsigned char>> F(nf, std::vector<unsigned char>(n_loc));
  for (int f = 0; f < nf; f++)
    for (int j = 0; j < n_loc; j++) F[f][j] = r.coin(freq[j]);
  double sw = r.pick(std::vector<double>{0.0, 0.0, 0.002, 0.01, 0.05, 0.2, 1.0});
  double mu = r.pick(std::vector<double>{0.0, 0.0, 0.001, 0.01, 0.05});
  for (int h = 0; h < M; h++) {
    int f = r.ir(0, nf - 1);
    for (int j = 0; j < n_loc; j++) {
      if (r.coin(sw)) f = r.ir(0, nf - 1);
      unsigned char a = F[f][j];
      if (r.coin(mu)) a ^= 1;
      H[h][j] = a;
    }
  }
  // sweep-like subsets: a subset of haplotypes identical over a region, with
  // private alleles in it (late decay for the carriers)
  int n_sweeps = r.coin(0.5) ? r.ir(1, 4) : 0;
  for (int k = 0; k < n_sweeps && M > 0; k++) {
    int a = r.ir(0, n_loc - 1), b = r.ir(a, std::min(n_loc - 1, a + r.ir(1, sweep_len)));
    int src = r.ir(0, M - 1);
    double ps = r.u();
    std::vector<int> S;
    std::vector<char> inS(M, 0);
    for (int h = 0; h < M; h++) if (h == src || r.coin(ps)) { S.push_back(h); inS[h] = 1; }
    for (int j = a; j <= b; j++) {
      unsigned char v = H[src][j];
      bool priv = r.coin(0.15);
      for (int h : S) H[h][j] = priv ? 1 : v;
      if (priv) for (int h = 0; h < M; h++) if (!inS[h]) H[h][j] = 0;
    }
  }
  // monomorphic stretches
  if (r.coin(0.3)) {
    int a = r.ir(0, n_loc - 1), b = r.ir(a, std::min(n_loc - 1, a + r.ir(1, 200)));
    unsigned char v = r.coin(0.5);
    for (int j = a; j <= b; j++) for (int h = 0; h < M; h++) H[h][j] = v;
  }
  // stretches of heterozygotes (complementary haplotypes)
  if (r.coin(0.3)) {
    int a = r.ir(0, n_loc - 1), b = r.ir(a, std::min(n_loc - 1, a + r.ir(1, 200)));
    double ph = r.u();
    for (int j = a; j <= b; j++)
      for (int i = 0; i < n_ind; i++)
        if (r.coin(ph)) H[2 * i + 1][j] = 1 - H[2 * i][j];
  }
  // ---- matrix (bytes 0 = 0|0, 1 = 0|1, 2 = 1|1, 4 = 1|0, 3 = missing)
  c.nrow = n_ind;
  c.ncol = n_loc;
  c.mat.assign(c.nrow * c.ncol, 0);
  for (int j = 0; j < n_loc; j++)
    for (int i = 0; i < n_ind; i++) {
      int h1 = H[2 * i][j], h2 = H[2 * i + 1][j];
      unsigned char b = (h1 == 0) ? (h2 == 0 ? 0 : 1) : (h2 == 0 ? 4 : 2);
      c.mat[static_cast<size_t>(j) * c.nrow + i] = b;
    }
  if (n_ind > 0 && r.coin(0.02)) { // a missing genotype
    int j = r.ir(0, n_loc - 1), i = r.ir(0, n_ind - 1);
    c.mat[static_cast<size_t>(j) * c.nrow + i] = 3;
  }
  // ---- byte code
  for (int b = 0; b < 256; b++) { c.hap1[b] = -1; c.hap2[b] = -1; c.dosage[b] = -1; }
  int h1v[5] = {0, 0, 1, -1, 1}, h2v[5] = {0, 1, 1, -1, 0}, gv[5] = {0, 1, 2, -1, 1};
  for (int b = 0; b < 5; b++) { c.hap1[b] = h1v[b]; c.hap2[b] = h2v[b]; c.dosage[b] = gv[b]; }
  int cm = r.ir(0, 9);
  if (cm == 0) { // swapped haplotypes
    for (int b = 0; b < 5; b++) std::swap(c.hap1[b], c.hap2[b]);
  } else if (cm == 1) { // a different dosage map
    int perm[3] = {2, 1, 0};
    for (int b = 0; b < 5; b++) if (gv[b] >= 0) c.dosage[b] = perm[gv[b]];
  } else if (cm == 2) { // out-of-range values on unused bytes, odd values
    for (int b = 5; b < 256; b++) { c.hap1[b] = r.ir(-3, 5); c.hap2[b] = r.ir(-3, 5); c.dosage[b] = r.ir(-3, 5); }
  } else if (cm == 3 && r.coin(0.3)) { // an invalid value on a used byte
    int b = r.pick(std::vector<int>{0, 1, 2, 4});
    int which = r.ir(0, 2);
    int v = r.pick(std::vector<int>{2, 3, -2, 255, 256});
    if (which == 0) c.hap1[b] = v; else if (which == 1) c.hap2[b] = v; else c.dosage[b] = v;
  }
  // ---- params
  c.stat = r.ir(0, 2);
  c.xp = (c.stat != 2) && r.coin(0.45);
  c.phased = (c.stat == 2) ? true : r.coin(0.6);
  c.trunc_ok = r.coin(0.5);
  c.alt = r.coin(0.3);
  c.cutoff = pick_cutoff(r);
  if (c.stat == 1 && r.coin(0.5)) c.cutoff = 0.0;
  {
    int k = r.ir(0, 9);
    if (k == 0) c.max_extend = 0;
    else if (k == 1) c.max_extend = -1;
    else if (k == 2) c.max_extend = 1e300;
    else if (k == 3) c.max_extend = std::numeric_limits<double>::infinity();
    else if (k == 4) c.max_extend = c.stat == 1 ? r.ir(1, 5) : r.ir(1, 2000);
    else if (k == 5) c.max_extend = c.stat == 1 ? 2.5 : 0.5;
    else if (k == 6) c.max_extend = c.stat == 1 ? r.ir(1, 200) : r.u() * 1e6;
    else if (k == 7) c.max_extend = c.stat == 1 ? 100 : 1e6;
    else c.max_extend = c.stat == 1 ? r.ir(1, 40) : r.u() * 1e5;
  }
  c.gap_scale = r.pick(std::vector<double>{20000, 20000, 1, 100, 5000, 1e9, r.u() * 1e5});
  c.max_gap = r.pick(std::vector<double>{2e5, 2e5, 0.5, 50, 1e4, 1e12, r.u() * 1e6});
  c.maf = r.pick(std::vector<double>{0.05, 0.0, 0.5, 1.0, r.u() * 0.5, 0.2});
  c.min_chunk = r.coin(0.3) ? 2000 : r.ir(1, std::max(1, n_loc / 2));
  c.n_cores = r.ir(1, maxcores);
  // ---- tasks
  int nt = r.coin(0.15) ? 0 : r.ir(1, 3);
  if (r.coin(0.05)) nt = 1;
  c.tasks.resize(nt);
  double pcore = r.pick(std::vector<double>{0.0, 0.05, 0.3, 0.7, 1.0, 1.0});
  for (auto& t : c.tasks) {
    // rows
    int rm = r.ir(0, 5);
    if (rm <= 2 || n_ind == 0) {
      for (int i = 0; i < n_ind; i++) t.rows.push_back(i);
    } else if (rm == 3) {
      for (int i = 0; i < n_ind; i++) if (r.coin(0.6)) t.rows.push_back(i);
    } else if (rm == 4) {
      int k = r.ir(0, n_ind * 2);
      for (int i = 0; i < k; i++) t.rows.push_back(r.ir(0, n_ind - 1)); // duplicates
    } else {
      for (int i = n_ind - 1; i >= 0; i--) t.rows.push_back(i);
    }
    if (c.xp) {
      double p1 = r.pick(std::vector<double>{0.0, 1.0, 0.5, 0.05, 0.95, r.u()});
      for (size_t i = 0; i < t.rows.size(); i++) t.pop.push_back(r.coin(p1));
    }
    // columns
    int cmode = r.ir(0, 4);
    if (cmode <= 2) {
      int a = r.ir(0, n_loc - 1), b = r.ir(a, n_loc - 1);
      if (cmode == 0) { a = 0; b = n_loc - 1; }
      for (int j = a; j <= b; j++) t.cols.push_back(j);
    } else if (cmode == 3) {
      for (int j = 0; j < n_loc; j++) if (r.coin(0.7)) t.cols.push_back(j);
    } else {
      int k = r.ir(0, 2 * n_loc);
      for (int j = 0; j < k; j++) t.cols.push_back(r.ir(0, n_loc - 1));
    }
    int n = static_cast<int>(t.cols.size());
    // positions
    double p0 = r.u() * 1e6;
    int gm = r.ir(0, 5);
    double x = p0;
    for (int j = 0; j < n; j++) {
      if (j > 0) {
        int g = r.ir(0, 12);
        double d;
        if (g == 0) d = 0;
        else if (g == 1) d = 1;
        else if (g <= 4) d = r.ir(1, 100);
        else if (g <= 8) d = r.ir(100, 20000);
        else if (g <= 10) d = r.ir(20000, 200000);
        else if (g == 11) d = r.ir(200000, 2000000);
        else d = r.u() * 50;
        if (gm == 0) d = r.ir(1, 1000);
        x += d;
      }
      t.pos.push_back(x);
    }
    if (gm == 5 && n > 0) { // a few positions out of order
      for (int k = 0; k < 3; k++) {
        int a = r.ir(0, n - 1), b = r.ir(0, n - 1);
        std::swap(t.pos[a], t.pos[b]);
      }
    }
    int gpm = r.ir(0, 3);
    double gx = r.u();
    for (int j = 0; j < n; j++) {
      if (gpm == 0) t.gpos.push_back(t.pos[j] / 1e6);
      else if (gpm == 1) t.gpos.push_back(t.pos[j]);
      else if (gpm == 2) { if (j > 0 && r.coin(0.7)) gx += r.u() * 0.01; t.gpos.push_back(gx); }
      else t.gpos.push_back(r.u());
    }
    for (int j = 0; j < n; j++) t.is_core.push_back(r.coin(pcore));
  }
}

template <class NS_Task, class NS_Params, class NS_Code, class NS_Mat>
static void fill(const Case& c, std::vector<NS_Task>& tk, NS_Params& p, NS_Code& code,
                 NS_Mat& g, std::vector<std::vector<double>>& out,
                 std::vector<std::vector<int>>& st, int nv) {
  p.stat = c.stat; p.phased = c.phased; p.cutoff = c.cutoff; p.max_extend = c.max_extend;
  p.gap_scale = c.gap_scale; p.max_gap = c.max_gap; p.trunc_ok = c.trunc_ok; p.alt = c.alt;
  p.maf = c.maf; p.xp = c.xp; p.min_chunk = c.min_chunk;
  std::memcpy(code.hap1, c.hap1, sizeof c.hap1);
  std::memcpy(code.hap2, c.hap2, sizeof c.hap2);
  std::memcpy(code.dosage, c.dosage, sizeof c.dosage);
  g.base = c.mat.data(); g.nrow = c.nrow; g.ncol = c.ncol;
  tk.resize(c.tasks.size());
  out.resize(c.tasks.size());
  st.resize(c.tasks.size());
  for (size_t i = 0; i < c.tasks.size(); i++) {
    const auto& s = c.tasks[i];
    tk[i].rows = s.rows; tk[i].pop = s.pop; tk[i].cols = s.cols; tk[i].pos = s.pos;
    tk[i].gpos = s.gpos; tk[i].is_core = s.is_core;
    size_t n = s.cols.size();
    out[i].assign(n * 2 * nv, std::numeric_limits<double>::quiet_NaN());
    st[i].assign(n * 2, 0);
    tk[i].out = out[i].empty() ? nullptr : out[i].data();
    tk[i].status = st[i].empty() ? nullptr : st[i].data();
  }
}

struct Result {
  int ret = 0;
  bool threw = false;
  std::string what;
  std::vector<int> err;
  std::vector<std::vector<double>> out;
  std::vector<std::vector<int>> st;
};

static Result run_old(const Case& c, int n_cores) {
  Result R;
  std::vector<ehh_old::ScanTask> tk; ehh_old::ScanParams p; ehh_old::ByteCode code;
  ehh_old::GenotypeMatrix g;
  p.stat = c.stat; p.xp = c.xp; p.phased = c.phased;
  int nv = ehh_old::values_per_direction(p);
  fill(c, tk, p, code, g, R.out, R.st, nv);
  try { R.ret = ehh_old::run_scan(g, tk, p, code, n_cores); }
  catch (std::exception& e) { R.threw = true; R.what = e.what(); }
  for (auto& t : tk) R.err.push_back(t.error);
  return R;
}
static Result run_new(const Case& c, int n_cores) {
  Result R;
  std::vector<ehh_new::ScanTask> tk; ehh_new::ScanParams p; ehh_new::ByteCode code;
  ehh_new::GenotypeMatrix g;
  p.stat = c.stat; p.xp = c.xp; p.phased = c.phased;
  int nv = ehh_new::values_per_direction(p);
  fill(c, tk, p, code, g, R.out, R.st, nv);
  try { R.ret = ehh_new::run_scan(g, tk, p, code, n_cores); }
  catch (std::exception& e) { R.threw = true; R.what = e.what(); }
  for (auto& t : tk) R.err.push_back(t.error);
  return R;
}

static bool same(const Result& a, const Result& b, std::string& why) {
  if (a.threw != b.threw || a.what != b.what) { why = "exception"; return false; }
  if (a.ret != b.ret) { why = "ret"; return false; }
  if (a.err != b.err) { why = "err"; return false; }
  for (size_t i = 0; i < a.out.size(); i++) {
    if (a.st[i] != b.st[i]) { why = "status task " + std::to_string(i); return false; }
    if (a.out[i].size() != b.out[i].size() ||
        (a.out[i].size() &&
         std::memcmp(a.out[i].data(), b.out[i].data(), 8 * a.out[i].size()))) {
      why = "values task " + std::to_string(i);
      return false;
    }
  }
  return true;
}

static void dump(const Case& c, const char* path) {
  FILE* f = fopen(path, "w");
  fprintf(f, "stat %d phased %d xp %d trunc_ok %d alt %d cutoff %.17g max_extend %.17g "
             "gap_scale %.17g max_gap %.17g maf %.17g min_chunk %d n_cores %d\n",
          c.stat, c.phased, c.xp, c.trunc_ok, c.alt, c.cutoff, c.max_extend,
          c.gap_scale, c.max_gap, c.maf, c.min_chunk, c.n_cores);
  fprintf(f, "nrow %zu ncol %zu\n", c.nrow, c.ncol);
  for (size_t i = 0; i < c.nrow; i++) {
    for (size_t j = 0; j < c.ncol; j++) fprintf(f, "%d", c.mat[j * c.nrow + i]);
    fprintf(f, "\n");
  }
  for (auto& t : c.tasks) {
    fprintf(f, "task rows %zu cols %zu\nrows", t.rows.size(), t.cols.size());
    for (auto v : t.rows) fprintf(f, " %zu", v);
    fprintf(f, "\npop");
    for (auto v : t.pop) fprintf(f, " %d", v);
    fprintf(f, "\ncols");
    for (auto v : t.cols) fprintf(f, " %zu", v);
    fprintf(f, "\npos");
    for (auto v : t.pos) fprintf(f, " %.17g", v);
    fprintf(f, "\ngpos");
    for (auto v : t.gpos) fprintf(f, " %.17g", v);
    fprintf(f, "\ncore");
    for (auto v : t.is_core) fprintf(f, " %d", v);
    fprintf(f, "\n");
  }
  fclose(f);
}

int main(int argc, char** argv) {
  uint64_t seed0 = strtoull(argv[1], nullptr, 10);
  long n_iter = atol(argv[2]);
  int verbose = argc > 3 ? atoi(argv[3]) : 0;
  int maxcores = argc > 4 ? atoi(argv[4]) : 4;
  g_big = argc > 5 ? atoi(argv[5]) : 0;
  long n_mis = 0, n_mis_chunk = 0, n_scored = 0, n_threw = 0, n_errpath = 0;
  long by_kind[2][3][2] = {};
  for (long it = 0; it < n_iter; it++) {
    uint64_t seed = seed0 + it;
    Rng r(seed);
    Case c;
    gen(r, c, maxcores);
    Result a = run_old(c, c.n_cores);
    Result b = run_new(c, c.n_cores);
    std::string why;
    if (!same(a, b, why)) {
      n_mis++;
      printf("MISMATCH seed %llu (%s)\n", (unsigned long long)seed, why.c_str());
      char path[256];
      snprintf(path, sizeof path, "mismatch_%llu.txt", (unsigned long long)seed);
      dump(c, path);
      fflush(stdout);
    }
    // the new kernel with chunks against the old kernel without
    if (c.n_cores > 1 && !a.threw) {
      Result a1 = run_old(c, 1);
      if (!same(a1, b, why)) {
        // also old chunked vs old unchunked?
        bool old_self = same(a1, a, why);
        n_mis_chunk++;
        if (verbose) printf("chunk-mismatch seed %llu (old self-consistent %d)\n",
                            (unsigned long long)seed, old_self);
      }
    }
    if (a.threw) n_threw++;
    if (a.ret) n_errpath++;
    for (auto& s : a.st) for (int v : s) if (v == 1) n_scored++;
    by_kind[c.xp][c.stat][c.phased]++;
    if (verbose > 1 && it % 1000 == 0) { printf("it %ld\n", it); fflush(stdout); }
  }
  printf("seeds %llu..%llu iters %ld mismatches %ld chunk-vs-unchunked %ld threw %ld "
         "errpath %ld cores_ok %ld\n",
         (unsigned long long)seed0, (unsigned long long)(seed0 + n_iter - 1), n_iter,
         n_mis, n_mis_chunk, n_threw, n_errpath, n_scored);
  printf("by kind (xp,stat,phased):");
  for (int x = 0; x < 2; x++) for (int s = 0; s < 3; s++) for (int ph = 0; ph < 2; ph++)
    if (by_kind[x][s][ph]) printf(" [%d,%d,%d]=%ld", x, s, ph, by_kind[x][s][ph]);
  printf("\ncounters:");
  for (int i = 0; i < 40; i++) printf(" c%d=%lld", i, g_cnt[i].load());
  printf("\n");
  return n_mis ? 1 : 0;
}
