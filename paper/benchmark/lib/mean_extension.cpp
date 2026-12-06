// Exact per-core extension length (T_fin, in loci) and decay-cap statistics
// (edges skipped, retries) for the tidygensel/gensel benchmark paper.
//
// Uses the exact same PBWT sweep, DecayCap, SweepGeometry, and stopping rules
// as src/ehh_core.cpp, so the reported mean extension T_bar matches what
// extension-based tools (selscan) cross and what the kernel's decay cap skips.

#include <Rcpp.h>
#include <bigstatsr/BMAcc.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

using namespace Rcpp;

// [[Rcpp::depends(bigstatsr, rmio)]]

namespace {

const int T_INF = std::numeric_limits<int>::max();
const size_t NO_WORD = std::numeric_limits<size_t>::max();

inline int ctz64(uint64_t x) { return __builtin_ctzll(x); }

struct PairCurve {
  double P0;
  std::vector<int> tc;
  std::vector<double> wc;
  double m;

  inline double H(double P) const {
    double Z = m * (m - 1.0) / 2.0;
    return (Z > 0) ? P / Z : 0.0;
  }

  int first_decay(double cutoff, double H0) const {
    if (H0 <= cutoff) return 0;
    double P = P0;
    size_t j = 0;
    while (j < tc.size() && tc[j] <= 1) P -= wc[j++];
    if (H(P) <= cutoff) return 1;
    while (j < tc.size()) {
      int t = tc[j];
      P -= wc[j++];
      if (H(P) <= cutoff) return t;
    }
    return T_INF;
  }
};

struct EventAccumulator {
  std::vector<int64_t> wsum;
  std::vector<uint64_t> bits;
  size_t lo = NO_WORD, hi = 0;

  void ensure(int max_offset) {
    size_t need = static_cast<size_t>(max_offset) + 1;
    if (need <= wsum.size()) return;
    need = std::max(need, 2 * wsum.size());
    wsum.resize(need, 0);
    bits.resize(need / 64 + 1, 0);
  }

  void extract(PairCurve& cv) {
    cv.tc.clear();
    cv.wc.clear();
    for (size_t k = lo; k <= hi && k < bits.size(); k++) {
      uint64_t b = bits[k];
      bits[k] = 0;
      while (b) {
        int t = static_cast<int>(k << 6) + ctz64(b);
        b &= b - 1;
        cv.tc.push_back(t);
        cv.wc.push_back(static_cast<double>(wsum[t]));
        wsum[t] = 0;
      }
    }
    lo = NO_WORD;
    hi = 0;
  }
};

struct Edge { int k, t; };

// Returns the number of edges kept (<= t_cap)
int edge_events_counted(const int* d, int m, int q, int t_cap, Edge* e, Edge* st,
                        EventAccumulator& acc) {
  const int q1 = q + 1;
  int n = 0;
  for (int k = 1; k < m; k++) {
    int tk = q1 - d[k];
    e[n].k = k;
    e[n].t = tk;
    n += (tk <= t_cap);
  }
  e[n].k = m;
  e[n].t = std::numeric_limits<int>::min() + 1;
  int64_t* wsum = acc.wsum.data();
  uint64_t* bits = acc.bits.data();
  size_t lo = acc.lo, hi = acc.hi;
  Edge top = {0, std::numeric_limits<int>::min()};
  int sp = 0;
  for (int i = 0; i <= n; i++) {
    const Edge cur = e[i];
    while (top.t >= cur.t) {
      const Edge j = top;
      const int left = st[sp].k;
      top = st[sp];
      --sp;
      if (j.t >= 1) {
        int64_t w = static_cast<int64_t>(j.k - left) * (cur.k - j.k);
        wsum[j.t] += w;
        size_t kw = static_cast<size_t>(j.t) >> 6;
        bits[kw] |= static_cast<uint64_t>(1) << (j.t & 63);
        lo = std::min(lo, kw);
        hi = std::max(hi, kw);
      }
    }
    st[++sp] = top;
    top = cur;
  }
  acc.lo = lo;
  acc.hi = hi;
  return n;
}

inline double n_pairs(int m) {
  return static_cast<double>(static_cast<int64_t>(m) * (m - 1) / 2);
}

struct DecayCap {
  int T = T_INF;
  int q = 0;
  int first(int q_now, int t_cap, bool bound) const {
    if (T == T_INF) return t_cap;
    int64_t c = bound ? static_cast<int64_t>(T) + (q_now - q)
                      : static_cast<int64_t>(T) + T / 4 + 8;
    return static_cast<int>(std::min<int64_t>(c, t_cap));
  }
  static int next(int c, int t_cap) {
    int64_t c2 = 4 * static_cast<int64_t>(c) + 64;
    return static_cast<int>(std::min<int64_t>(c2, t_cap));
  }
  void update(int q_now, int T_now) { q = q_now; T = T_now; }
};

struct SweepGeometry {
  int n;
  std::vector<double> dist;
  std::vector<int> last_big;

  SweepGeometry(const std::vector<double>& pos, double max_gap, bool forward) {
    n = static_cast<int>(pos.size());
    dist.assign(n, 0.0);
    last_big.assign(n, -1);
    for (int r = 1; r < n; r++) {
      int s = forward ? r : n - 1 - r;
      int s_prev = forward ? r - 1 : n - r;
      double gap = std::fabs(pos[s] - pos[s_prev]);
      dist[r] = dist[r - 1] + gap;
      last_big[r] = (gap > max_gap) ? r : last_big[r - 1];
    }
  }

  int first_gap(int q) const {
    int u = last_big[q];
    return (u >= 1) ? q - u + 1 : T_INF;
  }

  int first_max_extend(int q, double max_extend, int stat) const {
    if (stat == 1) {
      if (max_extend <= 0) return T_INF;
      double t = std::ceil(max_extend);
      if (t >= n) return T_INF;
      return std::max(1, static_cast<int>(t));
    }
    double me = max_extend;
    if (me <= 0) me = dist[n - 1];
    double target = dist[q] - me;
    if (target < 0) return T_INF;
    int r = static_cast<int>(
              std::upper_bound(dist.begin(), dist.begin() + q, target) -
              dist.begin()) - 1;
    if (r < 0) return T_INF;
    return q - r;
  }
};

struct Pbwt {
  int M, K;
  std::vector<int> a, d, a_tmp, d_tmp;
  int cnt[3] = {0, 0, 0};

  Pbwt(int M, int K) : M(M), K(K), a(M), d(M, 0), a_tmp(M), d_tmp(M) {
    for (int i = 0; i < M; i++) a[i] = i;
  }

  void update(int k, const unsigned char* x) {
    cnt[0] = cnt[1] = cnt[2] = 0;
    for (int i = 0; i < M; i++) cnt[x[i]]++;
    int* at[3];
    int* dt[3];
    at[0] = a_tmp.data();
    dt[0] = d_tmp.data();
    at[1] = at[0] + cnt[0];
    dt[1] = dt[0] + cnt[0];
    at[2] = at[1] + cnt[1];
    dt[2] = dt[1] + cnt[1];
    int p[3] = {k + 1, k + 1, k + 1};
    for (int i = 0; i < M; i++) {
      int h = a[i];
      int dv = d[i];
      for (int s = 0; s < K; s++) p[s] = std::max(p[s], dv);
      int s = x[h];
      *at[s]++ = h;
      *dt[s]++ = p[s];
      p[s] = 0;
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }
};

} // namespace

// [[Rcpp::export]]
List measure_extension_cpp(Environment BM, IntegerVector rows,
                           IntegerVector cols, NumericVector pos,
                           LogicalVector is_core, IntegerMatrix lut_phased,
                           IntegerVector lut_unphased, std::string stat_name,
                           bool phased, double cutoff, double max_extend,
                           double max_gap, bool trunc_ok, double maf) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* base = static_cast<const unsigned char*>(xpBM->matrix());
  const size_t nrow_fbm = xpBM->nrow();

  int stat = (stat_name == "nsl" || stat_name == "xpnsl") ? 1
           : (stat_name == "ihh12" ? 2 : 0);
  bool xp = (stat_name == "xpehh" || stat_name == "xpnsl");
  if (stat_name == "nsl") cutoff = 0.0;
  if (stat_name == "ihh12") phased = true;

  const int n = cols.size();
  const int n_ind = rows.size();
  const int M = phased ? 2 * n_ind : n_ind;
  const int K = phased ? 2 : 3;

  std::vector<size_t> row_idx(n_ind);
  for (int i = 0; i < n_ind; i++) row_idx[i] = static_cast<size_t>(rows[i] - 1);
  std::vector<size_t> col_idx(n);
  std::vector<double> pos_v(n);
  std::vector<int> core_v(n);
  for (int j = 0; j < n; j++) {
    col_idx[j] = static_cast<size_t>(cols[j] - 1);
    pos_v[j] = pos[j];
    core_v[j] = is_core[j] ? 1 : 0;
  }

  unsigned char h1[256], h2[256], dg[256];
  for (int b = 0; b < 256; b++) {
    int v1 = lut_phased(b, 0), v2 = lut_phased(b, 1), g = lut_unphased[b];
    h1[b] = (v1 >= 0 && v1 <= 1) ? static_cast<unsigned char>(v1) : 0xFF;
    h2[b] = (v2 >= 0 && v2 <= 1) ? static_cast<unsigned char>(v2) : 0xFF;
    dg[b] = (g >= 0 && g <= 2) ? static_cast<unsigned char>(g) : 0xFF;
  }

  IntegerVector t_fin_down(n, NA_INTEGER), t_fin_up(n, NA_INTEGER);
  IntegerVector st_down(n, 0), st_up(n, 0);

  double total_edges = 0.0;
  double kept_edges_first = 0.0;
  double kept_edges_all = 0.0;
  double n_core_dirs = 0.0;
  double n_retried_dirs = 0.0;

  std::vector<unsigned char> x(M);
  std::vector<Edge> edges(M + 1), stack(M + 1);
  EventAccumulator acc;
  PairCurve cv[3];
  for (int b = 0; b < 3; b++) {
    cv[b].tc.reserve(M);
    cv[b].wc.reserve(M);
  }

  for (int dir = 0; dir < 2; dir++) {
    bool forward = (dir == 0);
    SweepGeometry g(pos_v, max_gap, forward);
    Pbwt pb(M, K);
    DecayCap dcap[3];
    IntegerVector& t_out = forward ? t_fin_down : t_fin_up;
    IntegerVector& st_out = forward ? st_down : st_up;

    for (int r = 0; r < n; r++) {
      int s = forward ? r : n - 1 - r;
      const unsigned char* col = base + nrow_fbm * col_idx[s];
      if (phased) {
        for (int i = 0; i < n_ind; i++) {
          unsigned char b = col[row_idx[i]];
          x[2 * i] = h1[b];
          x[2 * i + 1] = h2[b];
        }
      } else {
        for (int i = 0; i < n_ind; i++) x[i] = dg[col[row_idx[i]]];
      }
      pb.update(r, x.data());
      if (!core_v[s]) continue;

      const int* m = pb.cnt;
      int q = r;
      int T_m = g.first_max_extend(q, max_extend, stat);
      int t_cap = std::min(q, T_m);

      if (xp || stat == 2) {
        if (xp) {
          if (m[0] == M || m[1] == M || m[2] == M) continue;
        } else {
          if (m[0] == M || m[1] == M) continue;
        }
        n_core_dirs += 1.0;
        cv[0].m = M;
        cv[0].P0 = n_pairs(m[0]) + n_pairs(m[1]) + n_pairs(m[2]);
        double H0 = cv[0].H(cv[0].P0);
        int T_pool;
        int attempt = 0;
        for (int cap = dcap[0].first(q, t_cap, true);;
             cap = DecayCap::next(cap, t_cap)) {
          attempt++;
          acc.ensure(cap);
          int kept = 0;
          if (xp) {
            kept = edge_events_counted(pb.d.data(), M, q, cap, edges.data(),
                                       stack.data(), acc);
            if (attempt == 1) {
              total_edges += (M - 1);
              kept_edges_first += kept;
            }
          } else {
            for (int b = 0, start = 0; b < 2; start += m[b], b++) {
              kept += edge_events_counted(pb.d.data() + start, m[b], q, cap,
                                          edges.data(), stack.data(), acc);
            }
            if (attempt == 1) {
              total_edges += std::max(0, m[0] - 1) + std::max(0, m[1] - 1);
              kept_edges_first += kept;
            }
          }
          kept_edges_all += kept;
          acc.extract(cv[0]);
          T_pool = cv[0].first_decay(cutoff, H0);
          if (cap >= t_cap || T_pool != T_INF) break;
        }
        if (attempt > 1) n_retried_dirs += 1.0;
        dcap[0].update(q, T_pool);
        int T_end = std::min(T_pool, T_m);
        int T_fin = std::min(T_end, q);
        int G = g.first_gap(q);
        t_out[s] = T_fin;
        if (G <= T_fin) st_out[s] = 3;
        else if (T_end > q && !trunc_ok) st_out[s] = 2;
        else st_out[s] = 1;
      } else {
        int b_der = phased ? 1 : 2;
        int b_anc = 0;
        if (m[0] == M || m[b_der] == M) continue;
        if (!phased && (m[1] / static_cast<double>(M)) > 1.0 - maf) {
          st_out[s] = 4;
          continue;
        }
        if (m[b_der] < 2 || m[0] < 2) {
          st_out[s] = 5;
          continue;
        }
        n_core_dirs += 1.0;
        int start[3] = {0, m[0], m[0] + m[1]};
        int cap[3] = {0, 0, 0};
        bool retried = false;
        auto build = [&](int b, int c, bool first_try) {
          cap[b] = c;
          acc.ensure(c);
          cv[b].P0 = n_pairs(m[b]);
          cv[b].m = m[b];
          int kept = edge_events_counted(pb.d.data() + start[b], m[b], q, c,
                                         edges.data(), stack.data(), acc);
          acc.extract(cv[b]);
          if (first_try) {
            total_edges += std::max(0, m[b] - 1);
            kept_edges_first += kept;
          }
          kept_edges_all += kept;
        };
        if (phased) {
          build(b_anc, dcap[b_anc].first(q, t_cap, false), true);
          build(b_der, dcap[b_der].first(q, t_cap, false), true);
        } else {
          int c = std::max(dcap[b_anc].first(q, t_cap, false),
                           dcap[b_der].first(q, t_cap, false));
          build(b_anc, c, true);
          build(b_der, c, true);
        }
        int T_d = cv[b_der].first_decay(cutoff, 1.0);
        while (T_d == T_INF && cap[b_der] < t_cap) {
          retried = true;
          build(b_der, DecayCap::next(cap[b_der], t_cap), false);
          T_d = cv[b_der].first_decay(cutoff, 1.0);
        }
        int T_a = cv[b_anc].first_decay(cutoff, 1.0);
        while (T_a == T_INF && cap[b_anc] < t_cap) {
          retried = true;
          build(b_anc, DecayCap::next(cap[b_anc], t_cap), false);
          T_a = cv[b_anc].first_decay(cutoff, 1.0);
        }
        if (retried) n_retried_dirs += 1.0;
        dcap[b_der].update(q, T_d);
        dcap[b_anc].update(q, T_a);
        int T_star = std::max(T_d, T_a);
        int T_end = std::min(T_star, T_m);
        int T_fin = std::min(T_end, q);
        int G = g.first_gap(q);
        t_out[s] = T_fin;
        if (G <= T_fin) st_out[s] = 3;
        else if (T_end > q && !trunc_ok) st_out[s] = 2;
        else st_out[s] = 1;
      }
    }
  }

  return List::create(
    _["t_fin_down"] = t_fin_down,
    _["t_fin_up"] = t_fin_up,
    _["status_down"] = st_down,
    _["status_up"] = st_up,
    _["total_edges"] = total_edges,
    _["kept_edges_first"] = kept_edges_first,
    _["kept_edges_all"] = kept_edges_all,
    _["n_core_dirs"] = n_core_dirs,
    _["n_retried_dirs"] = n_retried_dirs
  );
}
