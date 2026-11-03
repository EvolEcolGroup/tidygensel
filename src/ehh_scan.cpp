/******************************************************************************/
// EHH-based scans (iHS, nSL, XP-EHH, XP-nSL) with a positional
// Burrows-Wheeler transform (PBWT).
//
// The definitions follow selscan (v2.0, Szpiech & Hernandez 2014; Szpiech
// 2024 for unphased data). See DECISIONS.md and the vignette for the few
// places where selscan versions differ.
//
// Algorithm
// ---------
// selscan extends haplotypes outwards from each core locus, one locus at a
// time, until EHH decays below the cutoff: each core costs O(n_hap * L), where
// L is the number of loci needed for EHH to decay. Here, instead, each
// chromosome is swept once in each direction, keeping the haplotypes sorted
// by the sequence read backwards from the current locus (the PBWT of Durbin
// 2014), together with the divergence array, i.e. how far back each
// haplotype matches its predecessor in the sorted order. The number of loci
// over which two haplotypes match, starting from the current locus, is then
// the minimum of the divergences between them in the sorted order. At a core
// locus we thus know, for every pair of haplotypes, how far their shared
// haplotype extends, and EHH at any distance is the fraction of pairs whose
// match extends at least that far. The pairs attributed to each adjacent edge
// are counted in O(n_hap) with a monotone stack, and the EHH curve is a step
// function with at most n_hap - 1 steps, so that its trapezoid integral (with
// selscan's cutoff, gap and truncation rules) takes O(n_hap log n_hap) per core,
// independently of L. A sweep costs O(n_hap) per locus.
//
// The genotypes are read directly from the file backed matrix (one column per
// locus), and decoded through look up tables (phased: allele of the first and
// second haplotype for each byte; unphased: dosage for each byte, as given by
// code256). Memory is O(n_hap) per sweep, plus the outputs.
//
// Unphased data are treated as in selscan 2.0: each individual is a
// "haplotype" whose alleles are its genotypes (0, 1, 2), so that EHH is the
// homozygosity of multilocus genotypes.
/******************************************************************************/

#include <Rcpp.h>
#include <bigstatsr/BMAcc.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::depends(bigstatsr, rmio)]]

static const int T_INF = std::numeric_limits<int>::max();

// status of a core locus in one direction
enum ScanStatus {
  ST_NOT_CORE = 0,
  ST_OK = 1,
  ST_EDGE = 2, // reached the end of the chromosome before EHH decayed
  ST_GAP = 3,  // reached a gap larger than max_gap before EHH decayed
  ST_HETS = 4  // unphased only: too many heterozygotes at the core
};

/******************************************************************************/
// Parameters shared by all tasks

struct ScanParams {
  int stat;          // 0 = EHH-based (iHS, XP-EHH), 1 = SNP-based (nSL, XP-nSL)
  bool phased;       // phased haplotypes (TRUE) or multilocus genotypes (FALSE)
  double cutoff;     // EHH cutoff (selscan uses 0 for nSL)
  double max_extend; // in bp (EHH-based) or in loci (SNP-based); <= 0 for none
  double gap_scale;  // in bp
  double max_gap;    // in bp
  bool trunc_ok;
  bool alt;          // homozygosity as sum of squared frequencies
  double maf;        // used for the "too many hets" check of unphased data
};

/******************************************************************************/
// Input of a task: one chromosome for one population (or a pair of
// populations, for XP statistics)

struct ScanTask {
  std::vector<size_t> rows;          // 0-based FBM rows of the individuals
  std::vector<int> pop;              // population (0 or 1) of each individual
  std::vector<size_t> cols;          // 0-based FBM columns of the loci, in order
  std::vector<double> pos;           // physical position of each locus
  std::vector<double> gpos;          // genetic position of each locus
  std::vector<int> is_core;          // whether each locus is a core
  // outputs, one row per locus (column major, n_loci rows)
  double* out;                       // values
  int n_out_cols;
  int* status;                       // n_loci x 2 (downstream, upstream)
  int error;                         // 0 if OK, 1 if a missing genotype was found
};

/******************************************************************************/
// Step function of EHH from a core: P(t) is the number of pairs of
// haplotypes that match over the core and the next t loci. It starts at P0
// (t = 0) and loses w[j] pairs at offset t[j] (ascending).

struct PairCurve {
  double P0;
  std::vector<int> tc;
  std::vector<double> wc;
  double m;   // number of haplotypes in the sample
  bool alt;

  // homozygosity (EHH) given the number of matching pairs
  inline double H(double P) const {
    if (alt) {
      // sum of squared frequencies: (m + 2 P) / m^2
      return (m > 0) ? (m + 2.0 * P) / (m * m) : 0.0;
    }
    double Z = m * (m - 1.0) / 2.0;
    return (Z > 0) ? P / Z : 0.0;
  }

  // EHH at offset t (t >= 0)
  double at(int t) const {
    double P = P0;
    for (size_t j = 0; j < tc.size() && tc[j] <= t; j++) P -= wc[j];
    return H(P);
  }

  // first offset t >= 1 at which EHH <= cutoff (T_INF if never within the
  // recorded change points), or 0 if EHH at the core (H0) is already <=
  // cutoff (selscan then never enters its loop)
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

// sort the (offset, weight) pairs and merge equal offsets
static void finalise_curve(std::vector<std::pair<int, double>>& ev,
                           PairCurve& cv) {
  std::sort(ev.begin(), ev.end(),
            [](const std::pair<int, double>& a,
               const std::pair<int, double>& b) { return a.first < b.first; });
  cv.tc.clear();
  cv.wc.clear();
  for (size_t i = 0; i < ev.size(); i++) {
    if (!cv.tc.empty() && cv.tc.back() == ev[i].first) {
      cv.wc.back() += ev[i].second;
    } else {
      cv.tc.push_back(ev[i].first);
      cv.wc.push_back(ev[i].second);
    }
  }
}

/******************************************************************************/
// Number of pairs attributed to each edge of a sorted list: for edges
// len[1..m-1] (len[i] is the match length between items i-1 and i), the
// number of pairs (i, j), i < j, whose minimum over len[i+1..j] is attributed
// to edge k (the rightmost minimum). Results in w[1..m-1].

static void edge_pair_weights(const std::vector<int>& len, int m,
                              std::vector<double>& w,
                              std::vector<int>& stack,
                              std::vector<int>& left) {
  w.assign(m, 0.0);
  left.assign(m, 0);
  stack.clear();
  // previous edge with a strictly smaller value
  for (int k = 1; k < m; k++) {
    while (!stack.empty() && len[stack.back()] >= len[k]) stack.pop_back();
    left[k] = stack.empty() ? 0 : stack.back();
    stack.push_back(k);
  }
  stack.clear();
  // next edge with a smaller or equal value
  for (int k = m - 1; k >= 1; k--) {
    while (!stack.empty() && len[stack.back()] > len[k]) stack.pop_back();
    int right = stack.empty() ? m : stack.back();
    stack.push_back(k);
    w[k] = static_cast<double>(k - left[k]) * static_cast<double>(right - k);
  }
}

/******************************************************************************/
// Geometry of one sweep: positions and distances in processing order

struct SweepGeometry {
  int n;                     // number of loci
  std::vector<double> dist;  // cumulative physical distance from step 0
  std::vector<double> cum;   // cumulative scaled distance from step 0
  std::vector<int> last_big; // last step u <= r with gap(u-1, u) > max_gap

  SweepGeometry(const ScanTask& task, const ScanParams& p, bool forward) {
    n = task.pos.size();
    dist.assign(n, 0.0);
    cum.assign(n, 0.0);
    last_big.assign(n, -1);
    for (int r = 1; r < n; r++) {
      int s = forward ? r : n - 1 - r;
      int s_prev = forward ? r - 1 : n - r;
      double gap = std::fabs(task.pos[s] - task.pos[s_prev]);
      double d = (p.stat == 1) ? 1.0 : std::fabs(task.gpos[s] - task.gpos[s_prev]);
      double scale = p.gap_scale / gap; // Inf if gap == 0, as in selscan
      if (scale > 1) scale = 1;
      dist[r] = dist[r - 1] + gap;
      cum[r] = cum[r - 1] + d * scale;
      last_big[r] = (gap > p.max_gap) ? r : last_big[r - 1];
    }
  }

  // first offset t >= 1 crossing a gap > max_gap, from the core at step q
  int first_gap(int q) const {
    int u = last_big[q];
    return (u >= 1) ? q - u + 1 : T_INF;
  }

  // first offset t >= 1 at which the extension reaches max_extend
  int first_max_extend(int q, double max_extend, int stat) const {
    if (stat == 1) {
      // in loci: the first t >= max_extend (at least 1, since the check
      // comes after each step); offsets never exceed n - 1, so any limit
      // >= n is no limit (this also avoids converting huge values to int)
      if (max_extend <= 0) return T_INF;
      double t = std::ceil(max_extend);
      if (t >= n) return T_INF;
      return std::max(1, static_cast<int>(t));
    }
    double me = max_extend;
    if (me <= 0) me = dist[n - 1]; // selscan: the whole chromosome
    // largest r < q with dist[q] - dist[r] >= me (selscan checks the
    // extension after each step, so that the first step is always taken,
    // even when me is 0, i.e. when the chromosome spans 0 bp)
    double target = dist[q] - me;
    if (target < 0) return T_INF;
    // upper_bound of target in dist[0..q-1]
    int r = static_cast<int>(
              std::upper_bound(dist.begin(), dist.begin() + q, target) -
              dist.begin()) - 1;
    if (r < 0) return T_INF;
    return q - r;
  }

  // scaled distance between the core (step q) and offset t
  inline double cd(int q, int t) const { return cum[q] - cum[q - t]; }
};

// trapezoid integral of EHH from offset 0 to offset T (selscan's iterative
// rule), with EHH at offset 0 equal to H0
static double integrate_curve(const PairCurve& cv, double H0, int T, int q,
                              const SweepGeometry& g) {
  if (T <= 0) return 0.0;
  double sum = 0.0;
  double prevH = H0;
  int tprev = 0;
  double P = cv.P0;
  size_t j = 0;
  size_t nc = cv.tc.size();
  while (true) {
    int ts = tprev + 1;
    while (j < nc && cv.tc[j] <= ts) P -= cv.wc[j++];
    double Hs = cv.H(P);
    sum += 0.5 * (g.cd(q, ts) - g.cd(q, ts - 1)) * (Hs + prevH);
    if (ts >= T) break;
    int tnext = (j < nc) ? cv.tc[j] : T_INF;
    int te = (tnext == T_INF) ? T : std::min(T, tnext - 1);
    if (te > ts) sum += Hs * (g.cd(q, te) - g.cd(q, ts));
    tprev = te;
    prevH = Hs;
    if (te >= T) break;
  }
  return sum;
}

/******************************************************************************/
// The PBWT state of a sweep

struct Pbwt {
  int M;             // number of haplotypes
  int K;             // number of alleles (2 phased, 3 unphased)
  std::vector<int> a, d, a_tmp, d_tmp;
  std::vector<int> cnt;

  Pbwt(int M, int K) : M(M), K(K), a(M), d(M, 0), a_tmp(M), d_tmp(M), cnt(K) {
    for (int i = 0; i < M; i++) a[i] = i;
  }

  // add step k, with allele x[h] (0..K-1) for haplotype h
  void update(int k, const std::vector<unsigned char>& x) {
    // count alleles to find the start of each bucket
    std::fill(cnt.begin(), cnt.end(), 0);
    for (int h = 0; h < M; h++) cnt[x[h]]++;
    int start[3] = {0, 0, 0};
    for (int s = 1; s < K; s++) start[s] = start[s - 1] + cnt[s - 1];
    int fill[3] = {start[0], start[1], start[2]};
    int p[3] = {k + 1, k + 1, k + 1};
    for (int i = 0; i < M; i++) {
      int h = a[i];
      int dv = d[i];
      for (int s = 0; s < K; s++) {
        if (dv > p[s]) p[s] = dv;
      }
      int s = x[h];
      a_tmp[fill[s]] = h;
      d_tmp[fill[s]] = p[s];
      fill[s]++;
      p[s] = 0;
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }
};

/******************************************************************************/
// Decoding of a column of genotypes into haplotype alleles

struct Decoder {
  bool phased;
  int lut1[256];
  int lut2[256];
  int lutg[256];

  Decoder(bool phased, const IntegerMatrix& lut_phased,
          const IntegerVector& lut_unphased) : phased(phased) {
    for (int b = 0; b < 256; b++) {
      int v1 = lut_phased(b, 0);
      int v2 = lut_phased(b, 1);
      lut1[b] = (v1 == NA_INTEGER) ? -1 : v1;
      lut2[b] = (v2 == NA_INTEGER) ? -1 : v2;
      int g = lut_unphased[b];
      lutg[b] = (g == NA_INTEGER) ? -1 : g;
    }
  }

  // returns false if a missing genotype is found
  bool decode(const unsigned char* col, const std::vector<size_t>& rows,
              std::vector<unsigned char>& x) const {
    size_t n = rows.size();
    if (phased) {
      for (size_t i = 0; i < n; i++) {
        unsigned char b = col[rows[i]];
        int h1 = lut1[b], h2 = lut2[b];
        if (h1 < 0 || h2 < 0) return false;
        x[2 * i] = h1;
        x[2 * i + 1] = h2;
      }
    } else {
      for (size_t i = 0; i < n; i++) {
        int g = lutg[col[rows[i]]];
        if (g < 0) return false;
        x[i] = g;
      }
    }
    return true;
  }
};

/******************************************************************************/
// Single-population scan (iHS, nSL) for one sweep

// Output columns (per direction, offset by 0 for downstream and n_val for
// upstream):
// phased: ihh_derived, ihh_ancestral
// unphased: ihh_2 (hom. derived), ihh_0 (hom. ancestral),
//           ihh_not2 (non hom. derived), ihh_not0 (non hom. ancestral)

static void sweep_single(ScanTask& task, const ScanParams& p,
                         const Decoder& dec, const unsigned char* base,
                         size_t nrow_fbm, bool forward) {
  int n = task.cols.size();
  int n_ind = task.rows.size();
  int M = p.phased ? 2 * n_ind : n_ind;
  int K = p.phased ? 2 : 3;
  int n_val = p.phased ? 2 : 4;
  int dir = forward ? 0 : 1; // forward sweep = downstream extension
  if (M == 0) return; // no haplotypes: no core can be scored
  SweepGeometry g(task, p, forward);
  Pbwt pb(M, K);
  std::vector<unsigned char> x(M);
  std::vector<int> len(M);
  std::vector<double> w;
  std::vector<int> stack, left;
  std::vector<std::pair<int, double>> ev[3];
  PairCurve cv[3];
  std::vector<int> block_of(M);

  for (int r = 0; r < n; r++) {
    int s = forward ? r : n - 1 - r;
    const unsigned char* col = base + nrow_fbm * task.cols[s];
    if (!dec.decode(col, task.rows, x)) {
      task.error = 1;
      return;
    }
    pb.update(r, x);
    if (!task.is_core[s]) continue;

    int q = r;
    // match lengths of adjacent haplotypes (in loci beyond the core);
    // -1 means that they differ at the core
    for (int i = 1; i < M; i++) len[i] = q - pb.d[i];
    len[0] = -1;
    edge_pair_weights(len, M, w, stack, left);

    // counts of each allele at the core
    int m[3] = {0, 0, 0};
    for (int i = 0; i < M; i++) m[x[pb.a[i]]]++;

    // the largest offset that can be needed
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    // EHH curve within each allele (block of the sorted order)
    for (int b = 0; b < K; b++) {
      ev[b].clear();
      cv[b].P0 = 0;
      cv[b].m = m[b];
      cv[b].alt = p.alt;
    }
    {
      int i = 0;
      for (int b = 0; b < K; b++) {
        for (int c = 0; c < m[b]; c++, i++) block_of[i] = b;
      }
    }
    for (int i = 1; i < M; i++) {
      if (len[i] < 0) continue;
      int b = block_of[i];
      cv[b].P0 += w[i];
      // the pair stops matching at offset len + 1
      if (len[i] < t_cap) ev[b].emplace_back(len[i] + 1, w[i]);
    }
    for (int b = 0; b < K; b++) finalise_curve(ev[b], cv[b]);

    double* out = task.out;
    int* status = task.status + dir * n;
    int base_col = dir * n_val;

    int b_der = p.phased ? 1 : 2;
    int b_anc = 0;
    double cutoff = p.cutoff;

    if (!p.phased) {
      double freq_het = m[1] / static_cast<double>(M);
      if (freq_het > 1 - p.maf) {
        status[s] = ST_HETS;
        continue;
      }
    }

    // EHH starts at 1 at the core (as in selscan)
    int T_d = cv[b_der].first_decay(cutoff, 1.0);
    int T_a = cv[b_anc].first_decay(cutoff, 1.0);
    int T_star = std::max(T_d, T_a);
    int T_end = std::min(T_star, T_m);
    int T_fin = std::min(T_end, q);
    int G = g.first_gap(q);
    if (G <= T_fin) {
      status[s] = ST_GAP;
      continue;
    }
    if (T_end > q && !p.trunc_ok) {
      status[s] = ST_EDGE;
      continue;
    }
    status[s] = ST_OK;
    out[(base_col + 0) * n + s] =
      integrate_curve(cv[b_der], 1.0, std::min(T_d, T_fin), q, g);
    out[(base_col + 1) * n + s] =
      integrate_curve(cv[b_anc], 1.0, std::min(T_a, T_fin), q, g);
    if (!p.phased) {
      // non-derived (0 and 1) and non-ancestral (1 and 2) individuals:
      // merge the curves of the two blocks
      for (int which = 0; which < 2; which++) {
        int b1 = (which == 0) ? 0 : 2;
        PairCurve cc;
        cc.alt = p.alt;
        cc.m = m[b1] + m[1];
        cc.P0 = cv[b1].P0 + cv[1].P0;
        std::vector<std::pair<int, double>> evc;
        for (size_t j = 0; j < cv[b1].tc.size(); j++)
          evc.emplace_back(cv[b1].tc[j], cv[b1].wc[j]);
        for (size_t j = 0; j < cv[1].tc.size(); j++)
          evc.emplace_back(cv[1].tc[j], cv[1].wc[j]);
        finalise_curve(evc, cc);
        out[(base_col + 2 + which) * n + s] =
          integrate_curve(cc, 1.0, T_fin, q, g);
      }
    }
  }
}

/******************************************************************************/
// Cross-population scan (XP-EHH, XP-nSL) for one sweep

// Output columns (per direction): ihh_pop1, ihh_pop2

static void sweep_xp(ScanTask& task, const ScanParams& p, const Decoder& dec,
                     const unsigned char* base, size_t nrow_fbm,
                     bool forward) {
  int n = task.cols.size();
  int n_ind = task.rows.size();
  int M = p.phased ? 2 * n_ind : n_ind;
  int K = p.phased ? 2 : 3;
  int n_val = 2;
  int dir = forward ? 0 : 1;
  if (M == 0) return; // no haplotypes: no core can be scored
  SweepGeometry g(task, p, forward);
  Pbwt pb(M, K);
  std::vector<unsigned char> x(M);
  std::vector<int> hap_pop(M);
  for (int i = 0; i < n_ind; i++) {
    if (p.phased) {
      hap_pop[2 * i] = task.pop[i];
      hap_pop[2 * i + 1] = task.pop[i];
    } else {
      hap_pop[i] = task.pop[i];
    }
  }
  int m_pop[2] = {0, 0};
  for (int h = 0; h < M; h++) m_pop[hap_pop[h]]++;

  std::vector<int> len(M), sub_len[2];
  sub_len[0].resize(M);
  sub_len[1].resize(M);
  std::vector<double> w;
  std::vector<int> stack, left;
  std::vector<std::pair<int, double>> ev;
  PairCurve cv_pool, cv_pop[2];

  for (int r = 0; r < n; r++) {
    int s = forward ? r : n - 1 - r;
    const unsigned char* col = base + nrow_fbm * task.cols[s];
    if (!dec.decode(col, task.rows, x)) {
      task.error = 1;
      return;
    }
    pb.update(r, x);
    if (!task.is_core[s]) continue;
    {
      // a core must segregate in the pooled sample: for unphased data, loci
      // where all individuals share the same genotype (e.g. all
      // heterozygous) are not cores, although both alleles are present
      int n_al[3] = {0, 0, 0};
      for (int h = 0; h < M; h++) n_al[x[h]]++;
      if (n_al[0] == M || n_al[1] == M || n_al[2] == M) continue;
    }

    int q = r;
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    for (int i = 1; i < M; i++) len[i] = q - pb.d[i];
    len[0] = -1;

    // pooled curve
    edge_pair_weights(len, M, w, stack, left);
    ev.clear();
    cv_pool.P0 = 0;
    cv_pool.m = M;
    cv_pool.alt = p.alt;
    for (int i = 1; i < M; i++) {
      if (len[i] < 0) continue;
      cv_pool.P0 += w[i];
      if (len[i] < t_cap) ev.emplace_back(len[i] + 1, w[i]);
    }
    finalise_curve(ev, cv_pool);

    // curves of each population: the match length between consecutive
    // haplotypes of a population is the minimum of the pooled match lengths
    // between them
    for (int k = 0; k < 2; k++) {
      int mk = 0;
      int runmin = T_INF;
      for (int i = 0; i < M; i++) {
        if (i > 0) runmin = std::min(runmin, len[i]);
        if (hap_pop[pb.a[i]] == k) {
          sub_len[k][mk] = (mk == 0) ? -1 : runmin;
          mk++;
          runmin = T_INF;
        }
      }
      edge_pair_weights(sub_len[k], mk, w, stack, left);
      ev.clear();
      cv_pop[k].P0 = 0;
      cv_pop[k].m = mk;
      cv_pop[k].alt = p.alt;
      for (int i = 1; i < mk; i++) {
        if (sub_len[k][i] < 0) continue;
        cv_pop[k].P0 += w[i];
        if (sub_len[k][i] < t_cap) ev.emplace_back(sub_len[k][i] + 1, w[i]);
      }
      finalise_curve(ev, cv_pop[k]);
    }

    int* status = task.status + dir * n;
    int base_col = dir * n_val;
    double* out = task.out;

    // selscan integrates while the pooled EHH is above the cutoff
    int T_pool = cv_pool.first_decay(p.cutoff, cv_pool.at(0));
    int T_end = std::min(T_pool, T_m);
    int T_fin = std::min(T_end, q);
    int G = g.first_gap(q);
    if (G <= T_fin) {
      status[s] = ST_GAP;
      continue;
    }
    if (T_end > q && !p.trunc_ok) {
      status[s] = ST_EDGE;
      continue;
    }
    status[s] = ST_OK;
    for (int k = 0; k < 2; k++) {
      out[(base_col + k) * n + s] =
        integrate_curve(cv_pop[k], cv_pop[k].at(0), T_fin, q, g);
    }
  }
}

/******************************************************************************/

//' Scan for EHH-based statistics (internal)
//'
//' @param BM the FBM.code256 (an environment)
//' @param tasks a list of tasks, each a list with elements rows (1-based FBM
//'   rows), pop (0/1 population of each row, for XP statistics), cols
//'   (1-based FBM columns), pos, gpos and is_core
//' @param lut_phased integer matrix 256 x 2 of haplotype alleles per byte
//' @param lut_unphased integer vector of 256 dosages per byte
//' @param params a list of parameters
//' @param n_cores number of threads
//' @returns a list (one element per task) of lists with elements values
//'   (matrix) and status (matrix, downstream and upstream)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List ehh_scan_cpp(Environment BM, List tasks, IntegerMatrix lut_phased,
                  IntegerVector lut_unphased, List params, int n_cores) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* base =
    static_cast<const unsigned char*>(xpBM->matrix());
  size_t nrow_fbm = xpBM->nrow();
  size_t ncol_fbm = xpBM->ncol();

  ScanParams p;
  p.stat = as<int>(params["stat"]);
  p.phased = as<bool>(params["phased"]);
  p.cutoff = as<double>(params["cutoff"]);
  p.max_extend = as<double>(params["max_extend"]);
  p.gap_scale = as<double>(params["gap_scale"]);
  p.max_gap = as<double>(params["max_gap"]);
  p.trunc_ok = as<bool>(params["trunc_ok"]);
  p.alt = as<bool>(params["alt"]);
  p.maf = as<double>(params["maf"]);
  bool xp = as<bool>(params["xp"]);

  Decoder dec(p.phased, lut_phased, lut_unphased);

  int n_tasks = tasks.size();
  int n_val = xp ? 2 : (p.phased ? 2 : 4);
  std::vector<ScanTask> tk(n_tasks);
  List res(n_tasks);
  for (int i = 0; i < n_tasks; i++) {
    List ti = tasks[i];
    IntegerVector rows = ti["rows"];
    IntegerVector cols = ti["cols"];
    NumericVector pos = ti["pos"];
    NumericVector gpos = ti["gpos"];
    LogicalVector is_core = ti["is_core"];
    int n = cols.size();
    if (pos.size() != n || gpos.size() != n || is_core.size() != n) {
      stop("inconsistent lengths in task %d", i + 1);
    }
    ScanTask& t = tk[i];
    t.rows.resize(rows.size());
    for (int j = 0; j < rows.size(); j++) {
      if (rows[j] < 1 || static_cast<size_t>(rows[j]) > nrow_fbm)
        stop("row index out of bounds");
      t.rows[j] = rows[j] - 1;
    }
    if (xp) {
      IntegerVector pop = ti["pop"];
      t.pop.assign(pop.begin(), pop.end());
    }
    t.cols.resize(n);
    for (int j = 0; j < n; j++) {
      if (cols[j] < 1 || static_cast<size_t>(cols[j]) > ncol_fbm)
        stop("column index out of bounds");
      t.cols[j] = cols[j] - 1;
    }
    t.pos.assign(pos.begin(), pos.end());
    t.gpos.assign(gpos.begin(), gpos.end());
    t.is_core.assign(is_core.begin(), is_core.end());
    NumericMatrix vals(n, 2 * n_val);
    std::fill(vals.begin(), vals.end(), NA_REAL);
    IntegerMatrix status(n, 2);
    t.out = vals.begin();
    t.n_out_cols = 2 * n_val;
    t.status = status.begin();
    t.error = 0;
    res[i] = List::create(_["values"] = vals, _["status"] = status);
  }

  int n_jobs = 2 * n_tasks;
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) num_threads(n_cores)
#endif
  for (int job = 0; job < n_jobs; job++) {
    ScanTask& t = tk[job / 2];
    bool forward = (job % 2) == 0;
    if (xp) {
      sweep_xp(t, p, dec, base, nrow_fbm, forward);
    } else {
      sweep_single(t, p, dec, base, nrow_fbm, forward);
    }
  }

  for (int i = 0; i < n_tasks; i++) {
    if (tk[i].error) {
      stop("missing genotypes found in task %d; EHH-based statistics "
           "require complete data", i + 1);
    }
  }
  return res;
}

/******************************************************************************/

//' Count genotypes of each class per locus (internal)
//'
//' @param BM the FBM.code256
//' @param rows_list list of 1-based FBM rows, one element per group
//' @param cols 1-based FBM columns
//' @param lut_unphased integer vector of 256 dosages per byte (NA missing)
//' @param n_cores number of threads
//' @returns a list (one element per group) of integer matrices with one row
//'   per locus and four columns (n0, n1, n2, n_missing)
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List genotype_counts_cpp(Environment BM, List rows_list, IntegerVector cols,
                         IntegerVector lut_unphased, int n_cores) {
  XPtr<FBM> xpBM = BM["address"];
  const unsigned char* base =
    static_cast<const unsigned char*>(xpBM->matrix());
  size_t nrow_fbm = xpBM->nrow();
  size_t ncol_fbm = xpBM->ncol();
  int lut[256];
  for (int b = 0; b < 256; b++) {
    int g = lut_unphased[b];
    lut[b] = (g == NA_INTEGER || g < 0 || g > 2) ? 3 : g;
  }
  int n = cols.size();
  std::vector<size_t> cols0(n);
  for (int j = 0; j < n; j++) {
    if (cols[j] < 1 || static_cast<size_t>(cols[j]) > ncol_fbm)
      stop("column index out of bounds");
    cols0[j] = cols[j] - 1;
  }
  int n_groups = rows_list.size();
  List res(n_groups);
  for (int k = 0; k < n_groups; k++) {
    IntegerVector rows = rows_list[k];
    std::vector<size_t> rows0(rows.size());
    for (int i = 0; i < rows.size(); i++) {
      if (rows[i] < 1 || static_cast<size_t>(rows[i]) > nrow_fbm)
        stop("row index out of bounds");
      rows0[i] = rows[i] - 1;
    }
    IntegerMatrix counts(n, 4);
    int* pc = counts.begin();
    size_t n_rows = rows0.size();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_cores)
#endif
    for (int j = 0; j < n; j++) {
      const unsigned char* col = base + nrow_fbm * cols0[j];
      int c[4] = {0, 0, 0, 0};
      for (size_t i = 0; i < n_rows; i++) c[lut[col[rows0[i]]]]++;
      for (int v = 0; v < 4; v++) pc[v * n + j] = c[v];
    }
    res[k] = counts;
  }
  return res;
}
