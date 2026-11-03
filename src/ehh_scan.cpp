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
// function with at most n_hap - 1 steps (read in increasing order of offset
// from a bitset of the offsets, without sorting), so that its trapezoid
// integral (with selscan's cutoff, gap and truncation rules) takes
// O(n_hap + L / 64) per core. A sweep costs O(n_hap) per locus.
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
  int stat;          // 0 = EHH-based (iHS, XP-EHH), 1 = SNP-based (nSL,
                     // XP-nSL), 2 = iHH12 (EHH-based)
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

/******************************************************************************/
// Accumulator of the (offset, weight) events of a curve. The weights are
// summed in a dense array indexed by offset, and the offsets that received a
// weight are marked in a bitset, so that the curve (offsets in increasing
// order, weights of equal offsets merged) is read in O(number of events +
// largest offset / 64), without sorting the events. The weights are numbers
// of pairs of haplotypes, summed exactly as integers, so that the curve is
// the same as when the events are sorted and merged as doubles (integers
// below 2^53 are represented and added exactly).

struct EventAccumulator {
  std::vector<int64_t> wsum;  // summed weight of each offset
  std::vector<uint64_t> bits; // offsets with a weight
  size_t lo, hi;              // range of words of bits that can be non-zero

  // offsets will be in 0..max_offset
  void init(int max_offset) {
    wsum.assign(max_offset + 1, 0);
    bits.assign(max_offset / 64 + 1, 0);
    lo = bits.size();
    hi = 0;
  }

  inline void add(int t, int64_t w) {
    wsum[t] += w;
    size_t k = static_cast<size_t>(t) >> 6;
    bits[k] |= static_cast<uint64_t>(1) << (t & 63);
    lo = std::min(lo, k);
    hi = std::max(hi, k);
  }

  // move the events into the step function cv, and reset
  void extract(PairCurve& cv) {
    cv.tc.clear();
    cv.wc.clear();
    for (size_t k = lo; k <= hi && k < bits.size(); k++) {
      uint64_t b = bits[k];
      bits[k] = 0;
      while (b) {
        int t = static_cast<int>(k << 6) + __builtin_ctzll(b);
        b &= b - 1;
        cv.tc.push_back(t);
        cv.wc.push_back(static_cast<double>(wsum[t]));
        wsum[t] = 0;
      }
    }
    lo = bits.size();
    hi = 0;
  }
};

// merge two step functions (offsets in increasing order) into out
static void merge_curves(const PairCurve& a, const PairCurve& b,
                         PairCurve& out) {
  out.tc.clear();
  out.wc.clear();
  size_t i = 0, j = 0, na = a.tc.size(), nb = b.tc.size();
  while (i < na && j < nb) {
    if (a.tc[i] < b.tc[j]) {
      out.tc.push_back(a.tc[i]);
      out.wc.push_back(a.wc[i++]);
    } else if (b.tc[j] < a.tc[i]) {
      out.tc.push_back(b.tc[j]);
      out.wc.push_back(b.wc[j++]);
    } else {
      out.tc.push_back(a.tc[i]);
      out.wc.push_back(a.wc[i++] + b.wc[j++]);
    }
  }
  for (; i < na; i++) {
    out.tc.push_back(a.tc[i]);
    out.wc.push_back(a.wc[i]);
  }
  for (; j < nb; j++) {
    out.tc.push_back(b.tc[j]);
    out.wc.push_back(b.wc[j]);
  }
}

/******************************************************************************/
// Number of pairs attributed to each edge of a sorted list of m items: edge
// k (1 <= k < m) joins items k - 1 and k, and len[k] is their match length
// (negative if they differ at the core; len[0] is not used). A pair (i, j),
// i < j, matches over the minimum of len[i+1..j], and is attributed to the
// rightmost edge with this minimum, so that edge k gets (k - left) *
// (right - k) pairs, where left is the previous edge with a strictly smaller
// length (0 if none) and right the next edge with a smaller or equal length
// (m if none). Both are found in a single pass with a monotone stack: when
// edge j is popped by edge k, right = k, and left is the edge below j in the
// stack. Each edge with len >= 0 adds its pairs to P0 and, if len < t_cap,
// an event (len + 1, pairs) to acc: these pairs stop matching at offset
// len + 1. st_idx and st_len (the stack) must have room for m + 1 items.

static void edge_events(const int* len, int m, int t_cap, int* st_idx,
                        int* st_len, EventAccumulator& acc, double& P0) {
  int64_t p0 = 0;
  // the stack holds edges (index and length) of increasing lengths, above a
  // sentinel (index 0, length -Inf); the last iteration pops all the edges
  st_idx[0] = 0;
  st_len[0] = std::numeric_limits<int>::min();
  int sp = 1;
  const int l_end = std::numeric_limits<int>::min() + 1;
  for (int k = 1; k <= m; k++) {
    int lk = (k < m) ? len[k] : l_end;
    while (st_len[sp - 1] >= lk) {
      --sp;
      int lj = st_len[sp];
      if (lj >= 0) {
        int j = st_idx[sp];
        int64_t w = static_cast<int64_t>(j - st_idx[sp - 1]) * (k - j);
        p0 += w;
        if (lj < t_cap) acc.add(lj + 1, w);
      }
    }
    if (k < m) {
      st_idx[sp] = k;
      st_len[sp] = lk;
      sp++;
    }
  }
  P0 += static_cast<double>(p0);
}

/******************************************************************************/
// The three curves of a cross-population core (pooled, population 0 and
// population 1) in a single stack pass over the pooled sorted order. The
// pairs attributed to edge j (popped by edge k, with the edge below it in
// the stack at index L) are the pairs of an item in [L, j - 1] and an item
// in [j, k - 1]; among them, (c1[j] - c1[L]) * (c1[k] - c1[j]) are pairs of
// haplotypes of population 1, where c1[i] is the number of haplotypes of
// population 1 among the first i items (and similarly for population 0).
// Each pair of haplotypes of a population is thus attributed to its
// rightmost minimal pooled edge, whose length is the match length of the
// pair, so that the weight of each offset is the same as with the sorted
// list of the haplotypes of that population alone.

struct EventAccumulator3 {
  std::vector<int64_t> wsum[3]; // pooled, population 0, population 1
  std::vector<uint64_t> bits;   // offsets with a weight (in any curve)
  size_t lo, hi;                // range of words of bits that can be non-zero

  // offsets will be in 0..max_offset
  void init(int max_offset) {
    for (int c = 0; c < 3; c++) wsum[c].assign(max_offset + 1, 0);
    bits.assign(max_offset / 64 + 1, 0);
    lo = bits.size();
    hi = 0;
  }

  // move the events into the three step functions (a curve only gets the
  // offsets where its weight is not zero), and reset
  void extract(PairCurve* cv) {
    for (int c = 0; c < 3; c++) {
      cv[c].tc.clear();
      cv[c].wc.clear();
    }
    for (size_t k = lo; k <= hi && k < bits.size(); k++) {
      uint64_t b = bits[k];
      bits[k] = 0;
      while (b) {
        int t = static_cast<int>(k << 6) + __builtin_ctzll(b);
        b &= b - 1;
        for (int c = 0; c < 3; c++) {
          int64_t w = wsum[c][t];
          if (w != 0) {
            cv[c].tc.push_back(t);
            cv[c].wc.push_back(static_cast<double>(w));
            wsum[c][t] = 0;
          }
        }
      }
    }
    lo = bits.size();
    hi = 0;
  }
};

// as edge_events(), for the pooled sorted order of m items, with c1 (m + 1
// values) the cumulative number of haplotypes of population 1; P0 gets the
// pairs of each curve
static void edge_events_xp(const int* len, const int* c1, int m, int t_cap,
                           int* st_idx, int* st_len, EventAccumulator3& acc,
                           double* P0) {
  int64_t* ws_pool = acc.wsum[0].data();
  int64_t* ws_0 = acc.wsum[1].data();
  int64_t* ws_1 = acc.wsum[2].data();
  uint64_t* bits = acc.bits.data();
  size_t lo = acc.lo, hi = acc.hi;
  int64_t p_pool = 0, p_0 = 0, p_1 = 0;
  st_idx[0] = 0;
  st_len[0] = std::numeric_limits<int>::min();
  int sp = 1;
  const int l_end = std::numeric_limits<int>::min() + 1;
  for (int k = 1; k <= m; k++) {
    int lk = (k < m) ? len[k] : l_end;
    while (st_len[sp - 1] >= lk) {
      --sp;
      int lj = st_len[sp];
      if (lj >= 0) {
        int j = st_idx[sp];
        int L = st_idx[sp - 1];
        int n_l = j - L, n_r = k - j;
        int l1 = c1[j] - c1[L], r1 = c1[k] - c1[j];
        int64_t w = static_cast<int64_t>(n_l) * n_r;
        int64_t w0 = static_cast<int64_t>(n_l - l1) * (n_r - r1);
        int64_t w1 = static_cast<int64_t>(l1) * r1;
        p_pool += w;
        p_0 += w0;
        p_1 += w1;
        if (lj < t_cap) {
          int t = lj + 1;
          ws_pool[t] += w;
          ws_0[t] += w0;
          ws_1[t] += w1;
          size_t kw = static_cast<size_t>(t) >> 6;
          bits[kw] |= static_cast<uint64_t>(1) << (t & 63);
          lo = std::min(lo, kw);
          hi = std::max(hi, kw);
        }
      }
    }
    if (k < m) {
      st_idx[sp] = k;
      st_len[sp] = lk;
      sp++;
    }
  }
  acc.lo = lo;
  acc.hi = hi;
  P0[0] += static_cast<double>(p_pool);
  P0[1] += static_cast<double>(p_0);
  P0[2] += static_cast<double>(p_1);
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
    if (K == 2) {
      update_2(k, x.data());
    } else {
      update_any(k, x);
    }
  }

  // two alleles: the same update with the state in scalars and
  // branchless selects (the bucket of each haplotype is unpredictable)
  void update_2(int k, const unsigned char* x) {
    int n1 = 0;
    for (int h = 0; h < M; h++) n1 += x[h];
    int f0 = 0, f1 = M - n1;
    int p0 = k + 1, p1 = k + 1;
    int* at = a_tmp.data();
    int* dt = d_tmp.data();
    const int* ap = a.data();
    const int* dp = d.data();
    for (int i = 0; i < M; i++) {
      int h = ap[i];
      int dv = dp[i];
      p0 = std::max(p0, dv);
      p1 = std::max(p1, dv);
      int s = x[h];
      int f = s ? f1 : f0;
      at[f] = h;
      dt[f] = s ? p1 : p0;
      f0 += 1 - s;
      f1 += s;
      p0 = s ? p0 : 0;
      p1 = s ? 0 : p1;
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }

  void update_any(int k, const std::vector<unsigned char>& x) {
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

// Each sweep function processes steps r_begin to r_end - 1 of a sweep,
// starting from the PBWT state pb after step r_begin - 1 (see ehh_scan_cpp)

static void sweep_single(ScanTask& task, const ScanParams& p,
                         const Decoder& dec, const unsigned char* base,
                         size_t nrow_fbm, bool forward, int r_begin,
                         int r_end, Pbwt& pb) {
  int n = task.cols.size();
  int n_ind = task.rows.size();
  int M = p.phased ? 2 * n_ind : n_ind;
  int K = p.phased ? 2 : 3;
  int n_val = p.phased ? 2 : 4;
  int dir = forward ? 0 : 1; // forward sweep = downstream extension
  if (M == 0) return; // no haplotypes: no core can be scored
  SweepGeometry g(task, p, forward);
  std::vector<unsigned char> x(M);
  std::vector<int> len(M);
  std::vector<int> st_idx(M + 1), st_len(M + 1);
  EventAccumulator acc;
  acc.init(n);
  PairCurve cv[3], cc;
  for (int b = 0; b < 3; b++) {
    cv[b].tc.reserve(M);
    cv[b].wc.reserve(M);
  }
  cc.tc.reserve(M);
  cc.wc.reserve(M);

  for (int r = r_begin; r < r_end; r++) {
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

    // counts of each allele at the core
    int m[3] = {0, 0, 0};
    for (int i = 0; i < M; i++) m[x[pb.a[i]]]++;

    // the largest offset that can be needed
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    // EHH curve within each allele: the haplotypes carrying allele b form
    // a block of the sorted order, and the edges between blocks have
    // len = -1, so that each block is a separate sorted list
    for (int b = 0, start = 0; b < K; start += m[b], b++) {
      cv[b].P0 = 0;
      cv[b].m = m[b];
      cv[b].alt = p.alt;
      edge_events(len.data() + start, m[b], t_cap, st_idx.data(),
                  st_len.data(), acc, cv[b].P0);
      acc.extract(cv[b]);
    }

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
        cc.alt = p.alt;
        cc.m = m[b1] + m[1];
        cc.P0 = cv[b1].P0 + cv[1].P0;
        merge_curves(cv[b1], cv[1], cc);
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
                     bool forward, int r_begin, int r_end, Pbwt& pb) {
  int n = task.cols.size();
  int n_ind = task.rows.size();
  int M = p.phased ? 2 * n_ind : n_ind;
  int n_val = 2;
  int dir = forward ? 0 : 1;
  if (M == 0) return; // no haplotypes: no core can be scored
  SweepGeometry g(task, p, forward);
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

  std::vector<int> len(M), c1(M + 1);
  std::vector<int> st_idx(M + 1), st_len(M + 1);
  EventAccumulator3 acc;
  acc.init(n);
  // pooled curve and curves of each population
  PairCurve cvs[3];
  PairCurve& cv_pool = cvs[0];
  PairCurve* cv_pop = cvs + 1;
  for (int c = 0; c < 3; c++) {
    cvs[c].tc.reserve(M);
    cvs[c].wc.reserve(M);
    cvs[c].alt = p.alt;
  }
  cv_pool.m = M;
  cv_pop[0].m = m_pop[0];
  cv_pop[1].m = m_pop[1];

  for (int r = r_begin; r < r_end; r++) {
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

    // match lengths of adjacent haplotypes in the pooled sorted order, and
    // cumulative counts of haplotypes of population 1
    const int* ap = pb.a.data();
    const int* dp = pb.d.data();
    c1[0] = 0;
    for (int i = 0; i < M; i++) {
      len[i] = q - dp[i];
      c1[i + 1] = c1[i] + hap_pop[ap[i]];
    }
    len[0] = -1;
    double P0[3] = {0, 0, 0};
    edge_events_xp(len.data(), c1.data(), M, t_cap, st_idx.data(),
                   st_len.data(), acc, P0);
    acc.extract(cvs);
    for (int c = 0; c < 3; c++) cvs[c].P0 = P0[c];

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
// iHH12 (selscan --ihh12; Torres et al. 2018) for one sweep

// A step function of the offset t: value h[j] for t in [t[j], t[j + 1]),
// with t[0] = 0
struct StepFunction {
  std::vector<int> t;
  std::vector<double> h;
};

// trapezoid integral of a step function from offset 0 to offset T
static double integrate_steps(const StepFunction& sf, int T, int q,
                              const SweepGeometry& g) {
  if (T <= 0) return 0.0;
  double sum = 0.0;
  size_t n = sf.t.size();
  size_t j = 0;
  double prevH = sf.h[0];
  int tprev = 0;
  while (true) {
    int ts = tprev + 1;
    while (j + 1 < n && sf.t[j + 1] <= ts) j++;
    double Hs = sf.h[j];
    sum += 0.5 * (g.cd(q, ts) - g.cd(q, ts - 1)) * (Hs + prevH);
    if (ts >= T) break;
    int tnext = (j + 1 < n) ? sf.t[j + 1] : T_INF;
    int te = (tnext == T_INF) ? T : std::min(T, tnext - 1);
    if (te > ts) sum += Hs * (g.cd(q, te) - g.cd(q, ts));
    tprev = te;
    prevH = Hs;
    if (te >= T) break;
  }
  return sum;
}

// Sizes of the blocks (groups of identical haplotypes) as adjacent edges of
// the sorted order are merged: counts of each size, and a bitset of the
// sizes present, to read the two largest blocks. Merging only creates larger
// blocks, so the largest size never decreases between reads.
struct BlockSizes {
  std::vector<int> cnt;
  std::vector<uint64_t> bits;
  int max_size;
  void reset(int M) {
    cnt.assign(M + 1, 0);
    bits.assign(M / 64 + 1, 0);
    max_size = 0;
    if (M > 0) {
      cnt[1] = M;
      bits[0] = static_cast<uint64_t>(1) << 1;
      max_size = 1;
    }
  }
  void add(int s) {
    if (cnt[s]++ == 0) bits[s >> 6] |= static_cast<uint64_t>(1) << (s & 63);
    if (s > max_size) max_size = s;
  }
  void remove(int s) {
    if (--cnt[s] == 0) bits[s >> 6] &= ~(static_cast<uint64_t>(1) << (s & 63));
  }
  // the largest size present that is <= s (0 if none)
  int largest_at_most(int s) const {
    if (s <= 0) return 0;
    int k = s >> 6;
    int r = s & 63;
    uint64_t w = bits[k];
    if (r < 63) w &= (static_cast<uint64_t>(1) << (r + 1)) - 1;
    while (true) {
      if (w) return (k << 6) + 63 - __builtin_clzll(w);
      if (k == 0) return 0;
      w = bits[--k];
    }
  }
  // the largest and second largest block sizes
  void top2(int& first, int& second) const {
    first = largest_at_most(max_size);
    if (first == 0) {
      second = 0;
      return;
    }
    second = (cnt[first] >= 2) ? first : largest_at_most(first - 1);
  }
};

// EHH12 from the number of matching pairs and the two largest blocks
static inline double ehh12_value(double P, int first, int second, double Z) {
  if (Z <= 0) return 0.0;
  auto c2 = [](double k) { return k * (k - 1.0) / 2.0; };
  return (P - c2(first) - c2(second) + c2(first + second)) / Z;
}

// EHH12 as a step function of the offset, up to offset T, from the match
// lengths of adjacent haplotypes in the sorted order (len[i], between i - 1
// and i; -1 if they differ at the core)
static void ehh12_steps(const std::vector<int>& len, int M, int T,
                        StepFunction& sf, BlockSizes& bs,
                        std::vector<int>& order, std::vector<int>& lo,
                        std::vector<int>& hi, std::vector<int>& lcount,
                        std::vector<std::pair<int, double>>& rev) {
  double Z = static_cast<double>(M) * (M - 1.0) / 2.0;
  // blocks are intervals of the sorted order: lo[i] is the first item of
  // the block ending at i, hi[i] the last item of the block starting at i
  lo.resize(M);
  hi.resize(M);
  for (int i = 0; i < M; i++) lo[i] = hi[i] = i;
  bs.reset(M);
  double P = 0;
  auto merge = [&](int k) {
    int L = lo[k - 1];
    int R = hi[k];
    int a = k - L;
    int b = R - k + 1;
    bs.remove(a);
    bs.remove(b);
    bs.add(a + b);
    P += static_cast<double>(a) * b;
    hi[L] = R;
    lo[R] = L;
  };
  // values in reverse order of offset: first the blocks at offset T
  // (edges with len >= T, merged in any order, since the blocks and the
  // number of pairs do not depend on the order), then adding edges of
  // decreasing length, ordered by a counting sort of the lengths < T
  // (or by a comparison sort when T is large compared with M)
  rev.clear();
  int T0 = std::max(T, 0);
  if (T0 <= 8 * M + 64) {
    lcount.assign(T0 + 1, 0);
    for (int i = 1; i < M; i++) {
      if (len[i] >= T0) {
        merge(i);
      } else if (len[i] >= 0) {
        lcount[len[i]]++;
      }
    }
    int n_order = 0;
    for (int l = T0 - 1; l >= 0; l--) {
      int c = lcount[l];
      lcount[l] = n_order; // first position of length l (decreasing order)
      n_order += c;
    }
    order.resize(n_order);
    for (int i = 1; i < M; i++) {
      if (len[i] >= 0 && len[i] < T0) order[lcount[len[i]]++] = i;
    }
  } else {
    order.clear();
    for (int i = 1; i < M; i++) {
      if (len[i] >= T0) {
        merge(i);
      } else if (len[i] >= 0) {
        order.push_back(i);
      }
    }
    std::sort(order.begin(), order.end(),
              [&len](int a, int b) { return len[a] > len[b]; });
  }
  size_t e = 0;
  int first, second;
  while (true) {
    // the blocks now hold for offsets in [next_len + 1, current upper end]
    int next_len = (e < order.size()) ? len[order[e]] : -1;
    bs.top2(first, second);
    rev.emplace_back(next_len + 1, ehh12_value(P, first, second, Z));
    if (e >= order.size()) break;
    int L = len[order[e]];
    while (e < order.size() && len[order[e]] == L) merge(order[e++]);
  }
  // reverse into ascending offsets (the first entry starts at offset 0)
  sf.t.clear();
  sf.h.clear();
  for (auto it = rev.rbegin(); it != rev.rend(); ++it) {
    if (!sf.t.empty() && it->first == sf.t.back()) {
      sf.h.back() = it->second;
    } else {
      sf.t.push_back(it->first);
      sf.h.push_back(it->second);
    }
  }
}

// Output columns (per direction): ihh12
static void sweep_ihh12(ScanTask& task, const ScanParams& p,
                        const Decoder& dec, const unsigned char* base,
                        size_t nrow_fbm, bool forward, int r_begin,
                        int r_end, Pbwt& pb) {
  int n = task.cols.size();
  int n_ind = task.rows.size();
  int M = 2 * n_ind;
  if (M == 0) return; // no haplotypes: no core can be scored
  int dir = forward ? 0 : 1;
  SweepGeometry g(task, p, forward);
  std::vector<unsigned char> x(M);
  std::vector<int> len(std::max(M, 1));
  std::vector<int> st_idx(M + 1), st_len(M + 1), order, lo, hi, lcount;
  std::vector<std::pair<int, double>> rev;
  EventAccumulator acc;
  acc.init(n);
  PairCurve cv;
  cv.tc.reserve(M);
  cv.wc.reserve(M);
  StepFunction sf;
  BlockSizes bs;

  for (int r = r_begin; r < r_end; r++) {
    int s = forward ? r : n - 1 - r;
    const unsigned char* col = base + nrow_fbm * task.cols[s];
    if (!dec.decode(col, task.rows, x)) {
      task.error = 1;
      return;
    }
    pb.update(r, x);
    if (!task.is_core[s]) continue;

    int q = r;
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);
    for (int i = 1; i < M; i++) len[i] = q - pb.d[i];
    len[0] = -1;

    // EHH1 of all haplotypes decides when to stop
    cv.P0 = 0;
    cv.m = M;
    cv.alt = false;
    edge_events(len.data(), M, t_cap, st_idx.data(), st_len.data(), acc,
                cv.P0);
    acc.extract(cv);
    double H0 = cv.at(0);
    int T_1 = cv.first_decay(p.cutoff, H0);
    int T_end = std::min(T_1, T_m);
    int T_fin = std::min(T_end, q);
    int* status = task.status + dir * n;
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
    ehh12_steps(len, M, T_fin, sf, bs, order, lo, hi, lcount, rev);
    task.out[dir * n + s] = integrate_steps(sf, T_fin, q, g);
  }
}

static void run_sweep(ScanTask& t, const ScanParams& p, const Decoder& dec,
                      const unsigned char* base, size_t nrow_fbm,
                      bool forward, int r_begin, int r_end, Pbwt& pb,
                      bool xp) {
  if (xp) {
    sweep_xp(t, p, dec, base, nrow_fbm, forward, r_begin, r_end, pb);
  } else if (p.stat == 2) {
    sweep_ihh12(t, p, dec, base, nrow_fbm, forward, r_begin, r_end, pb);
  } else {
    sweep_single(t, p, dec, base, nrow_fbm, forward, r_begin, r_end, pb);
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
  // minimum number of steps in a chunk of a sweep (see below)
  int min_chunk = params.containsElementNamed("min_chunk") ?
    std::max(1, as<int>(params["min_chunk"])) : 2000;

  Decoder dec(p.phased, lut_phased, lut_unphased);

  int n_tasks = tasks.size();
  // values per direction: 2 for XP (one per population), 1 for iHH12, 2 for
  // phased and 4 for unphased iHS/nSL
  int n_val = xp ? 2 : (p.stat == 2 ? 1 : (p.phased ? 2 : 4));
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

  // Each sweep (task x direction) is split into chunks of steps, processed
  // in parallel, when there are fewer sweeps than threads. The PBWT state at
  // the start of each chunk is obtained by a first pass over the preceding
  // steps (PBWT updates only), which spawns each chunk as soon as its state
  // is known, and processes the last chunk itself. The states are exact, so
  // that the results do not depend on the number of chunks.
  int n_sweeps = 2 * n_tasks;
  int K = (p.stat == 2 || p.phased) ? 2 : 3;
  int n_chunks_max = 1;
#ifdef _OPENMP
  if (n_cores > 1 && n_sweeps < 2 * n_cores) {
    n_chunks_max = (4 * n_cores + n_sweeps - 1) / n_sweeps;
  }
#endif
  ScanTask* tasks_p = tk.data();
#ifdef _OPENMP
#pragma omp parallel num_threads(n_cores)
#pragma omp single
#endif
  {
    for (int job = 0; job < n_sweeps; job++) {
#ifdef _OPENMP
#pragma omp task firstprivate(job)
#endif
      {
        ScanTask* tp = tasks_p + job / 2;
        bool forward = (job % 2) == 0;
        int n = tp->cols.size();
        int n_ind = tp->rows.size();
        int M = p.phased ? 2 * n_ind : n_ind;
        int n_chunks = std::max(1, std::min(n_chunks_max, n / min_chunk));
        Pbwt pb(M, K);
        std::vector<unsigned char> x(M);
        for (int c = 0; c < n_chunks; c++) {
          int r_begin = static_cast<int>(static_cast<long long>(n) * c /
                                         n_chunks);
          int r_end = static_cast<int>(static_cast<long long>(n) * (c + 1) /
                                       n_chunks);
          if (c == n_chunks - 1) {
            run_sweep(*tp, p, dec, base, nrow_fbm, forward, r_begin, r_end,
                      pb, xp);
            break;
          }
          // the chunk works on its own copy of the PBWT state
#ifdef _OPENMP
#pragma omp task firstprivate(tp, forward, r_begin, r_end, pb)
#endif
          run_sweep(*tp, p, dec, base, nrow_fbm, forward, r_begin, r_end, pb,
                    xp);
          // advance the PBWT to the start of the next chunk
          bool ok = true;
          for (int r = r_begin; r < r_end && ok; r++) {
            int s = forward ? r : n - 1 - r;
            ok = dec.decode(base + nrow_fbm * tp->cols[s], tp->rows, x);
            if (ok) pb.update(r, x);
          }
          if (!ok) {
            tp->error = 1;
            break;
          }
        }
      }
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
