/******************************************************************************/
// EHH-based scans (iHS, nSL, XP-EHH, XP-nSL, iHH12) with a positional
// Burrows-Wheeler transform (PBWT): the computational kernel.
//
// THIS FILE MUST STAY FREE OF R DEPENDENCIES (see ehh_core.h): it is
// compiled, unchanged, both by the R package tidygensel (through the Rcpp
// wrapper ehh_scan.cpp) and by the standalone program gensel.
//
// The definitions follow selscan (v2.0, Szpiech & Hernandez 2014; Szpiech
// 2024 for unphased data). See dev_notes/decisions.md and the vignette for
// the few places where selscan versions differ.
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
// O(n_hap + L / 64) per core. A sweep costs O(n_hap) per locus. Only the
// edges up to where EHH decays go through the stack (see DecayCap).
//
// The genotypes are read directly from the (memory-mapped) matrix of bytes,
// one column per locus, and decoded through look up tables (phased: allele
// of the first and second haplotype for each byte; unphased: dosage for each
// byte). Memory per sweep is O(n_hap), plus the cumulative distances of
// the chromosome (O(n_loci), shared by the chunks of the sweep), plus the
// outputs, which the caller allocates.
//
// Unphased data are treated as in selscan 2.0: each individual is a
// "haplotype" whose alleles are its genotypes (0, 1, 2), so that EHH is the
// homozygosity of multilocus genotypes.
/******************************************************************************/

#include "ehh_core.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
// The parallel scheme of run_scan() needs OpenMP tasks (OpenMP 3.0, i.e.
// _OPENMP >= 200805). With an older OpenMP (e.g. the default /openmp of
// MSVC, version 2.0), or if EHH_NO_OMP_TASKS is defined (to test this
// case), the sweeps run in a parallel loop instead, without chunks.
#if defined(_OPENMP) && _OPENMP >= 200805 && !defined(EHH_NO_OMP_TASKS)
#define EHH_OMP_TASKS 1
#endif
#if defined(_MSC_VER) && !defined(__clang__)
#include <intrin.h>
#endif
#if defined(__SSE2__)
#include <emmintrin.h>
#endif
#if !defined(EHH_NO_AVX2) && (defined(__GNUC__) || defined(__clang__)) && \
  (defined(__x86_64__) || defined(_M_X64))
#include <cpuid.h>
#include <immintrin.h>
#define EHH_X86_AVX2 1
#endif
#if defined(__GNUC__) || defined(__clang__) || defined(_MSC_VER)
#define EHH_RESTRICT __restrict
#else
#define EHH_RESTRICT
#endif

namespace ehh {

// The vector paths the kernels may take, as set by set_simd_level() (see
// ehh_core.h): -1 the best the CPU supports (the default), 0 none, 1 at
// most SSE2, 2 at most AVX2. g_force_idx32 makes IndexScratch use its
// 32-bit arrays at any size. Tests set them, between scans, to compare the
// paths; the scans read them when they build their workspaces.
static int g_simd_cap = -1;
static bool g_force_idx32 = false;

// A note for benchmarking: on Skylake-derived Intel CPUs (JCC erratum), the
// speed of the hot loops (edge_events(), EventAccumulator::extract(),
// Pbwt::update_*()) depends on where they fall relative to 32-byte
// boundaries. Two builds with the same instructions can differ by ~8% on
// iHS, and an unrelated edit anywhere in the package (even cold code, which
// the linker places before the hot code) can flip the alignment. Compare
// builds with perf counters, not only wall clock: see
// dev_notes/implementation.md.

namespace {

const int T_INF = std::numeric_limits<int>::max();
// no word of a bitset (an empty range of words starts there)
const size_t NO_WORD = std::numeric_limits<size_t>::max();

// The inputs of one task (a ScanTask or a MultiScanTask), read by the
// sweeps without copying them
struct TaskView {
  const std::vector<size_t>& rows;
  const std::vector<int>& pop;
  const std::vector<size_t>& cols;
  const std::vector<double>& pos;
  const std::vector<double>& gpos;
  const std::vector<int>& is_core;

  explicit TaskView(const ScanTask& t)
    : rows(t.rows), pop(t.pop), cols(t.cols), pos(t.pos), gpos(t.gpos),
      is_core(t.is_core) {}
  explicit TaskView(const MultiScanTask& t)
    : rows(t.rows), pop(t.pop), cols(t.cols), pos(t.pos), gpos(t.gpos),
      is_core(t.is_core) {}
};

/******************************************************************************/
// Bit scans of a non-zero 64-bit word (both undefined for x == 0, as the
// GCC builtins): the number of trailing zeros (index of the lowest set
// bit) and of leading zeros (63 - index of the highest set bit). The
// compiler builtins with GCC and Clang (also clang-cl), the intrinsics with
// MSVC on 64-bit targets, and otherwise (or if EHH_PORTABLE_BITS is defined,
// to test them) a portable binary search.

#if !defined(EHH_PORTABLE_BITS) && (defined(__GNUC__) || defined(__clang__))
inline int ctz64(uint64_t x) { return __builtin_ctzll(x); }
inline int clz64(uint64_t x) { return __builtin_clzll(x); }
#elif !defined(EHH_PORTABLE_BITS) && defined(_MSC_VER) &&                     \
  (defined(_M_X64) || defined(_M_ARM64) || defined(_M_ARM64EC))
inline int ctz64(uint64_t x) {
  unsigned long i;
  _BitScanForward64(&i, x);
  return static_cast<int>(i);
}
inline int clz64(uint64_t x) {
  unsigned long i;
  _BitScanReverse64(&i, x);
  return 63 - static_cast<int>(i);
}
#else
inline int ctz64(uint64_t x) {
  int n = 0;
  if ((x & 0xFFFFFFFFULL) == 0) { x >>= 32; n += 32; }
  if ((x & 0xFFFFULL) == 0) { x >>= 16; n += 16; }
  if ((x & 0xFFULL) == 0) { x >>= 8; n += 8; }
  if ((x & 0xFULL) == 0) { x >>= 4; n += 4; }
  if ((x & 0x3ULL) == 0) { x >>= 2; n += 2; }
  if ((x & 0x1ULL) == 0) n += 1;
  return n;
}
inline int clz64(uint64_t x) {
  int n = 0;
  if ((x >> 32) == 0) { x <<= 32; n += 32; }
  if ((x >> 48) == 0) { x <<= 16; n += 16; }
  if ((x >> 56) == 0) { x <<= 8; n += 8; }
  if ((x >> 60) == 0) { x <<= 4; n += 4; }
  if ((x >> 62) == 0) { x <<= 2; n += 2; }
  if ((x >> 63) == 0) n += 1;
  return n;
}
#endif

/******************************************************************************/
// Step function of EHH from a core: P(t) is the number of pairs of
// haplotypes that match over the core and the next t loci. It starts at P0
// (t = 0) and loses w[j] pairs at offset t[j] (ascending).

struct PairCurve {
  // (initialised, as CurveCache swaps curves that may not have been built)
  double P0 = 0.0;
  std::vector<int> tc;
  std::vector<double> wc;
  double m = 0.0;   // number of haplotypes in the sample
  bool alt = false;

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

  // the number of matching pairs at offset t (after the events up to t)
  double P_at(int t) const {
    double P = P0;
    for (size_t j = 0; j < tc.size() && tc[j] <= t; j++) P -= wc[j];
    return P;
  }

  // first offset t >= 1 at which EHH <= cutoff (T_INF if never within the
  // recorded change points up to offset limit), or 0 if EHH at the core
  // (H0) is already <= cutoff (selscan then never enters its loop). The
  // limit is the cap the curve was asked for: a curve shared by several
  // statistics (CurveCache) may hold events beyond it, which are ignored,
  // so that the result is that of the curve built to the cap
  int first_decay(double cutoff, double H0, int limit = T_INF) const {
    if (H0 <= cutoff) return 0;
    // H(P) <= cutoff exactly when P <= P_star (see decay_pairs()): the
    // loop compares numbers of pairs instead of dividing at every event
    const double P_star = decay_pairs(cutoff);
    double P = P0;
    size_t j = 0;
    const size_t nc = tc.size();
    while (j < nc && tc[j] <= 1 && tc[j] <= limit) P -= wc[j++];
    if (P <= P_star) return 1;
    while (j < nc && tc[j] <= limit) {
      int t = tc[j];
      P -= wc[j++];
      if (P <= P_star) return t;
    }
    return T_INF;
  }

  // The largest number of pairs P (an integer from -1 to P0) with
  // H(P) <= cutoff, or -1 if there is none. The numbers of pairs of a curve
  // are integers, exact in a double (below 2^53), and H() is nondecreasing
  // in P (a correctly rounded division, or sum, by a fixed positive number
  // is monotone), so H(P) <= cutoff if and only if P <= decay_pairs(cutoff),
  // with the same rounding as H() itself: a first guess from the inverse of
  // H() is corrected with H() in a few steps.
  double decay_pairs(double cutoff) const {
    double g;
    if (alt) {
      g = std::floor((cutoff * (m * m) - m) / 2.0);
    } else {
      g = std::floor(cutoff * (m * (m - 1.0) / 2.0));
    }
    if (!(g >= -1.0)) g = -1.0; // also NaN
    if (g > P0) g = P0;
    while (g + 1.0 <= P0 && H(g + 1.0) <= cutoff) g += 1.0;
    while (g >= 0.0 && H(g) > cutoff) g -= 1.0;
    return g;
  }

  // first offset t >= 1 at which no pairs are left, i.e. all the
  // haplotypes of the curve are distinct (T_INF if never within the
  // recorded change points). Used with alt, whose EHH is then 1 / m > 0
  int first_distinct(int limit = T_INF) const {
    double P = P0;
    size_t j = 0;
    const size_t nc = tc.size();
    while (j < nc && tc[j] <= 1 && tc[j] <= limit) P -= wc[j++];
    if (P < 0.5) return 1;
    while (j < nc && tc[j] <= limit) {
      int t = tc[j];
      P -= wc[j++];
      if (P < 0.5) return t;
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
  size_t lo = NO_WORD, hi = 0; // range of words of bits that can be non-zero

  // offsets of the next events will be in 0..max_offset: the arrays grow
  // to the largest offset used, not to the length of the chromosome (they
  // are all zero between two extractions)
  void ensure(int max_offset) {
    size_t need = static_cast<size_t>(max_offset) + 1;
    if (need <= wsum.size()) return;
    need = std::max(need, 2 * wsum.size());
    wsum.resize(need, 0);
    bits.resize(need / 64 + 1, 0);
  }

  // move the events into the step function cv, and reset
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

// merge two step functions (offsets in increasing order) into out
void merge_curves(const PairCurve& a, const PairCurve& b, PairCurve& out) {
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
// stack. These pairs stop matching at offset len + 1.
//
// edge_events() does this for one block of the sorted order (the
// haplotypes that carry one allele at the core), reading the divergences d
// of the PBWT directly: at the core (step q), len[k] = q - d[k], and the
// stack works on the offset t[k] = len[k] + 1 = q + 1 - d[k] (comparing
// offsets is comparing lengths). All the edges of a block have t >= 1 (its
// haplotypes share the allele at the core). Each edge with t <= t_cap adds
// an event (t, pairs) to acc; the total number of pairs of the block (P0)
// is m (m - 1) / 2 and is not accumulated.
//
// The edges with t > t_cap give no event, and never bound an edge with
// t <= t_cap (its bounds have a smaller or equal offset): a first,
// branch-free pass keeps the other edges (in e, with an end marker), and
// the stack only sees them. e and st (the stack) must have room for m + 1
// edges.

// An edge (position k, between items k - 1 and k, and offset t), also an
// entry of the stack of edge_events()
struct Edge {
  int k, t;
};

// Scratch buffers for building a single-block PairCurve.
// For caps small relative to the number of kept edges (c <= 16 * n + 256, the
// common case), the curve is built by counting-sorting the kept edges by
// offset and merging adjacent runs of identical haplotypes from offset c down
// to 1. This has no data-dependent stack branches (eliminating the main source
// of branch mispredictions in iHS and nSL), requires no EventAccumulator
// bitset, and checks EHH(c) from the run sizes before sorting so a cap guess
// that is too small aborts after a single linear pass. When c > 16 * n + 256
// (e.g. the first core of a chunk with a large t_cap), it falls back to the
// monotone stack in O(n).
constexpr int kMaxIdx16 = 65534;

// Compact 16-bit edge/endpoint indices when n <= 65534 (halving the L1D
// working set and lo/hi reset bandwidth), with 32-bit arrays for huge panels.
struct IndexScratch {
  std::vector<uint16_t> sorted16, iota16, lo16, hi16;
  std::vector<int> sorted32, iota32, lo32, hi32;
  // the largest number of kept edges that uses the 16-bit arrays
  // (kMaxIdx16, or -1 when set_simd_level() forces the 32-bit ones)
  int lim16 = kMaxIdx16;

  explicit IndexScratch(int M) {
    if (g_force_idx32) lim16 = -1;
    const int m16 = std::min(M, kMaxIdx16);
    sorted16.resize(m16 + 1);
    iota16.resize(m16 + 1);
    lo16.resize(m16 + 1);
    hi16.resize(m16 + 1);
    for (int i = 0; i <= m16; i++) iota16[i] = static_cast<uint16_t>(i);
    if (M > lim16) ensure32(M);
  }

  // Allocate the 32-bit arrays for M haplotypes, if not yet done. They
  // serve more than lim16 kept edges, and the joint sweep of iHS, nSL and
  // iHH12 (CurveCache::build_phased_with_ehh12()) at any number.
  void ensure32(int M) {
    if (static_cast<int>(iota32.size()) >= M + 1) return;
    sorted32.resize(M + 1);
    iota32.resize(M + 1);
    lo32.resize(M + 1);
    hi32.resize(M + 1);
    for (int i = 0; i <= M; i++) iota32[i] = i;
  }
};

#if defined(EHH_X86_AVX2)
inline bool cpu_has_avx2() {
  unsigned int eax = 0, ebx = 0, ecx = 0, edx = 0;
  if (!__get_cpuid(1, &eax, &ebx, &ecx, &edx)) return false;
  // Require POPCNT (bit 23), OSXSAVE (bit 27) and AVX (bit 28).
  const unsigned int need1 = (1u << 23) | (1u << 27) | (1u << 28);
  if ((ecx & need1) != need1) return false;
  unsigned int xcr0_lo = 0, xcr0_hi = 0;
  __asm__("xgetbv" : "=a"(xcr0_lo), "=d"(xcr0_hi) : "c"(0));
  if ((xcr0_lo & 0x6u) != 0x6u) return false; // XMM and YMM state enabled by OS
  if (!__get_cpuid_count(7, 0, &eax, &ebx, &ecx, &edx)) return false;
  return (ebx & (1u << 5)) != 0; // AVX2
}
#endif

// The vector level the scans use: the best the CPU and the build support
// (2 AVX2, 1 SSE2, 0 none), capped by set_simd_level().
inline int simd_level() {
#if defined(EHH_X86_AVX2)
  static const int best = cpu_has_avx2() ? 2 : 1;
#elif defined(__SSE2__)
  constexpr int best = 1;
#else
  constexpr int best = 0;
#endif
  return (g_simd_cap < 0) ? best : std::min(g_simd_cap, best);
}

#if defined(EHH_X86_AVX2)

struct Compact8Lut {
  alignas(64) uint8_t idx[256][8];
  constexpr Compact8Lut() : idx{} {
    for (int m = 0; m < 256; m++) {
      int p = 0;
      for (int b = 0; b < 8; b++) {
        if ((m >> b) & 1) idx[m][p++] = static_cast<uint8_t>(b);
      }
      while (p < 8) idx[m][p++] = 0;
    }
  }
};

constexpr Compact8Lut kCompact8{};

__attribute__((target("avx2,popcnt")))
int select_edges_avx2(const int* EHH_RESTRICT d, int m, int q_base, int d_min,
                      int* EHH_RESTRICT ek, int* EHH_RESTRICT et) {
  const int thresh = (d_min <= 0) ? -1 : (d_min - 1);
  const __m256i v_thresh = _mm256_set1_epi32(thresh);
  const __m256i v_qbase = _mm256_set1_epi32(q_base);
  const __m256i v_step = _mm256_set1_epi32(8);
  __m256i v_k = _mm256_setr_epi32(1, 2, 3, 4, 5, 6, 7, 8);
  int n = 0;
  int k = 1;
  if (m <= 16384) {
    // Cache-resident blocks: completely branchless 8-wide left-pack.
    for (; k + 7 < m; k += 8) {
      __m256i vd = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(d + k));
      int mask = _mm256_movemask_ps(
        _mm256_castsi256_ps(_mm256_cmpgt_epi32(vd, v_thresh)));
      __m256i perm = _mm256_cvtepu8_epi32(
        _mm_loadl_epi64(reinterpret_cast<const __m128i*>(kCompact8.idx[mask])));
      __m256i vt = _mm256_sub_epi32(v_qbase, vd);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(ek + n + 1),
                          _mm256_permutevar8x32_epi32(v_k, perm));
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(et + n + 1),
                          _mm256_permutevar8x32_epi32(vt, perm));
      n += __builtin_popcount(static_cast<unsigned>(mask));
      v_k = _mm256_add_epi32(v_k, v_step);
    }
  } else {
    // Very large haplotype panels: skip empty 8-tuples at memory bandwidth.
    for (; k + 7 < m; k += 8) {
      __m256i vd = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(d + k));
      int mask = _mm256_movemask_ps(
        _mm256_castsi256_ps(_mm256_cmpgt_epi32(vd, v_thresh)));
      if (mask) {
        __m256i perm = _mm256_cvtepu8_epi32(
          _mm_loadl_epi64(
            reinterpret_cast<const __m128i*>(kCompact8.idx[mask])));
        __m256i vt = _mm256_sub_epi32(v_qbase, vd);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(ek + n + 1),
                            _mm256_permutevar8x32_epi32(v_k, perm));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(et + n + 1),
                            _mm256_permutevar8x32_epi32(vt, perm));
        n += __builtin_popcount(static_cast<unsigned>(mask));
      }
      v_k = _mm256_add_epi32(v_k, v_step);
    }
  }
  for (; k < m; k++) {
    int dk = d[k];
    ek[n + 1] = k;
    et[n + 1] = q_base - dk;
    n += (dk >= d_min);
  }
  return n;
}

__attribute__((target("avx2")))
int64_t sum_run_two_P_avx2(const int* EHH_RESTRICT ek, int n, int m) {
  const int cnt = n + 1;
  int i = 0;
  __m256i vacc = _mm256_setzero_si256();
  for (; i + 7 < cnt; i += 8) {
    __m256i v0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ek + i));
    __m256i v1 =
      _mm256_loadu_si256(reinterpret_cast<const __m256i*>(ek + i + 1));
    __m256i vsz = _mm256_sub_epi32(v1, v0);
    __m256i vodd = _mm256_srli_epi64(vsz, 32);
    __m256i sq0 = _mm256_mul_epu32(vsz, vsz);
    __m256i sq1 = _mm256_mul_epu32(vodd, vodd);
    vacc = _mm256_add_epi64(vacc, _mm256_add_epi64(sq0, sq1));
  }
  __m128i s128 = _mm_add_epi64(_mm256_castsi256_si128(vacc),
                               _mm256_extracti128_si256(vacc, 1));
  uint64_t sum_sq =
    static_cast<uint64_t>(_mm_cvtsi128_si64(s128)) +
    static_cast<uint64_t>(_mm_cvtsi128_si64(_mm_srli_si128(s128, 8)));
  for (; i < cnt; i++) {
    uint64_t sz = static_cast<uint64_t>(ek[i + 1] - ek[i]);
    sum_sq += sz * sz;
  }
  return static_cast<int64_t>(sum_sq - static_cast<uint64_t>(m));
}
#endif

// Select edges k in 1..m-1 with d[k] >= d_min, writing ek[1..n] = k and
// et[1..n] = q_base - d[k], with sentinels ek[0] = 0 and ek[n + 1] = m.
// ek and et must have capacity at least m + 10.
inline int select_edges(const int* EHH_RESTRICT d, int m, int q_base, int d_min,
                        int* EHH_RESTRICT ek, int* EHH_RESTRICT et,
                        int simd) {
  ek[0] = 0;
  int n = 0;
#if defined(EHH_X86_AVX2)
  if (simd >= 2) {
    n = select_edges_avx2(d, m, q_base, d_min, ek, et);
    ek[n + 1] = m;
    return n;
  }
#endif
  int k = 1;
#if defined(__SSE2__)
  if (simd >= 1) {
    const int thresh = (d_min <= 0) ? -1 : (d_min - 1);
    const __m128i v_thresh = _mm_set1_epi32(thresh);
    for (; k + 3 < m; k += 4) {
      __m128i vd = _mm_loadu_si128(reinterpret_cast<const __m128i*>(d + k));
      int mask = _mm_movemask_ps(
        _mm_castsi128_ps(_mm_cmpgt_epi32(vd, v_thresh)));
      if (mask) {
        for (int j = 0; j < 4; j++) {
          ek[n + 1] = k + j;
          et[n + 1] = q_base - d[k + j];
          n += (mask >> j) & 1;
        }
      }
    }
  }
#endif
  for (; k < m; k++) {
    int dk = d[k];
    ek[n + 1] = k;
    et[n + 1] = q_base - dk;
    n += (dk >= d_min);
  }
  ek[n + 1] = m;
  return n;
}

// Compute sum_{i=0..n} sz_i * (sz_i - 1) where sz_i = ek[i + 1] - ek[i] and
// sum sz_i = m.
inline int64_t sum_run_two_P(const int* EHH_RESTRICT ek, int n, int m,
                             int simd) {
#if defined(EHH_X86_AVX2)
  if (simd >= 2) return sum_run_two_P_avx2(ek, n, m);
#endif
  const int cnt = n + 1;
  int i = 0;
  uint64_t sum_sq = 0;
#if defined(__SSE2__)
  if (simd >= 1) {
    __m128i vacc = _mm_setzero_si128();
    for (; i + 3 < cnt; i += 4) {
      __m128i v0 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(ek + i));
      __m128i v1 =
        _mm_loadu_si128(reinterpret_cast<const __m128i*>(ek + i + 1));
      __m128i vsz = _mm_sub_epi32(v1, v0);
      __m128i vodd = _mm_srli_epi64(vsz, 32);
      __m128i sq0 = _mm_mul_epu32(vsz, vsz);
      __m128i sq1 = _mm_mul_epu32(vodd, vodd);
      vacc = _mm_add_epi64(vacc, _mm_add_epi64(sq0, sq1));
    }
    uint64_t lo64, hi64;
    std::memcpy(&lo64, &vacc, 8);
    __m128i vhi = _mm_srli_si128(vacc, 8);
    std::memcpy(&hi64, &vhi, 8);
    sum_sq = lo64 + hi64;
  }
#endif
  for (; i < cnt; i++) {
    uint64_t sz = static_cast<uint64_t>(ek[i + 1] - ek[i]);
    sum_sq += sz * sz;
  }
  return static_cast<int64_t>(sum_sq - static_cast<uint64_t>(m));
}

struct BlockCurveWork {
  std::vector<int> ek;       // kept edge positions (ek[0]=0, ek[1..n], ek[n+1]=m), padded for SIMD
  std::vector<int> et;       // kept edge offsets (et[1..n]), padded for SIMD
  std::vector<int> cnt;      // counting-sort histogram / bucket ends (1..c)
  IndexScratch idx;          // kept edge order and lo/hi endpoints (16-bit when n <= 65534)
  std::vector<Edge> stack;   // fallback monotone stack (when c > 16 * n + 256)
  EventAccumulator acc;      // fallback accumulator (when c > 16 * n + 256)
  int simd = simd_level(); // vector level (see simd_level())

  explicit BlockCurveWork(int M)
    : ek(M + 16), et(M + 16), idx(M), stack(M + 1) {
  }
};

template <typename Idx>
inline void merge_block_buckets(int n, int cap, int n_ev,
                                const int* EHH_RESTRICT ek,
                                const int* EHH_RESTRICT et,
                                int* EHH_RESTRICT cnt,
                                Idx* EHH_RESTRICT sorted,
                                const Idx* EHH_RESTRICT iota,
                                Idx* EHH_RESTRICT lo,
                                Idx* EHH_RESTRICT hi, PairCurve& cv) {
  for (int i = 1; i <= n; i++) {
    sorted[cnt[et[i]]++] = static_cast<Idx>(i);
  }
  const size_t nbytes = static_cast<size_t>(n + 1) * sizeof(Idx);
  std::memcpy(lo, iota, nbytes);
  std::memcpy(hi, iota, nbytes);

  cv.tc.resize(n_ev);
  cv.wc.resize(n_ev);
  int* EHH_RESTRICT tc_out = cv.tc.data();
  double* EHH_RESTRICT wc_out = cv.wc.data();
  // one loop over the edges in the order of their offsets (decreasing),
  // without a branch per bucket (their sizes are hard to predict): each
  // edge writes the event of its bucket so far to the current slot, which
  // moves on after the last edge of the bucket (the next edge has another
  // offset, or there is none)
  (void)cap;
  int ev = n_ev - 1;
  int64_t acc = 0;
  int t_next = (n > 0) ? et[sorted[0]] : 0;
  for (int j = 0; j < n; j++) {
    const int i = sorted[j];
    const int t = t_next;
    const int L = lo[i - 1];
    const int R = hi[i];
    const int km = ek[i];
    acc += static_cast<int64_t>(km - ek[L]) * (ek[R + 1] - km);
    hi[L] = static_cast<Idx>(R);
    lo[R] = static_cast<Idx>(L);
    t_next = (j + 1 < n) ? et[sorted[j + 1]] : 0;
    tc_out[ev] = t;
    wc_out[ev] = static_cast<double>(acc);
    const bool last = (t_next != t);
    ev -= last;
    acc = last ? 0 : acc;
  }
}

// Build the PairCurve of one allele block (m haplotypes, divergences d[1..m-1])
// up to offset cap. If check_cutoff is true (used when cap < t_cap and
// cutoff < 1), returns false early without building the curve whenever
// EHH(cap) > cutoff (so the caller can retry immediately with a larger cap).
// Otherwise builds cv with all events up to cap and returns true.
bool build_block_curve(const int* EHH_RESTRICT d, int m, int q, int cap,
                       double cutoff, bool check_cutoff, PairCurve& cv,
                       BlockCurveWork& wk) {
  cv.tc.clear();
  cv.wc.clear();
  if (m <= 1 || cap <= 0) {
    if (check_cutoff && cv.H(cv.P0) > cutoff) return false;
    return true;
  }
  const int q1 = q + 1;
  const int d_min = q1 - cap;
  int* EHH_RESTRICT ek = wk.ek.data();
  int* EHH_RESTRICT et = wk.et.data();
  const int n = select_edges(d, m, q1, d_min, ek, et, wk.simd);

  // Early check: EHH(cap) is determined solely by the sizes of the n + 1 runs
  // between the kept edges. If EHH(cap) > cutoff, decay cannot happen <= cap.
  if (check_cutoff) {
    int64_t two_P = sum_run_two_P(ek, n, m, wk.simd);
    if (cv.H(static_cast<double>(two_P >> 1)) > cutoff) return false;
  }
  if (n == 0) return true;

  // Counting-sort + register-accumulated interval merge per offset bucket.
  if (static_cast<int64_t>(cap) <= 16 * static_cast<int64_t>(n) + 256) {
    const size_t need = static_cast<size_t>(cap) + 2;
    if (wk.cnt.size() < need) {
      wk.cnt.resize(std::max(need, 2 * wk.cnt.size()));
    }
    int* EHH_RESTRICT cnt = wk.cnt.data();
    std::memset(cnt + 1, 0, static_cast<size_t>(cap) * sizeof(int));
    for (int i = 1; i <= n; i++) {
      cnt[et[i]]++;
    }
    int total = 0;
    int n_ev = 0;
    for (int t = cap; t >= 1; t--) {
      int ct = cnt[t];
      cnt[t] = total;
      total += ct;
      n_ev += (ct != 0);
    }
    if (n <= wk.idx.lim16) {
      merge_block_buckets(n, cap, n_ev, ek, et, cnt, wk.idx.sorted16.data(),
                          wk.idx.iota16.data(), wk.idx.lo16.data(),
                          wk.idx.hi16.data(), cv);
    } else {
      merge_block_buckets(n, cap, n_ev, ek, et, cnt, wk.idx.sorted32.data(),
                          wk.idx.iota32.data(), wk.idx.lo32.data(),
                          wk.idx.hi32.data(), cv);
    }
    return true;
  }

  // Fallback for large cap (O(n) monotone stack + bitset accumulator).
  wk.acc.ensure(cap);
  int64_t* EHH_RESTRICT wsum = wk.acc.wsum.data();
  uint64_t* EHH_RESTRICT bits = wk.acc.bits.data();
  size_t lo_w = wk.acc.lo, hi_w = wk.acc.hi;
  Edge* EHH_RESTRICT st = wk.stack.data();
  Edge top = {0, std::numeric_limits<int>::min()};
  int sp = 0;
  ek[n + 1] = m;
  et[n + 1] = std::numeric_limits<int>::min() + 1;
  for (int i = 1; i <= n + 1; i++) {
    const Edge cur = {ek[i], et[i]};
    while (top.t >= cur.t) {
      const Edge j = top;
      const Edge below = st[sp--];
      top = below;
      int64_t w = static_cast<int64_t>(j.k - below.k) * (cur.k - j.k);
      wsum[j.t] += w;
      size_t kw = static_cast<size_t>(j.t) >> 6;
      bits[kw] |= static_cast<uint64_t>(1) << (j.t & 63);
      lo_w = std::min(lo_w, kw);
      hi_w = std::max(hi_w, kw);
    }
    st[++sp] = top;
    top = cur;
  }
  wk.acc.lo = lo_w;
  wk.acc.hi = hi_w;
  wk.acc.extract(cv);
  return true;
}

// number of pairs among m items, as a double (exact below 2^53)
inline double n_pairs(int m) {
  return static_cast<double>(static_cast<int64_t>(m) * (m - 1) / 2);
}

/******************************************************************************/
// Only the steps of a curve up to the offset where EHH decays (to the
// cutoff or below) are ever used: by first_decay(), and by the integrals,
// which stop there or earlier. Most edges are far beyond it (in the
// benchmark data, half of them for iHS and 88% for XP-EHH, whose pooled EHH
// decays fast), so the curves of a core are first built with only the
// events up to a cap derived from the decay at the previous core of the
// sweep, skipping the other edges as for t_cap. If EHH decays within the
// cap, the curve up to the decay, and therefore every result, is the same
// as with all the events (first_decay() reads the steps in increasing order
// of offset); otherwise the curves are built again with a larger cap, and
// finally with all the events up to t_cap. The cap only changes the work.
//
// Curves of all the haplotypes (XP: the pooled curve; iHH12: EHH1) have the
// same number of pairs at every core, and a pair that matches over offset t
// from core q (steps q, q - 1, ..., q - t) also matches over offset
// t - (q - q') from an earlier core q'; so EHH from q at offset T' + (q - q')
// is at most EHH from q' at offset T', and if EHH from q' decays at T', EHH
// from q decays at T' + (q - q') or earlier: that cap is never too small.
// The curves of the alleles of a single population are for different sets
// of haplotypes at each core, and their cap is only a guess, with a margin
// (T' + T' / 4 + 8: in the benchmark data, a tighter margin is slower, as
// more cores need a second attempt, and a wider one keeps more edges).

struct DecayCap {
  int T = T_INF; // decay at the last core (T_INF: none yet, or no decay)
  int q = 0;     // step of that core

  // the cap of the first attempt at the core at step q_now: from the bound
  // above (bound = true), or a guess
  int first(int q_now, int t_cap, bool bound) const {
    if (T == T_INF) return t_cap;
    int64_t c = bound ? static_cast<int64_t>(T) + (q_now - q)
                      : static_cast<int64_t>(T) + T / 4 + 8;
    return static_cast<int>(std::min<int64_t>(c, t_cap));
  }

  // the cap of the next attempt, after an attempt with cap c failed
  static int next(int c, int t_cap) {
    int64_t c2 = 4 * static_cast<int64_t>(c) + 64;
    return static_cast<int>(std::min<int64_t>(c2, t_cap));
  }

  // after the core at step q_now, where EHH decayed at T_now (T_INF if not
  // within t_cap)
  void update(int q_now, int T_now) {
    q = q_now;
    T = T_now;
  }
};

// The guesses of DecayCap for the allele blocks of a single population
// (iHS, nSL), kept for 16 classes of the block's allele count. Haplotype
// sharing depends strongly on allele frequency (a young, rare allele sits on
// long shared haplotypes, an old, common one on short ones), while which
// allele is coded 0 or 1, and how common it is, changes from one core to the
// next: a single guess per block, from the previous core, is often far too
// small (and the curve is built again) or too large (and keeps too many
// edges). Each class keeps an envelope of its recent decays, which rises at
// once to a later decay and falls halfway towards an earlier one; a class
// not seen yet takes the last decay of any class. The margin is that of
// DecayCap (T + T / 4 + 8). The guess only changes the work, never the
// results (see DecayCap). In the review of December 2026 (W, 1 thread),
// iHS rebuilt 3,693 curves instead of 27,185.
struct BlockDecayCap {
  static constexpr int N_BINS = 16;
  int env[N_BINS];   // envelope of the decays of each class (T_INF: none)
  bool seen[N_BINS]; // whether a core of each class was scored
  int last_any = T_INF; // the decay at the last core, of any class

  BlockDecayCap() {
    for (int i = 0; i < N_BINS; i++) {
      env[i] = T_INF;
      seen[i] = false;
    }
  }

  // the class of a block of m_b of the M haplotypes (or individuals)
  static int bin_of(int m_b, int M) {
    if (M <= 0) return 0;
    int idx = static_cast<int>((static_cast<int64_t>(m_b) * N_BINS) / (M + 1));
    return std::max(0, std::min(N_BINS - 1, idx));
  }

  // the cap of the first attempt for a block of class bin
  int first(int bin, int t_cap) const {
    int e = env[bin];
    if (e == T_INF) {
      if (seen[bin] || last_any == T_INF) return t_cap;
      e = last_any;
    }
    int64_t c = static_cast<int64_t>(e) + (e >> 2) + 8;
    return static_cast<int>(std::min<int64_t>(c, t_cap));
  }

  // after a block of class bin decayed at T_now (T_INF if not within
  // t_cap)
  void update(int bin, int T_now) {
    seen[bin] = true;
    if (T_now == T_INF) {
      env[bin] = T_INF;
      return;
    }
    if (env[bin] == T_INF || T_now >= env[bin]) {
      env[bin] = T_now;
    } else {
      env[bin] = (env[bin] + T_now + 1) >> 1;
    }
    last_any = T_now;
  }
};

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
  // the weights of offset t: wsum[4 t] (pooled), wsum[4 t + 1] (population
  // 0), wsum[4 t + 2] (population 1), side by side (one cache line per
  // event, and one pointer in the hot loop)
  std::vector<int64_t> wsum;
  std::vector<uint64_t> bits;   // offsets with a weight (in any curve)
  size_t lo = NO_WORD, hi = 0;  // range of words of bits that can be non-zero

  // offsets of the next events will be in 0..max_offset (as for
  // EventAccumulator)
  void ensure(int max_offset) {
    size_t need = static_cast<size_t>(max_offset) + 1;
    if (4 * need <= wsum.size()) return;
    need = std::max(need, wsum.size() / 2);
    wsum.resize(4 * need, 0);
    bits.resize(need / 64 + 1, 0);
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
        int t = static_cast<int>(k << 6) + ctz64(b);
        b &= b - 1;
        int64_t* ws = wsum.data() + 4 * static_cast<size_t>(t);
        for (int c = 0; c < 3; c++) {
          int64_t w = ws[c];
          if (w != 0) {
            cv[c].tc.push_back(t);
            cv[c].wc.push_back(static_cast<double>(w));
            ws[c] = 0;
          }
        }
      }
    }
    lo = NO_WORD;
    hi = 0;
  }
};

// An edge of the pooled sorted order of a cross-population core: its
// position k (between items k - 1 and k), its offset t = q + 1 - d[k] (the
// pairs attributed to it stop matching at offset t), and the number of
// haplotypes of population 1 among items 0..k-1. Also the entries of the
// stack of edge_events_xp().
struct XpEdge {
  int k, t, c1;
};

#if defined(EHH_X86_AVX2)
__attribute__((target("avx2,popcnt")))
void select_xp_seg_avx2(const int* EHH_RESTRICT a, const int* EHH_RESTRICT d,
                        int m0, int q1, int d_min, int k_last,
                        int* EHH_RESTRICT ekp, int* EHH_RESTRICT etp,
                        int* EHH_RESTRICT ec1p, int& k, int& nk, int& c) {
  int kl = k;
  if (kl + 7 > k_last) return;
  int nkl = nk, cl = c;
  const int thresh = (d_min <= 0) ? -1 : (d_min - 1);
  const __m256i vd_thresh = _mm256_set1_epi32(thresh);
  const __m256i vm0_thresh = _mm256_set1_epi32(m0 - 1);
  const __m256i v_q1 = _mm256_set1_epi32(q1);
  const __m256i v_off = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
  for (; kl + 7 <= k_last; kl += 8) {
    __m256i va =
      _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + kl - 1));
    __m256i vpop_cmp = _mm256_cmpgt_epi32(va, vm0_thresh);
    int pm = _mm256_movemask_ps(_mm256_castsi256_ps(vpop_cmp));
    __m256i vd = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(d + kl));
    int mask = _mm256_movemask_ps(
      _mm256_castsi256_ps(_mm256_cmpgt_epi32(vd, vd_thresh)));
    if (mask) {
      __m256i v_k = _mm256_add_epi32(_mm256_set1_epi32(kl), v_off);
      __m256i vis1 = _mm256_srli_epi32(vpop_cmp, 31);
      __m256i vp = _mm256_add_epi32(vis1, _mm256_bslli_epi128(vis1, 4));
      vp = _mm256_add_epi32(vp, _mm256_bslli_epi128(vp, 8));
      __m128i lo128 = _mm256_castsi256_si128(vp);
      __m256i carry = _mm256_inserti128_si256(
        _mm256_setzero_si256(), _mm_shuffle_epi32(lo128, 0xFF), 1);
      __m256i vc1 =
        _mm256_add_epi32(_mm256_set1_epi32(cl), _mm256_add_epi32(vp, carry));
      __m256i perm = _mm256_cvtepu8_epi32(
        _mm_loadl_epi64(reinterpret_cast<const __m128i*>(kCompact8.idx[mask])));
      __m256i vt = _mm256_sub_epi32(v_q1, vd);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(ekp + nkl + 1),
                          _mm256_permutevar8x32_epi32(v_k, perm));
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(etp + nkl + 1),
                          _mm256_permutevar8x32_epi32(vt, perm));
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(ec1p + nkl + 1),
                          _mm256_permutevar8x32_epi32(vc1, perm));
      nkl += __builtin_popcount(static_cast<unsigned>(mask));
    }
    cl += __builtin_popcount(static_cast<unsigned>(pm));
  }
  k = kl;
  nk = nkl;
  c = cl;
}
#endif

// Scratch buffers and kept edges for cross-population curves.
// Kept edges occupy indices 1..n in ek/et/ec1, with sentinels at 0
// (k=0, c1=0) and n+1 (k=M, c1=m1). Allele-boundary edges have t=0.
struct XpCurveWork {
  std::vector<int> ek, et, ec1;
  int n = 0;
  int64_t pairs[3] = {0, 0, 0};

  // Counting-sort + compressed interval-merge workspace.
  std::vector<int> cnt;
  IndexScratch idx;

  // Fallback for large cap (cap > 16 * n + 256).
  std::vector<XpEdge> stack;
  EventAccumulator3 acc;
  int simd = simd_level(); // vector level (see simd_level())

  explicit XpCurveWork(int M)
    : ek(M + 16), et(M + 16), ec1(M + 16), idx(M), stack(M + 2) {
  }

  // Build kept edges from existing PBWT arrays (uses AVX2 8-wide / SSE2 4-wide
  // when PopSplit, with portable branch-free fallback).
  template <bool PopSplit>
  void build_from_pbwt_impl(const int* EHH_RESTRICT a,
                            const int* EHH_RESTRICT d,
                            const int* EHH_RESTRICT hpop, int m0,
                            const int* bcnt, int M, int m1, int q, int t_cap) {
    const int q1 = q + 1;
    const int d_min = q1 - t_cap;
    int* EHH_RESTRICT ekp = ek.data();
    int* EHH_RESTRICT etp = et.data();
    int* EHH_RESTRICT ec1p = ec1.data();
    ekp[0] = 0;
    etp[0] = 0;
    ec1p[0] = 0;
    int nk = 0, c = 0, k = 1;
    int bnd[3] = {bcnt[0], bcnt[0] + bcnt[1], M - 1};
    int cb[2] = {0, 0};
#if defined(__SSE2__)
    // Number of set bits in pm & ((1 << (b + 1)) - 1), for 4-bit pm and b=0..3
    static constexpr uint8_t pref4[16][4] = {
      {0,0,0,0}, {1,1,1,1}, {0,1,1,1}, {1,2,2,2},
      {0,0,1,1}, {1,1,2,2}, {0,1,2,2}, {1,2,3,3},
      {0,0,0,1}, {1,1,1,2}, {0,1,1,2}, {1,2,2,3},
      {0,0,1,2}, {1,1,2,3}, {0,1,2,3}, {1,2,3,4}
    };
    const int thresh = (d_min <= 0) ? -1 : (d_min - 1);
    const __m128i vd_thresh = _mm_set1_epi32(thresh);
    const __m128i vm0_thresh = _mm_set1_epi32(m0 - 1);
    const bool sse2 = simd >= 1;
#endif
    for (int seg = 0; seg < 3; seg++) {
      int k_last = (seg < 2) ? std::min(bnd[seg], M - 1) : (M - 1);
      if constexpr (PopSplit) {
#if defined(EHH_X86_AVX2)
        if (simd >= 2) {
          select_xp_seg_avx2(a, d, m0, q1, d_min, k_last, ekp, etp, ec1p, k,
                             nk, c);
        }
#endif
#if defined(__SSE2__)
        for (; sse2 && k + 3 <= k_last; k += 4) {
          __m128i va = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(a + k - 1));
          int pm = _mm_movemask_ps(
            _mm_castsi128_ps(_mm_cmpgt_epi32(va, vm0_thresh)));
          __m128i vd = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(d + k));
          int mask = _mm_movemask_ps(
            _mm_castsi128_ps(_mm_cmpgt_epi32(vd, vd_thresh)));
          const uint8_t* p4 = pref4[pm];
          if (mask) {
            ekp[nk + 1] = k;     etp[nk + 1] = q1 - d[k];     ec1p[nk + 1] = c + p4[0]; nk += (mask & 1);
            ekp[nk + 1] = k + 1; etp[nk + 1] = q1 - d[k + 1]; ec1p[nk + 1] = c + p4[1]; nk += (mask >> 1) & 1;
            ekp[nk + 1] = k + 2; etp[nk + 1] = q1 - d[k + 2]; ec1p[nk + 1] = c + p4[2]; nk += (mask >> 2) & 1;
            ekp[nk + 1] = k + 3; etp[nk + 1] = q1 - d[k + 3]; ec1p[nk + 1] = c + p4[3]; nk += (mask >> 3);
          }
          c += p4[3];
        }
#endif
      }
      for (; k <= k_last; k++) {
        int h = a[k - 1];
        c += PopSplit ? (h >= m0) : hpop[h];
        int dk = d[k];
        ekp[nk + 1] = k;
        etp[nk + 1] = q1 - dk;
        ec1p[nk + 1] = c;
        nk += (dk >= d_min);
      }
      if (seg < 2) cb[seg] = (bnd[seg] >= M) ? m1 : c;
    }
    n = nk;
    ekp[nk + 1] = M;
    etp[nk + 1] = std::numeric_limits<int>::min() + 1;
    ec1p[nk + 1] = m1;
    int n1[3] = {cb[0], cb[1] - cb[0], m1 - cb[1]};
    auto c2 = [](int64_t x) { return x * (x - 1) / 2; };
    pairs[0] = pairs[1] = pairs[2] = 0;
    for (int b = 0; b < 3; b++) {
      pairs[0] += c2(bcnt[b]);
      pairs[1] += c2(bcnt[b] - n1[b]);
      pairs[2] += c2(n1[b]);
    }
  }

  void build_from_pbwt(const int* a, const int* d, const int* hpop,
                       bool pop_split, int m0, const int* bcnt, int M, int m1,
                       int q, int t_cap) {
    if (pop_split) {
      build_from_pbwt_impl<true>(a, d, hpop, m0, bcnt, M, m1, q, t_cap);
    } else {
      build_from_pbwt_impl<false>(a, d, hpop, m0, bcnt, M, m1, q, t_cap);
    }
  }
};

template <typename Idx>
inline void merge_xp_buckets(int n, int cap, int n_ev,
                             const int* EHH_RESTRICT ek,
                             const int* EHH_RESTRICT et,
                             const int* EHH_RESTRICT ec1,
                             int* EHH_RESTRICT cnt,
                             Idx* EHH_RESTRICT sorted,
                             const Idx* EHH_RESTRICT iota,
                             Idx* EHH_RESTRICT lo,
                             Idx* EHH_RESTRICT hi, PairCurve* cvs) {
  for (int i = 1; i <= n; i++) {
    sorted[cnt[et[i]]++] = static_cast<Idx>(i);
  }
  const size_t nbytes = static_cast<size_t>(n + 1) * sizeof(Idx);
  std::memcpy(lo, iota, nbytes);
  std::memcpy(hi, iota, nbytes);

  for (int c = 0; c < 3; c++) {
    cvs[c].tc.resize(n_ev);
    cvs[c].wc.resize(n_ev);
  }
  int* EHH_RESTRICT tc0 = cvs[0].tc.data();
  int* EHH_RESTRICT tc1 = cvs[1].tc.data();
  int* EHH_RESTRICT tc2 = cvs[2].tc.data();
  double* EHH_RESTRICT wc0 = cvs[0].wc.data();
  double* EHH_RESTRICT wc1 = cvs[1].wc.data();
  double* EHH_RESTRICT wc2 = cvs[2].wc.data();
  int p0 = n_ev, p1 = n_ev, p2 = n_ev;
  int start = 0;
  for (int t = cap; t >= 1; t--) {
    int end = cnt[t];
    if (end == start) continue;
    int64_t a0 = 0, a1 = 0, a2 = 0;
    for (int j = start; j < end; j++) {
      const int i = sorted[j];
      const int L = lo[i - 1];
      const int R = hi[i];
      const int km = ek[i];
      const int c1m = ec1[i];
      const int n_l = km - ek[L];
      const int n_r = ek[R + 1] - km;
      const int l1 = c1m - ec1[L];
      const int r1 = ec1[R + 1] - c1m;
      a0 += static_cast<int64_t>(n_l) * n_r;
      a1 += static_cast<int64_t>(n_l - l1) * (n_r - r1);
      a2 += static_cast<int64_t>(l1) * r1;
      hi[L] = static_cast<Idx>(R);
      lo[R] = static_cast<Idx>(L);
    }
    if (a0 != 0) { --p0; tc0[p0] = t; wc0[p0] = static_cast<double>(a0); }
    if (a1 != 0) { --p1; tc1[p1] = t; wc1[p1] = static_cast<double>(a1); }
    if (a2 != 0) { --p2; tc2[p2] = t; wc2[p2] = static_cast<double>(a2); }
    start = end;
  }
  int pv[3] = {p0, p1, p2};
  for (int c = 0; c < 3; c++) {
    int p = pv[c];
    int len = n_ev - p;
    if (p > 0 && len > 0) {
      std::memmove(cvs[c].tc.data(), cvs[c].tc.data() + p,
                   static_cast<size_t>(len) * sizeof(int));
      std::memmove(cvs[c].wc.data(), cvs[c].wc.data() + p,
                   static_cast<size_t>(len) * sizeof(double));
    }
    cvs[c].tc.resize(len);
    cvs[c].wc.resize(len);
  }
}

// Build the three XP curves (pooled, pop 0, pop 1) from the kept edges in wk.
void build_xp_curves(XpCurveWork& wk, int cap, PairCurve* cvs) {
  const int n = wk.n;
  for (int c = 0; c < 3; c++) {
    cvs[c].P0 = static_cast<double>(wk.pairs[c]);
    cvs[c].tc.clear();
    cvs[c].wc.clear();
  }
  if (n == 0 || cap <= 0) return;

  const int* EHH_RESTRICT ek = wk.ek.data();
  const int* EHH_RESTRICT et = wk.et.data();
  const int* EHH_RESTRICT ec1 = wk.ec1.data();

  if (static_cast<int64_t>(cap) <= 16 * static_cast<int64_t>(n) + 256) {
    const size_t need = static_cast<size_t>(cap) + 2;
    if (wk.cnt.size() < need) {
      wk.cnt.resize(std::max(need, 2 * wk.cnt.size()));
    }
    int* EHH_RESTRICT cnt = wk.cnt.data();
    std::memset(cnt, 0, static_cast<size_t>(cap + 1) * sizeof(int));
    for (int i = 1; i <= n; i++) {
      cnt[et[i]]++;
    }
    int total = 0;
    int n_ev = 0;
    for (int t = cap; t >= 1; t--) {
      int ct = cnt[t];
      cnt[t] = total;
      total += ct;
      n_ev += (ct != 0);
    }
    const int n_pos = total;
    if (n_pos == 0) return;
    cnt[0] = n_pos; // allele-boundary edges (t = 0) land past n_pos
    if (n <= wk.idx.lim16) {
      merge_xp_buckets(n, cap, n_ev, ek, et, ec1, cnt, wk.idx.sorted16.data(),
                       wk.idx.iota16.data(), wk.idx.lo16.data(),
                       wk.idx.hi16.data(), cvs);
    } else {
      merge_xp_buckets(n, cap, n_ev, ek, et, ec1, cnt, wk.idx.sorted32.data(),
                       wk.idx.iota32.data(), wk.idx.lo32.data(),
                       wk.idx.hi32.data(), cvs);
    }
    return;
  }

  // Fallback for large cap (monotone stack + EventAccumulator3).
  wk.acc.ensure(cap);
  int64_t* EHH_RESTRICT wsum = wk.acc.wsum.data();
  uint64_t* EHH_RESTRICT bits = wk.acc.bits.data();
  size_t lo_w = wk.acc.lo, hi_w = wk.acc.hi;
  XpEdge* EHH_RESTRICT st = wk.stack.data();
  XpEdge top = {0, std::numeric_limits<int>::min(), 0};
  int sp = 0;
  for (int i = 1; i <= n + 1; i++) {
    const XpEdge cur = {ek[i], et[i], ec1[i]};
    while (top.t >= cur.t) {
      const XpEdge j = top;
      const XpEdge left = st[sp--];
      top = left;
      if (j.t >= 1) {
        int n_l = j.k - left.k, n_r = cur.k - j.k;
        int l1 = j.c1 - left.c1, r1 = cur.c1 - j.c1;
        int64_t* ws = wsum + 4 * static_cast<size_t>(j.t);
        ws[0] += static_cast<int64_t>(n_l) * n_r;
        ws[1] += static_cast<int64_t>(n_l - l1) * (n_r - r1);
        ws[2] += static_cast<int64_t>(l1) * r1;
        size_t kw = static_cast<size_t>(j.t) >> 6;
        bits[kw] |= static_cast<uint64_t>(1) << (j.t & 63);
        lo_w = std::min(lo_w, kw);
        hi_w = std::max(hi_w, kw);
      }
    }
    st[++sp] = top;
    top = cur;
  }
  wk.acc.lo = lo_w;
  wk.acc.hi = hi_w;
  wk.acc.extract(cvs);
}

/******************************************************************************/
// Geometry of one sweep: positions and distances in processing order

struct SweepGeometry {
  int n;                     // number of loci
  std::vector<double> dist;  // cumulative physical distance from step 0
  std::vector<double> cum;   // cumulative scaled distance from step 0
  std::vector<int> last_big; // last step u <= r with gap(u-1, u) > max_gap

  SweepGeometry(const TaskView& task, const ScanParams& p, bool forward) {
    n = static_cast<int>(task.pos.size());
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
double integrate_curve(const PairCurve& cv, double H0, int T, int q,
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
    // without a branch (whether the next event is at the next offset is hard
    // to predict): if te == ts, the difference of distances is exactly 0, and
    // adding Hs * 0 = +0 leaves the sum as it is
    sum += Hs * (g.cd(q, te) - g.cd(q, ts));
    tprev = te;
    prevH = Hs;
    if (te >= T) break;
  }
  return sum;
}

/******************************************************************************/
// The PBWT state of a sweep

// The order and divergences after some step: what a chunk of a sweep
// starts from (see run_scan)
struct PbwtState {
  std::vector<int> a, d;
};

#if defined(EHH_X86_AVX2)
// The loop of Pbwt::update_2_bits() when one allele (`rare`, 0 or 1) is
// carried by few haplotypes. The haplotypes of the sorted order are taken
// 8 at a time: their alleles are gathered from the bits (one gather), and a
// block without the rare allele, the common case, is moved to the block of
// the common allele with vector loads and stores. Only its first divergence
// can change (the largest divergence since the last haplotype of the common
// allele, p_c), and the largest divergence of the block is kept in a vector
// for the next haplotype with the rare allele (p_r). Blocks that hold the
// rare allele, and the last m % 8 haplotypes, take the scalar steps of
// update_2(). Same result as the scalar loop.
__attribute__((target("avx2")))
void update_2_rare_avx2(int k, int m, int rare, const uint64_t* EHH_RESTRICT xb,
                        const int* EHH_RESTRICT ap, const int* EHH_RESTRICT dp,
                        int* EHH_RESTRICT at0, int* EHH_RESTRICT dt0,
                        int* EHH_RESTRICT at1, int* EHH_RESTRICT dt1) {
  // the outputs and pending divergences of the common (c) and rare (r)
  // alleles
  int* EHH_RESTRICT atc = rare ? at0 : at1;
  int* EHH_RESTRICT dtc = rare ? dt0 : dt1;
  int* EHH_RESTRICT atr = rare ? at1 : at0;
  int* EHH_RESTRICT dtr = rare ? dt1 : dt0;
  int pc = k + 1, pr = k + 1;
  __m256i vpr = _mm256_setzero_si256(); // pr, of the blocks moved whole
  const int* xw = reinterpret_cast<const int*>(xb); // bit h of word h / 32
  const __m256i low5 = _mm256_set1_epi32(31);
  const int flip = rare ? 0 : 0xFF; // the rare haplotypes as set bits
  int i = 0;
  for (; i + 8 <= m; i += 8) {
    const __m256i h = _mm256_loadu_si256(
      reinterpret_cast<const __m256i*>(ap + i));
    const __m256i w = _mm256_i32gather_epi32(xw, _mm256_srli_epi32(h, 5), 4);
    // bit h % 32 of each word, moved to the top bit of its lane
    const __m256i b = _mm256_slli_epi32(
      _mm256_srlv_epi32(w, _mm256_and_si256(h, low5)), 31);
    const int ones = _mm256_movemask_ps(_mm256_castsi256_ps(b));
    const __m256i dv = _mm256_loadu_si256(
      reinterpret_cast<const __m256i*>(dp + i));
    if ((ones ^ flip) == 0) {
      // no rare allele: the 8 to the common block, the first divergence
      // raised to pc (pc is 0 after a common haplotype)
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(atc), h);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(dtc), dv);
      if (pc > dp[i]) dtc[0] = pc;
      atc += 8;
      dtc += 8;
      pc = 0;
      vpr = _mm256_max_epi32(vpr, dv);
    } else {
      // fold the vector pr in, then the scalar steps
      alignas(32) int lanes[8];
      _mm256_store_si256(reinterpret_cast<__m256i*>(lanes), vpr);
      for (int j = 0; j < 8; j++) pr = std::max(pr, lanes[j]);
      vpr = _mm256_setzero_si256();
      for (int j = i; j < i + 8; j++) {
        const int hh = ap[j];
        const int d = dp[j];
        pc = std::max(pc, d);
        pr = std::max(pr, d);
        if (static_cast<int>((xb[static_cast<unsigned>(hh) >> 6] >>
                              (hh & 63)) & 1) == rare) {
          *atr++ = hh;
          *dtr++ = pr;
          pr = 0;
        } else {
          *atc++ = hh;
          *dtc++ = pc;
          pc = 0;
        }
      }
    }
  }
  if (i < m) {
    alignas(32) int lanes[8];
    _mm256_store_si256(reinterpret_cast<__m256i*>(lanes), vpr);
    for (int j = 0; j < 8; j++) pr = std::max(pr, lanes[j]);
    for (; i < m; i++) {
      const int hh = ap[i];
      const int d = dp[i];
      pc = std::max(pc, d);
      pr = std::max(pr, d);
      if (static_cast<int>((xb[static_cast<unsigned>(hh) >> 6] >>
                            (hh & 63)) & 1) == rare) {
        *atr++ = hh;
        *dtr++ = pr;
        pr = 0;
      } else {
        *atc++ = hh;
        *dtc++ = pc;
        pc = 0;
      }
    }
  }
}

// The same for three alleles (Pbwt::update_3(), unphased genotypes 0, 1,
// 2), when allele `common` is carried by most haplotypes: the blocks of 8
// haplotypes that all carry it are moved whole, the others take the scalar
// steps of update_3(). nb is scratch space for ceil(m / 64) words, set
// here to bit h = 1 if haplotype h does not carry the common allele.
__attribute__((target("avx2")))
void update_3_rare_avx2(int k, int m, int common,
                        const unsigned char* EHH_RESTRICT x,
                        uint64_t* EHH_RESTRICT nb,
                        const int* EHH_RESTRICT ap, const int* EHH_RESTRICT dp,
                        int* at[3], int* dt[3]) {
  // the bits of the haplotypes without the common allele, 32 at a time
  {
    const __m256i c = _mm256_set1_epi8(static_cast<char>(common));
    uint32_t* nw = reinterpret_cast<uint32_t*>(nb);
    int h = 0;
    for (; h + 32 <= m; h += 32) {
      const __m256i v = _mm256_loadu_si256(
        reinterpret_cast<const __m256i*>(x + h));
      nw[h >> 5] = ~static_cast<uint32_t>(
        _mm256_movemask_epi8(_mm256_cmpeq_epi8(v, c)));
    }
    if (h < m) {
      uint32_t w = 0;
      for (int j = h; j < m; j++) {
        w |= static_cast<uint32_t>(x[j] != common) << (j - h);
      }
      nw[h >> 5] = w;
    }
  }
  int* EHH_RESTRICT at0 = at[0];
  int* EHH_RESTRICT at1 = at[1];
  int* EHH_RESTRICT at2 = at[2];
  int* EHH_RESTRICT dt0 = dt[0];
  int* EHH_RESTRICT dt1 = dt[1];
  int* EHH_RESTRICT dt2 = dt[2];
  int p0 = k + 1, p1 = k + 1, p2 = k + 1;
  __m256i vpo = _mm256_setzero_si256(); // the other two p, of whole blocks
  const int* nw = reinterpret_cast<const int*>(nb);
  const __m256i low5 = _mm256_set1_epi32(31);
  alignas(32) int lanes[8];
  // fold the largest divergence of the blocks moved whole into the pending
  // divergences of the other two alleles, then the scalar steps of
  // update_3() for haplotypes i0..i1-1
#define EHH_RARE3_SCALAR(i0, i1)                                          \
  {                                                                       \
    _mm256_store_si256(reinterpret_cast<__m256i*>(lanes), vpo);           \
    vpo = _mm256_setzero_si256();                                         \
    int mx = 0;                                                           \
    for (int j = 0; j < 8; j++) mx = std::max(mx, lanes[j]);              \
    if (common != 0) p0 = std::max(p0, mx);                               \
    if (common != 1) p1 = std::max(p1, mx);                               \
    if (common != 2) p2 = std::max(p2, mx);                               \
    for (int j = (i0); j < (i1); j++) {                                   \
      const int hh = ap[j];                                               \
      const int d = dp[j];                                                \
      p0 = std::max(p0, d);                                               \
      p1 = std::max(p1, d);                                               \
      p2 = std::max(p2, d);                                               \
      const int s = x[hh];                                                \
      if (s == 0) {                                                       \
        *at0++ = hh;                                                      \
        *dt0++ = p0;                                                      \
        p0 = 0;                                                           \
      } else if (s == 1) {                                                \
        *at1++ = hh;                                                      \
        *dt1++ = p1;                                                      \
        p1 = 0;                                                           \
      } else {                                                            \
        *at2++ = hh;                                                      \
        *dt2++ = p2;                                                      \
        p2 = 0;                                                           \
      }                                                                   \
    }                                                                     \
  }
  int i = 0;
  for (; i + 8 <= m; i += 8) {
    const __m256i h = _mm256_loadu_si256(
      reinterpret_cast<const __m256i*>(ap + i));
    const __m256i w = _mm256_i32gather_epi32(nw, _mm256_srli_epi32(h, 5), 4);
    const __m256i b = _mm256_slli_epi32(
      _mm256_srlv_epi32(w, _mm256_and_si256(h, low5)), 31);
    const __m256i dv = _mm256_loadu_si256(
      reinterpret_cast<const __m256i*>(dp + i));
    if (_mm256_movemask_ps(_mm256_castsi256_ps(b)) == 0) {
      // all 8 with the common allele (one of three cases, so that its
      // pointers stay in registers)
      if (common == 0) {
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(at0), h);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dt0), dv);
        if (p0 > dp[i]) dt0[0] = p0;
        at0 += 8;
        dt0 += 8;
        p0 = 0;
      } else if (common == 1) {
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(at1), h);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dt1), dv);
        if (p1 > dp[i]) dt1[0] = p1;
        at1 += 8;
        dt1 += 8;
        p1 = 0;
      } else {
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(at2), h);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(dt2), dv);
        if (p2 > dp[i]) dt2[0] = p2;
        at2 += 8;
        dt2 += 8;
        p2 = 0;
      }
      vpo = _mm256_max_epi32(vpo, dv);
    } else {
      EHH_RARE3_SCALAR(i, i + 8)
    }
  }
  if (i < m) EHH_RARE3_SCALAR(i, m)
#undef EHH_RARE3_SCALAR
}
#endif

// A phased update takes update_2_rare_avx2() when the rarer allele is
// carried by at most 1 / kRareDiv of the haplotypes: 4 was the fastest of
// 1-64 for XP-EHH and iHS on the W benchmark (16,000 haplotypes; laptop,
// cycle counts, December 2026), the larger fractions still gaining because
// the haplotypes of an allele come in runs in the sorted order.
constexpr int kRareDiv = 4;

struct Pbwt {
  int M;             // number of haplotypes
  int K;             // number of alleles (2 phased, 3 unphased)
  std::vector<int> a, d;         // the state
  std::vector<int> a_tmp, d_tmp; // scratch space of the updates
  // number of haplotypes carrying each allele at the last step added, i.e.
  // the sizes of the blocks of the sorted order (the update is a stable
  // partition by the allele: block s holds the haplotypes with allele s)
  int cnt[3] = {0, 0, 0};
  // earliest step since which every polymorphic locus has shared the same
  // allele partition (up to 0 <-> 1 complementation tracked by inv_parity)
  int inv_since = 0;
  int inv_parity = 0;

  // before the first step (or starting a warm-up at step r_start, where all
  // haplotypes match over the empty suffix beginning at r_start)
  explicit Pbwt(int M, int K, int r_start = 0)
    : M(M), K(K), a(M), d(M, r_start), a_tmp(M), d_tmp(M) {
    for (int i = 0; i < M; i++) a[i] = i;
  }

  // from a saved state (taken over)
  Pbwt(int M, int K, PbwtState&& st)
    : M(M), K(K), a(std::move(st.a)), d(std::move(st.d)), a_tmp(M),
      d_tmp(M) {}

  // add step k, with allele x[h] (0..K-1) for haplotype h and allele counts
  // al_cnt[0..K-1] already computed during decoding
  void update(int k, const std::vector<unsigned char>& x, const int al_cnt[3]) {
    if (K == 2) {
      if (M >= pack_min || use_rare(al_cnt)) {
        update_2_packed(k, x.data(), al_cnt);
      } else {
        update_2(k, x.data(), al_cnt);
      }
    } else {
      update_3(k, x.data(), al_cnt);
    }
  }

  // Durbin's algorithm 2 for two alleles: a stable partition of the order
  // by the allele, which also updates the divergences (p0, p1: the largest
  // divergence since the last haplotype of each allele). The haplotypes of
  // each allele come in runs in the sorted order, so the branch on the
  // allele is well predicted.
  void update_2(int k, const unsigned char* EHH_RESTRICT x,
                const int al_cnt[3]) {
    const int m = M; // (a local copy: M could alias the int stores below)
    cnt[0] = al_cnt[0];
    cnt[1] = al_cnt[1];
    cnt[2] = 0;
    // Monomorphic locus: order a and divergences d[1..m-1] are unchanged.
    if (cnt[0] == m || cnt[1] == m) {
      if (m > 0) d[0] = k + 1;
      return;
    }
    int* EHH_RESTRICT at0 = a_tmp.data();
    int* EHH_RESTRICT dt0 = d_tmp.data();
    int* EHH_RESTRICT at1 = at0 + cnt[0];
    int* EHH_RESTRICT dt1 = dt0 + cnt[0];
    const int* EHH_RESTRICT ap = a.data();
    const int* EHH_RESTRICT dp = d.data();
    int p0 = k + 1, p1 = k + 1;
    for (int i = 0; i < m; i++) {
      int h = ap[i];
      int dv = dp[i];
      p0 = std::max(p0, dv);
      p1 = std::max(p1, dv);
      if (x[h]) {
        *at1++ = h;
        *dt1++ = p1;
        p1 = 0;
      } else {
        *at0++ = h;
        *dt0++ = p0;
        p0 = 0;
      }
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }

  // update_2() for very many haplotypes. The update reads the allele of
  // each haplotype in the sorted order, i.e. at random: once the alleles
  // (one byte each) no longer fit in the first level cache beside the
  // order and the divergences that stream through it, most of these reads
  // miss it. The alleles are therefore first packed into one bit each.
  // The result is the same as that of update_2().
  int pack_min = 1 << 15;      // ScanParams::pack_min

  // whether a phased update takes update_2_rare_avx2(): with AVX2, at a
  // polymorphic locus whose rarer allele is carried by at most M / kRareDiv
  // haplotypes
  bool use_rare(const int al_cnt[3]) const {
#if defined(EHH_X86_AVX2)
    const int minor = std::min(al_cnt[0], al_cnt[1]);
    return minor > 0 && static_cast<long long>(minor) * kRareDiv <= M &&
      simd_level() >= 2;
#else
    (void)al_cnt;
    return false;
#endif
  }
  std::vector<uint64_t> xbits; // scratch space of update_2_packed()

  void update_2_packed(int k, const unsigned char* EHH_RESTRICT x,
                       const int al_cnt[3]) {
    const int m = M;
    if (al_cnt[0] == m || al_cnt[1] == m) {
      // (monomorphic: nothing to pack)
      update_2_bits(k, nullptr, al_cnt);
      return;
    }
    const size_t n_words = (static_cast<size_t>(m) + 63) / 64;
    if (xbits.size() < n_words) xbits.resize(n_words);
    uint64_t* EHH_RESTRICT xb = xbits.data();
    {
      int i = 0;
      size_t w = 0;
#if defined(__SSE2__)
      const bool sse2 = simd_level() >= 1;
      for (; sse2 && i + 64 <= m; i += 64, w++) {
        uint64_t bits = 0;
        for (int j = 0; j < 4; j++) {
          __m128i v = _mm_loadu_si128(
            reinterpret_cast<const __m128i*>(x + i + 16 * j));
          // the alleles are 0 or 1: bit 0 of each byte, moved to its top
          uint64_t mk = static_cast<uint64_t>(
            _mm_movemask_epi8(_mm_slli_epi16(v, 7)));
          bits |= mk << (16 * j);
        }
        xb[w] = bits;
      }
#endif
      for (; i < m; i += 64, w++) {
        uint64_t bits = 0;
        const int end = std::min(m, i + 64);
        for (int j = i; j < end; j++) {
          bits |= static_cast<uint64_t>(x[j] & 1) << (j - i);
        }
        xb[w] = bits;
      }
    }
    update_2_bits(k, xb, al_cnt);
  }

  // update_2() with the allele of haplotype h read from bit h of xb (bit
  // h % 64 of word h / 64): the second half of update_2_packed(), and the
  // update of the packed input (PackedColumns) from pack_min haplotypes.
  // xb is not read at a monomorphic locus (and may then be null).
  void update_2_bits(int k, const uint64_t* EHH_RESTRICT xb,
                     const int al_cnt[3]) {
    const int m = M;
    cnt[0] = al_cnt[0];
    cnt[1] = al_cnt[1];
    cnt[2] = 0;
    if (cnt[0] == m || cnt[1] == m) {
      if (m > 0) d[0] = k + 1;
      return;
    }
    int* EHH_RESTRICT at0 = a_tmp.data();
    int* EHH_RESTRICT dt0 = d_tmp.data();
    int* EHH_RESTRICT at1 = at0 + cnt[0];
    int* EHH_RESTRICT dt1 = dt0 + cnt[0];
    const int* EHH_RESTRICT ap = a.data();
    const int* EHH_RESTRICT dp = d.data();
#if defined(EHH_X86_AVX2)
    if (use_rare(al_cnt)) {
      update_2_rare_avx2(k, m, cnt[1] <= cnt[0] ? 1 : 0, xb, ap, dp, at0, dt0,
                         at1, dt1);
      a.swap(a_tmp);
      d.swap(d_tmp);
      return;
    }
#endif
    int p0 = k + 1, p1 = k + 1;
    for (int i = 0; i < m; i++) {
      int h = ap[i];
      int dv = dp[i];
      p0 = std::max(p0, dv);
      p1 = std::max(p1, dv);
      if ((xb[static_cast<unsigned>(h) >> 6] >> (h & 63)) & 1) {
        *at1++ = h;
        *dt1++ = p1;
        p1 = 0;
      } else {
        *at0++ = h;
        *dt0++ = p0;
        p0 = 0;
      }
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }

  // the same for three alleles (unphased genotypes 0, 1, 2)
  void update_3(int k, const unsigned char* EHH_RESTRICT x,
                const int al_cnt[3]) {
    const int m = M;
    cnt[0] = al_cnt[0];
    cnt[1] = al_cnt[1];
    cnt[2] = al_cnt[2];
    if (cnt[0] == m || cnt[1] == m || cnt[2] == m) {
      if (m > 0) d[0] = k + 1;
      return;
    }
    int* EHH_RESTRICT at0 = a_tmp.data();
    int* EHH_RESTRICT dt0 = d_tmp.data();
    int* EHH_RESTRICT at1 = at0 + cnt[0];
    int* EHH_RESTRICT dt1 = dt0 + cnt[0];
    int* EHH_RESTRICT at2 = at1 + cnt[1];
    int* EHH_RESTRICT dt2 = dt1 + cnt[1];
    const int* EHH_RESTRICT ap = a.data();
    const int* EHH_RESTRICT dp = d.data();
#if defined(EHH_X86_AVX2)
    // (most haplotypes with one allele: blocks moved whole)
    const int common = cnt[0] >= cnt[1] ? (cnt[0] >= cnt[2] ? 0 : 2)
                                        : (cnt[1] >= cnt[2] ? 1 : 2);
    if (static_cast<long long>(m - cnt[common]) * kRareDiv <= m &&
        simd_level() >= 2) {
      const size_t n_words = (static_cast<size_t>(m) + 63) / 64;
      if (xbits.size() < n_words) xbits.resize(n_words);
      int* at[3] = {at0, at1, at2};
      int* dt[3] = {dt0, dt1, dt2};
      update_3_rare_avx2(k, m, common, x, xbits.data(), ap, dp, at, dt);
      a.swap(a_tmp);
      d.swap(d_tmp);
      return;
    }
#endif
    int p0 = k + 1, p1 = k + 1, p2 = k + 1;
    for (int i = 0; i < m; i++) {
      int h = ap[i];
      int dv = dp[i];
      p0 = std::max(p0, dv);
      p1 = std::max(p1, dv);
      p2 = std::max(p2, dv);
      int s = x[h];
      if (s == 0) {
        *at0++ = h;
        *dt0++ = p0;
        p0 = 0;
      } else if (s == 1) {
        *at1++ = h;
        *dt1++ = p1;
        p1 = 0;
      } else {
        *at2++ = h;
        *dt2++ = p2;
        p2 = 0;
      }
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }

  // Polymorphic locus with the exact same haplotype alleles as the last
  // polymorphic locus: order a and internal block divergences are unchanged.
  void update_same_poly(int k, const int al_cnt[3]) {
    cnt[0] = al_cnt[0];
    cnt[1] = al_cnt[1];
    cnt[2] = al_cnt[2];
    if (cnt[0] > 0) d[0] = k + 1;
    if (cnt[1] > 0) d[cnt[0]] = k + 1;
    if (cnt[2] > 0) d[cnt[0] + cnt[1]] = k + 1;
  }

  // Phased polymorphic locus whose alleles are the exact complement (0 <-> 1)
  // of the last polymorphic locus: swap the two blocks intact via memcpy.
  void update_flip_2(int k, const int al_cnt[3]) {
    const int m1_old = al_cnt[0];
    const int m0_old = al_cnt[1];
    cnt[0] = m1_old;
    cnt[1] = m0_old;
    cnt[2] = 0;
    std::memcpy(a_tmp.data(), a.data() + m0_old,
                static_cast<size_t>(m1_old) * sizeof(int));
    std::memcpy(a_tmp.data() + m1_old, a.data(),
                static_cast<size_t>(m0_old) * sizeof(int));
    d_tmp[0] = k + 1;
    if (m1_old > 1) {
      std::memcpy(d_tmp.data() + 1, d.data() + m0_old + 1,
                  static_cast<size_t>(m1_old - 1) * sizeof(int));
    }
    d_tmp[m1_old] = k + 1;
    if (m0_old > 1) {
      std::memcpy(d_tmp.data() + m1_old + 1, d.data() + 1,
                  static_cast<size_t>(m0_old - 1) * sizeof(int));
    }
    a.swap(a_tmp);
    d.swap(d_tmp);
  }
};

// whether the m bytes of a and b are the same (the first 8 compared first:
// most loci differ from the last polymorphic one there)
inline bool same_bytes(const unsigned char* a, const unsigned char* b, int m) {
  if (m >= 8) {
    uint64_t wa, wb;
    std::memcpy(&wa, a, 8);
    std::memcpy(&wb, b, 8);
    if (wa != wb) return false;
  } else if (m > 0 && a[0] != b[0]) {
    return false;
  }
  return std::memcmp(a, b, static_cast<size_t>(m)) == 0;
}

inline bool is_complement_01(const unsigned char* EHH_RESTRICT x,
                             const unsigned char* EHH_RESTRICT y, int M) {
  int i = 0;
  for (; i + 8 <= M; i += 8) {
    uint64_t wx, wy;
    std::memcpy(&wx, x + i, 8);
    std::memcpy(&wy, y + i, 8);
    if ((wx ^ wy) != 0x0101010101010101ULL) return false;
  }
  for (; i < M; i++) {
    if ((x[i] ^ y[i]) != 1) return false;
  }
  return true;
}

/******************************************************************************/
// Decoding of a column of genotypes into haplotype alleles (with fused allele
// counting and a contiguous-row fast path)

struct RowAccess {
  const size_t* rp;
  size_t n;
  size_t row0;
  bool contig;

  explicit RowAccess(const std::vector<size_t>& rows)
    : rp(rows.data()), n(rows.size()), row0(rows.empty() ? 0 : rows[0]),
      contig(true) {
    for (size_t i = 1; i < n; i++) {
      if (rp[i] != row0 + i) {
        contig = false;
        break;
      }
    }
  }
};

struct Decoder {
  bool phased;
  // phased: the alleles of the two haplotypes of each byte value, as the
  // two bytes written to x (0xFFFF if missing); unphased: low byte = dosage
  // (0..2), high byte = dosage >> 1 (0..1), 0xFFFF if missing.
  uint16_t lut12[256];
  uint16_t lutg[256];

  Decoder(bool phased, const ByteCode& code) : phased(phased) {
    // only the tables of the data type are read (hap1 and hap2, or dosage:
    // the caller need not fill the other, see ehh_core.h), and the unused
    // table is set to missing. Values outside the valid range (and the -1
    // of missing bytes) are treated as missing, so that a wrong table can
    // never put an allele out of range in the PBWT
    for (int b = 0; b < 256; b++) {
      if (phased) {
        int v1 = code.hap1[b], v2 = code.hap2[b];
        bool ok = v1 >= 0 && v1 <= 1 && v2 >= 0 && v2 <= 1;
        unsigned char pair[2] = {
          static_cast<unsigned char>(ok ? v1 : 0xFF),
          static_cast<unsigned char>(ok ? v2 : 0xFF)};
        std::memcpy(&lut12[b], pair, 2);
        lutg[b] = 0xFFFF;
      } else {
        int g = code.dosage[b];
        if (g >= 0 && g <= 2) {
          lutg[b] = static_cast<uint16_t>(g | ((g >> 1) << 8));
        } else {
          lutg[b] = 0xFFFF;
        }
        lut12[b] = 0xFFFF;
      }
    }
  }

  // Decode one column into x and write the allele counts into al_cnt[0..2].
  // Returns false if a missing genotype is found (checked once from bad).
  bool decode(const unsigned char* EHH_RESTRICT col, const RowAccess& ra,
              std::vector<unsigned char>& x, int al_cnt[3]) const {
    const size_t n = ra.n;
    unsigned char* EHH_RESTRICT xp = x.data();
    if (phased) {
      const uint16_t* EHH_RESTRICT lut = lut12;
      uint16_t bad = 0;
      size_t n1 = 0;
      size_t i = 0;
      if (ra.contig) {
        const unsigned char* EHH_RESTRICT c = col + ra.row0;
        while (i < n) {
          const size_t end = std::min(n, i + static_cast<size_t>(255));
          uint32_t acc = 0;
          for (; i < end; i++) {
            uint16_t v = lut[c[i]];
            bad |= v;
            acc += v;
            std::memcpy(xp + 2 * i, &v, 2);
          }
          n1 += (acc & 0xFFu) + (acc >> 8);
        }
      } else {
        const size_t* EHH_RESTRICT rp = ra.rp;
        while (i < n) {
          const size_t end = std::min(n, i + static_cast<size_t>(255));
          uint32_t acc = 0;
          for (; i < end; i++) {
            uint16_t v = lut[col[rp[i]]];
            bad |= v;
            acc += v;
            std::memcpy(xp + 2 * i, &v, 2);
          }
          n1 += (acc & 0xFFu) + (acc >> 8);
        }
      }
      if ((bad & 0xFEFEu) != 0) return false;
      al_cnt[1] = static_cast<int>(n1);
      al_cnt[0] = static_cast<int>(2 * n - n1);
      al_cnt[2] = 0;
      return true;
    } else {
      const uint16_t* EHH_RESTRICT lut = lutg;
      uint16_t bad = 0;
      size_t sum = 0, n2 = 0;
      size_t i = 0;
      if (ra.contig) {
        const unsigned char* EHH_RESTRICT c = col + ra.row0;
        while (i < n) {
          const size_t end = std::min(n, i + static_cast<size_t>(127));
          uint32_t acc = 0;
          for (; i < end; i++) {
            uint16_t v = lut[c[i]];
            bad |= v;
            acc += v;
            xp[i] = static_cast<unsigned char>(v);
          }
          sum += (acc & 0xFFu);
          n2 += (acc >> 8);
        }
      } else {
        const size_t* EHH_RESTRICT rp = ra.rp;
        while (i < n) {
          const size_t end = std::min(n, i + static_cast<size_t>(127));
          uint32_t acc = 0;
          for (; i < end; i++) {
            uint16_t v = lut[col[rp[i]]];
            bad |= v;
            acc += v;
            xp[i] = static_cast<unsigned char>(v);
          }
          sum += (acc & 0xFFu);
          n2 += (acc >> 8);
        }
      }
      if ((bad & 0xFEFCu) != 0) return false;
      al_cnt[2] = static_cast<int>(n2);
      al_cnt[1] = static_cast<int>(sum - 2 * n2);
      al_cnt[0] = static_cast<int>(n) - al_cnt[1] - al_cnt[2];
      return true;
    }
  }
};

/******************************************************************************/
// The genotypes of a sweep, one locus at a time: a column source gives the
// alleles of the task's haplotypes at a locus and their counts (load()),
// and adds them to the PBWT (update()). The sweeps (run_sweep(), and the
// PBWT-only passes of run_tasks()) are templates on the source, so that
// the byte input compiles to the same code as before the packed input
// existed.

// The matrix of bytes, decoded through the tables of a ByteCode
struct ByteSource {
  const Decoder& dec;
  const unsigned char* base;
  size_t nrow;
};

class ByteColumns {
 public:
  ByteColumns(const ByteSource& src, const TaskView& t, int M)
    : src_(src), ra_(t.rows), M_(M), x_(M), prev_(M) {}
  // the alleles of column c (false if a genotype of the task is missing)
  bool load(size_t c, int al_cnt[3]) {
    return src_.dec.decode(src_.base + src_.nrow * c, ra_, x_, al_cnt);
  }
  // add them to the PBWT, as step r
  void update(Pbwt& pb, int r, const int al_cnt[3]) {
    pb.update(r, x_, al_cnt);
  }
  // the reuse of neighbouring cores (run_sweep()): whether the alleles are
  // those of the last polymorphic locus kept (keep_as_prev()), or their
  // complement (phased only)
  bool same_as_prev() const { return same_bytes(x_.data(), prev_.data(), M_); }
  bool complement_of_prev() const {
    return is_complement_01(x_.data(), prev_.data(), M_);
  }
  void keep_as_prev() { prev_.swap(x_); }

 private:
  const ByteSource& src_;
  const RowAccess ra_;
  int M_;
  std::vector<unsigned char> x_, prev_;
};

// The number of set bits of a 64-bit word (portable: the builtins need the
// POPCNT instruction, which the default x86-64 target does not assume)
inline int popcount64(uint64_t x) {
  x = x - ((x >> 1) & 0x5555555555555555ULL);
  x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
  x = (x + (x >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
  return static_cast<int>((x * 0x0101010101010101ULL) >> 56);
}

// The n bits (1 <= n <= 64) from bit pos of the words src[0..n_words-1]
// (bit b is bit b % 64 of word b / 64), in the low bits of the result;
// never reads beyond the bits asked for
inline uint64_t read_bits(const uint64_t* src, size_t pos, int n) {
  const size_t w = pos >> 6;
  const int b = static_cast<int>(pos & 63);
  uint64_t v = src[w] >> b;
  if (b + n > 64) v |= src[w + 1] << (64 - b);
  return n == 64 ? v : (v & ((1ULL << n) - 1));
}

// Appends bits to a zeroed array of words, from bit 0 on
struct BitWriter {
  uint64_t* dst;
  size_t pos = 0;
  explicit BitWriter(uint64_t* d) : dst(d) {}
  // the low n bits of v (1 <= n <= 64; the others are 0)
  void put(uint64_t v, int n) {
    const size_t w = pos >> 6;
    const int b = static_cast<int>(pos & 63);
    dst[w] |= v << b;
    if (b + n > 64) dst[w + 1] = v >> (64 - b);
    pos += n;
  }
};

// The rows of a task as runs of consecutive rows, in the order of the task
struct RowRuns {
  std::vector<std::pair<size_t, size_t>> runs; // (first row, number of rows)
  explicit RowRuns(const std::vector<size_t>& rows) {
    for (size_t i = 0; i < rows.size(); i++) {
      if (!runs.empty() && rows[i] == runs.back().first + runs.back().second) {
        runs.back().second++;
      } else {
        runs.emplace_back(rows[i], 1);
      }
    }
  }
};

// Copies the bits of the rows of a task (bits_per_row each, 1 or 2) from
// a column into dst, n_dst words, in the order of the task (row i of the
// task at bits_per_row * i), the bits beyond them 0
void gather_rows(const uint64_t* EHH_RESTRICT col, const RowRuns& rr,
                 int bits_per_row, uint64_t* EHH_RESTRICT dst, size_t n_dst) {
  if (rr.runs.size() == 1 && rr.runs[0].first * bits_per_row % 64 == 0) {
    // one run starting at a word: a copy, and the end of the last word
    const size_t n_bits = rr.runs[0].second * bits_per_row;
    const size_t w0 = rr.runs[0].first * bits_per_row / 64;
    const size_t n_full = n_bits / 64;
    std::memcpy(dst, col + w0, n_full * sizeof(uint64_t));
    const int rest = static_cast<int>(n_bits % 64);
    if (rest > 0) dst[n_full] = col[w0 + n_full] & ((1ULL << rest) - 1);
    for (size_t w = n_full + (rest > 0); w < n_dst; w++) dst[w] = 0;
    return;
  }
  std::memset(dst, 0, n_dst * sizeof(uint64_t));
  BitWriter out(dst);
  for (const auto& run : rr.runs) {
    size_t pos = run.first * bits_per_row;
    size_t left = run.second * bits_per_row;
    while (left > 0) {
      const int n = static_cast<int>(std::min<size_t>(64, left));
      out.put(read_bits(col, pos, n), n);
      pos += n;
      left -= n;
    }
  }
}

#if defined(EHH_X86_AVX2)
// expand_bits(), 32 bits at a time, from x[h] on (h a multiple of 32);
// h is left at the first haplotype not done
__attribute__((target("avx2")))
void expand_bits_avx2(const uint64_t* EHH_RESTRICT xb, int m,
                      unsigned char* EHH_RESTRICT x, int& h) {
  // byte j of the 32 gets byte j / 8 of the bits, then is tested against
  // bit j % 8
  const __m256i spread = _mm256_setr_epi8(
    0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1,
    2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3);
  const __m256i sel = _mm256_set1_epi64x(
    static_cast<long long>(0x8040201008040201ULL));
  const __m256i one = _mm256_set1_epi8(1);
  for (; h + 32 <= m; h += 32) {
    const uint32_t v = static_cast<uint32_t>(xb[h >> 6] >> (h & 63));
    const __m256i b = _mm256_shuffle_epi8(
      _mm256_set1_epi32(static_cast<int>(v)), spread);
    const __m256i set = _mm256_cmpeq_epi8(_mm256_and_si256(b, sel), sel);
    _mm256_storeu_si256(reinterpret_cast<__m256i*>(x + h),
                        _mm256_and_si256(set, one));
  }
}
#endif

// x[h] = bit h of xb (0 or 1), for h < m
void expand_bits(const uint64_t* EHH_RESTRICT xb, int m,
                 unsigned char* EHH_RESTRICT x) {
  int h = 0;
#if defined(EHH_X86_AVX2)
  if (simd_level() >= 2) {
    expand_bits_avx2(xb, m, x, h);
  }
#endif
#if defined(__SSE2__)
  if (simd_level() >= 1) {
    // 16 bits at a time: the low byte of the 16 bits in bytes 0-7, the high
    // byte in bytes 8-15, then byte j tested against bit j % 8
    const __m128i sel = _mm_set_epi8(
      static_cast<char>(0x80), 0x40, 0x20, 0x10, 8, 4, 2, 1,
      static_cast<char>(0x80), 0x40, 0x20, 0x10, 8, 4, 2, 1);
    const __m128i one = _mm_set1_epi8(1);
    for (; h + 16 <= m; h += 16) {
      const unsigned v =
        static_cast<unsigned>(xb[h >> 6] >> (h & 63)) & 0xFFFFu;
      const __m128i b = _mm_unpacklo_epi64(
        _mm_set1_epi8(static_cast<char>(v & 0xFF)),
        _mm_set1_epi8(static_cast<char>(v >> 8)));
      const __m128i set = _mm_cmpeq_epi8(_mm_and_si128(b, sel), sel);
      _mm_storeu_si128(reinterpret_cast<__m128i*>(x + h),
                       _mm_and_si128(set, one));
    }
  }
#endif
  for (; h < m; h++) {
    x[h] = static_cast<unsigned char>((xb[h >> 6] >> (h & 63)) & 1);
  }
}

// The packed matrix (PackedGenotypeMatrix)
struct PackedSource {
  const PackedGenotypeMatrix& g;
  bool phased;
};

class PackedColumns {
 public:
  PackedColumns(const PackedSource& src, const TaskView& t, int M)
    : src_(src), rr_(t.rows), n_ind_(static_cast<int>(t.rows.size())),
      M_(M), xb_((2 * t.rows.size() + 63) / 64), prev_xb_(xb_.size()),
      x_(M), prev_x_(M), mb_((t.rows.size() + 63) / 64) {}

  bool load(size_t c, int al_cnt[3]) {
    const PackedGenotypeMatrix& g = src_.g;
    // a missing genotype of the task (only for the columns with a mask)
    if (g.missing_index != nullptr && g.missing_index[c] >= 0) {
      const uint64_t* m = g.missing +
        static_cast<size_t>(g.missing_index[c]) * ((g.nrow + 63) / 64);
      gather_rows(m, rr_, 1, mb_.data(), mb_.size());
      uint64_t any = 0;
      for (uint64_t w : mb_) any |= w;
      if (any != 0) return false;
    }
    // the two bits of each row of the task, in the order of the task
    gather_rows(g.base + g.words_per_col * c, rr_, 2, xb_.data(), xb_.size());
    if (src_.phased) {
      // the bits are the alleles of the haplotypes 2i and 2i + 1
      int n1 = 0;
      for (uint64_t w : xb_) n1 += popcount64(w);
      al_cnt[0] = M_ - n1;
      al_cnt[1] = n1;
      al_cnt[2] = 0;
    } else {
      // the dosage of row i is the sum of its two bits; the counts of the
      // dosages 2 (both bits) and 1 (one bit)
      const uint64_t lo = 0x5555555555555555ULL;
      int n1 = 0, n2 = 0;
      for (size_t w = 0; w < xb_.size(); w++) {
        const uint64_t a = xb_[w] & lo, b = (xb_[w] >> 1) & lo;
        n2 += popcount64(a & b);
        n1 += popcount64(a ^ b);
        const int i0 = static_cast<int>(32 * w);
        const int end = std::min(n_ind_, i0 + 32);
        for (int i = i0; i < end; i++) {
          const int sh = 2 * (i - i0);
          x_[i] = static_cast<unsigned char>(((a >> sh) & 1) + ((b >> sh) & 1));
        }
      }
      al_cnt[0] = n_ind_ - n1 - n2;
      al_cnt[1] = n1;
      al_cnt[2] = n2;
    }
    return true;
  }

  void update(Pbwt& pb, int r, const int al_cnt[3]) {
    if (!src_.phased) {
      pb.update(r, x_, al_cnt);
    } else if (M_ >= pb.pack_min || pb.use_rare(al_cnt)) {
      // from pack_min haplotypes, the update reads the bits (as the byte
      // input does, once it has packed its bytes)
      pb.update_2_bits(r, xb_.data(), al_cnt);
    } else if (al_cnt[0] == M_ || al_cnt[1] == M_) {
      // (monomorphic: the alleles are not read)
      pb.update(r, x_, al_cnt);
    } else {
      // below, from one byte per haplotype, as the byte input
      expand_bits(xb_.data(), M_, x_.data());
      pb.update(r, x_, al_cnt);
    }
  }

  // as ByteColumns: phased, the bits of the haplotypes are compared (the
  // bits beyond them are 0 in both); unphased, the dosages
  bool same_as_prev() const {
    if (!src_.phased) return same_bytes(x_.data(), prev_x_.data(), M_);
    return std::memcmp(xb_.data(), prev_xb_.data(),
                       xb_.size() * sizeof(uint64_t)) == 0;
  }
  bool complement_of_prev() const {
    if (!src_.phased) return false;
    // every haplotype bit differs: all ones, up to the M_ haplotypes
    const size_t n_full = static_cast<size_t>(M_) / 64;
    for (size_t w = 0; w < n_full; w++) {
      if ((xb_[w] ^ prev_xb_[w]) != ~0ULL) return false;
    }
    const int rest = M_ % 64;
    return rest == 0 ||
      (xb_[n_full] ^ prev_xb_[n_full]) == ((1ULL << rest) - 1);
  }
  void keep_as_prev() {
    if (src_.phased) {
      prev_xb_.swap(xb_);
    } else {
      prev_x_.swap(x_);
    }
  }

 private:
  const PackedSource& src_;
  const RowRuns rr_;
  int n_ind_, M_;
  std::vector<uint64_t> xb_, prev_xb_;     // the bits of the task (2 per
                                           // row), and of the last kept
  std::vector<unsigned char> x_, prev_x_;  // one allele per haplotype
  std::vector<uint64_t> mb_;     // the missing bits of the task
};

// the column reader of each source
template <class Src> struct ColumnsOf;
template <> struct ColumnsOf<ByteSource> { using type = ByteColumns; };
template <> struct ColumnsOf<PackedSource> { using type = PackedColumns; };

/******************************************************************************/
// Single-population scan (iHS, nSL) for one sweep

// Output columns (per direction, offset by 0 for downstream and n_val for
// upstream):
// phased: ihh_derived, ihh_ancestral
// unphased: ihh_2 (hom. derived), ihh_0 (hom. ancestral),
//           ihh_not2 (non hom. derived), ihh_not0 (non hom. ancestral)

// Each scorer computes one statistic at the cores of one chunk of a sweep,
// from the PBWT state after the core (see run_sweep()). Several scorers can
// share one sweep, so that the decoding and the PBWT updates are done once
// for all the statistics of a scan (see run_scan()). A scorer writes only
// into its own outputs.
struct Scorer {
  virtual ~Scorer() = default;
  // score the core at step r (locus s), with pb the PBWT state after step r
  virtual void score(int r, int s, Pbwt& pb) = 0;
};

/******************************************************************************/
// iHH12 (selscan --ihh12; Torres et al. 2018) for one sweep

// A step function of the offset t: value h[j] for t in [t[j], t[j + 1]),
// with t[0] = 0
struct StepFunction {
  std::vector<int> t;
  std::vector<double> h;
};

// trapezoid integral of a step function from offset 0 to offset T
double integrate_steps(const StepFunction& sf, int T, int q,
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

// the first offset in [0, T] at which a step function (known up to offset
// T) is at or below the cutoff, or T_INF if there is none
int first_decay_steps(const StepFunction& sf, double cutoff, int T) {
  for (size_t j = 0; j < sf.t.size() && sf.t[j] <= T; j++) {
    if (sf.h[j] <= cutoff) return sf.t[j];
  }
  return T_INF;
}

// Sizes of the blocks (groups of identical haplotypes) as adjacent edges of
// the sorted order are merged: counts of each size, and a bitset of the
// sizes present, to read the two largest blocks. Merging only creates larger
// blocks, so the largest size never decreases between reads.
struct BlockSizes {
  std::vector<int> cnt;
  std::vector<uint64_t> bits;
  int max_size = 0;

  void init(int M) {
    cnt.assign(M + 1, 0);
    bits.assign(M / 64 + 1, 0);
    max_size = 0;
  }

  // Clear only the sizes still present (at the end of ehh12_steps, at most two
  // blocks remain), avoiding an O(M) memset at every core.
  void clear() {
    if (max_size <= 0) return;
    int last_w = max_size >> 6;
    uint64_t* EHH_RESTRICT bp = bits.data();
    int* EHH_RESTRICT cp = cnt.data();
    for (int k = 0; k <= last_w; k++) {
      uint64_t w = bp[k];
      if (!w) continue;
      bp[k] = 0;
      while (w) {
        int s = (k << 6) + ctz64(w);
        w &= w - 1;
        cp[s] = 0;
      }
    }
    max_size = 0;
  }

  inline void add(int s) {
    cnt[s]++;
    bits[s >> 6] |= static_cast<uint64_t>(1) << (s & 63);
    if (s > max_size) max_size = s;
  }

  inline void remove(int s) {
    int c = --cnt[s];
    bits[s >> 6] &= ~(static_cast<uint64_t>(c == 0) << (s & 63));
  }

  // the largest size present that is <= s (0 if none)
  inline int largest_at_most(int s) const {
    if (s <= 0) return 0;
    int k = s >> 6;
    int r = s & 63;
    uint64_t w = bits[k];
    if (r < 63) w &= (static_cast<uint64_t>(1) << (r + 1)) - 1;
    while (true) {
      if (w) return (k << 6) + 63 - clz64(w);
      if (k == 0) return 0;
      w = bits[--k];
    }
  }

  // the largest and second largest block sizes
  inline void top2(int& first, int& second) const {
    first = largest_at_most(max_size);
    if (first == 0) {
      second = 0;
      return;
    }
    second = (cnt[first] >= 2) ? first : largest_at_most(first - 1);
  }
};

// EHH12 from the number of matching pairs and the two largest blocks:
// C(a + b, 2) - C(a, 2) - C(b, 2) = a * b (all exact integers below 2^53).
inline double ehh12_value(int64_t P, int first, int second, double Z) {
  if (Z <= 0) return 0.0;
  return static_cast<double>(P + static_cast<int64_t>(first) * second) / Z;
}

struct Ehh12Work {
  BlockSizes bs;
  std::vector<int> ek;     // kept edge positions (ek[0]=0, ek[1..n], ek[n+1]=M), padded for SIMD
  std::vector<int> el;     // kept edge match lengths (el[1..n]), padded for SIMD
  IndexScratch idx;        // kept edge indices and lo/hi endpoints (16-bit when n <= 65534)
  std::vector<int> lcount; // counting-sort buckets (index = length + 1)
  std::vector<std::pair<int, double>> rev;
  int simd = simd_level(); // vector level (see simd_level())

  explicit Ehh12Work(int M) : ek(M + 16), el(M + 16), idx(M) {
    bs.init(M);
  }
};

template <typename Idx>
inline void merge_ehh12_edges(int n, int M, int T0, int64_t P, double Z,
                              const int* EHH_RESTRICT ek,
                              const int* EHH_RESTRICT el,
                              Idx* EHH_RESTRICT sorted,
                              const Idx* EHH_RESTRICT iota,
                              Idx* EHH_RESTRICT lo, Idx* EHH_RESTRICT hi,
                              Ehh12Work& wk) {
  BlockSizes& bs = wk.bs;
  const size_t nbytes = static_cast<size_t>(n + 1) * sizeof(Idx);
  std::memcpy(lo, iota, nbytes);
  std::memcpy(hi, iota, nbytes);

  int first, second;
  if (static_cast<int64_t>(T0) <= 8 * static_cast<int64_t>(M) + 64) {
    // Counting sort of lengths in -1..T0-1 (shifted by +1 so -1 lands in
    // bucket 0 and is ignored without a branch).
    const size_t need = static_cast<size_t>(T0) + 2;
    if (wk.lcount.size() < need) {
      wk.lcount.resize(std::max(need, 2 * wk.lcount.size()));
    }
    int* EHH_RESTRICT lc = wk.lcount.data();
    std::memset(lc, 0, static_cast<size_t>(T0 + 1) * sizeof(int));
    for (int i = 1; i <= n; i++) {
      lc[el[i] + 1]++;
    }
    int pos = 0;
    for (int l = T0; l >= 1; l--) {
      int c = lc[l];
      lc[l] = pos;
      pos += c;
    }
    lc[0] = pos; // sentinel bucket for len == -1 (el[i] + 1 == 0)
    for (int i = 1; i <= n; i++) {
      sorted[lc[el[i] + 1]++] = static_cast<Idx>(i);
    }
    // Emit EHH12 at each length that has at least one edge, plus the final
    // value at offset 0 (after all edges with len >= 0 are merged).
    int* EHH_RESTRICT bcnt = bs.cnt.data();
    uint64_t* EHH_RESTRICT bbits = bs.bits.data();
    int max_sz = bs.max_size;
    int start_l = 0;
    for (int l = T0; l >= 1; l--) {
      int end_l = lc[l];
      if (end_l == start_l) continue;
      bs.max_size = max_sz;
      bs.top2(first, second);
      // l here is length + 1, i.e. next_len + 1
      wk.rev.emplace_back(l, ehh12_value(P, first, second, Z));
      for (int j = start_l; j < end_l; j++) {
        const int i = sorted[j];
        const int L = lo[i - 1];
        const int R = hi[i];
        const int km = ek[i];
        const int a = km - ek[L];
        const int b = ek[R + 1] - km;
        const int ca = --bcnt[a];
        bbits[a >> 6] &= ~(static_cast<uint64_t>(ca == 0) << (a & 63));
        const int cb = --bcnt[b];
        bbits[b >> 6] &= ~(static_cast<uint64_t>(cb == 0) << (b & 63));
        const int ab = a + b;
        bcnt[ab]++;
        bbits[ab >> 6] |= static_cast<uint64_t>(1) << (ab & 63);
        if (ab > max_sz) max_sz = ab;
        P += static_cast<int64_t>(a) * b;
        hi[L] = static_cast<Idx>(R);
        lo[R] = static_cast<Idx>(L);
      }
      start_l = end_l;
    }
    bs.max_size = max_sz;
    bs.top2(first, second);
    wk.rev.emplace_back(0, ehh12_value(P, first, second, Z));
  } else {
    int n_order = 0;
    for (int i = 1; i <= n; i++) {
      sorted[n_order] = static_cast<Idx>(i);
      n_order += (el[i] >= 0);
    }
    std::sort(sorted, sorted + n_order,
              [el](Idx a, Idx b) { return el[a] > el[b]; });
    int e = 0;
    while (true) {
      int next_len = (e < n_order) ? el[sorted[e]] : -1;
      bs.top2(first, second);
      wk.rev.emplace_back(next_len + 1, ehh12_value(P, first, second, Z));
      if (e >= n_order) break;
      int Llen = el[sorted[e]];
      while (e < n_order && el[sorted[e]] == Llen) {
        const int i = sorted[e++];
        const int L = lo[i - 1];
        const int R = hi[i];
        const int km = ek[i];
        const int a = km - ek[L];
        const int b = ek[R + 1] - km;
        bs.remove(a);
        bs.remove(b);
        bs.add(a + b);
        P += static_cast<int64_t>(a) * b;
        hi[L] = static_cast<Idx>(R);
        lo[R] = static_cast<Idx>(L);
      }
    }
  }
}

// EHH12 as a step function of the offset, up to offset T, from the match
// lengths of adjacent haplotypes in the sorted order at the core (step q):
// len(i) = q - d[i], between i - 1 and i (-1 if they differ at the core,
// where d[i] = q + 1)
void ehh12_steps(const int* EHH_RESTRICT d, int q, int M, int T,
                 StepFunction& sf, Ehh12Work& wk) {
  const double Z = static_cast<double>(M) * (M - 1.0) / 2.0;
  const int T0 = std::max(T, 0);
  // SIMD selection of edges with len = q - d[i] < T0
  // (equivalently d[i] >= q - T0 + 1).
  const int d_min = q - T0 + 1;
  int* EHH_RESTRICT ek = wk.ek.data();
  int* EHH_RESTRICT el = wk.el.data();
  const int n =
    (M > 0) ? select_edges(d, M, q, d_min, ek, el, wk.simd) : 0;

  BlockSizes& bs = wk.bs;
  bs.clear();
  int64_t two_P = 0;
  if (M > 0) {
    for (int r = 0; r <= n; r++) {
      int sz = ek[r + 1] - ek[r];
      bs.add(sz);
      two_P += static_cast<int64_t>(sz) * (sz - 1);
    }
  }
  int64_t P = two_P >> 1;

  wk.rev.clear();
  if (n <= wk.idx.lim16) {
    merge_ehh12_edges(n, M, T0, P, Z, ek, el, wk.idx.sorted16.data(),
                      wk.idx.iota16.data(), wk.idx.lo16.data(),
                      wk.idx.hi16.data(), wk);
  } else {
    merge_ehh12_edges(n, M, T0, P, Z, ek, el, wk.idx.sorted32.data(),
                      wk.idx.iota32.data(), wk.idx.lo32.data(),
                      wk.idx.hi32.data(), wk);
  }
  // reverse into ascending offsets (the first entry starts at offset 0)
  sf.t.clear();
  sf.h.clear();
  for (auto it = wk.rev.rbegin(); it != wk.rev.rend(); ++it) {
    if (!sf.t.empty() && it->first == sf.t.back()) {
      sf.h.back() = it->second;
    } else {
      sf.t.push_back(it->first);
      sf.h.push_back(it->second);
    }
  }
}


class Ihh12Scorer;

// Select kept edges of one block up to cb, advancing cb via DecayCap::next
// whenever check_cutoff rejects EHH(cb) > cutoff.
inline int select_block_to_cutoff(const int* EHH_RESTRICT d_blk, int mb, int q,
                                  int& cb, int t_cap_s, double cutoff,
                                  const PairCurve& cvb, BlockCurveWork& wkb) {
  while (true) {
    const bool check = (cb < t_cap_s && cutoff < 1.0);
    if (mb <= 1 || cb <= 0) {
      if (check && cvb.H(cvb.P0) > cutoff) {
        cb = DecayCap::next(cb, t_cap_s);
        continue;
      }
      wkb.ek[0] = 0;
      wkb.ek[1] = mb;
      return 0;
    }
    // the kept edges (offset t = q + 1 - d[k] <= cb), with the vector
    // paths of build_block_curve()
    const int q1 = q + 1;
    const int d_min = q1 - cb;
    int* EHH_RESTRICT ek = wkb.ek.data();
    int* EHH_RESTRICT et = wkb.et.data();
    const int n = select_edges(d_blk, mb, q1, d_min, ek, et, wkb.simd);
    if (check) {
      const int64_t two_P = sum_run_two_P(ek, n, mb, wkb.simd);
      if (cvb.H(static_cast<double>(two_P >> 1)) > cutoff) {
        cb = DecayCap::next(cb, t_cap_s);
        continue;
      }
    }
    return n;
  }
}

// The curves of the allele blocks at the current core, shared by the
// single-population scorers of a sweep (iHS and nSL, possibly several
// times with different parameters). The curve of block b holds the events
// of its edges up to offset cap[b], whatever the statistic: the blocks and
// their divergences are those of the PBWT after the core, the same for all
// scorers (only the cutoff of the early check in build_block_curve() and
// the alt rule of H() depend on the statistic, and are applied by each
// scorer). A scorer asks for the events up to its own cap: if the curve
// already has them, it is not built again, and the scorer reads only the
// events up to its cap (PairCurve::first_decay() and first_distinct() with
// a limit; the integrals never go beyond it), so that its results are
// those of its own curves.
// The cache also holds the EHH12 step function of the core (sf, exact up
// to offset sf_cap), shared by the iHH12 scorers. When iHH12 shares the
// sweep with iHS or nSL, build_phased_with_ehh12() builds the curves of
// blocks 0 and 1 and the step function together, in one descending pass
// over the merged edges (the curves are those of build_block_curve(), the
// step function that of ehh12_steps()); otherwise each is built on its own.
struct CurveCache {
  int M_hap = 0;
  int q = -1;                // the core of the curves
  int parity = 0;            // block complement parity at q
  int cap[3] = {-1, -1, -1}; // events up to cap[b] (-1: not built)
  int sf_cap = -1;           // sf exact up to offset sf_cap (-1: not built)
  PairCurve cv[3];
  StepFunction sf;
  BlockCurveWork wk;
  std::unique_ptr<BlockCurveWork> wk1;
  std::unique_ptr<Ehh12Work> wk12;
  std::vector<Ihh12Scorer*> ihh12_users;

  explicit CurveCache(int M) : M_hap(M), wk(M) {
    for (int b = 0; b < 3; b++) {
      cv[b].tc.reserve(M);
      cv[b].wc.reserve(M);
    }
  }

  // called by each iHH12 scorer of the cache (the workspace of block 1,
  // used only by the joint sweep, is allocated by its first call)
  void enable_ehh12() {
    if (!wk12) wk12.reset(new Ehh12Work(M_hap));
  }

  // At a new core: if every locus since the core of the curves split the
  // haplotypes as the core does (pb.inv_since, see run_sweep()), the
  // curves of the previous core are those of this one, shifted by the
  // distance between the cores (and with blocks 0 and 1 swapped if the
  // alleles were complemented an odd number of times); so is the EHH12
  // step function, which does not depend on the allele codes. Otherwise
  // the curves of the previous core are forgotten.
  void at_core(int q_now, int inv_since, int inv_parity) {
    if (q_now == q) return;
    if (q >= inv_since) {
      const int delta = q_now - q;
      if (inv_parity != parity) {
        std::swap(cv[0], cv[1]);
        std::swap(cap[0], cap[1]);
      }
      for (int b = 0; b < 3; b++) {
        if (cap[b] >= 0) {
          for (int& tv : cv[b].tc) tv += delta;
          cap[b] += delta;
        }
      }
      if (sf_cap >= 0) {
        // the first step starts at offset 0 and stays there
        for (size_t j = 1; j < sf.t.size(); j++) sf.t[j] += delta;
        sf_cap += delta;
      }
      q = q_now;
      parity = inv_parity;
      return;
    }
    q = q_now;
    parity = inv_parity;
    cap[0] = cap[1] = cap[2] = -1;
    sf_cap = -1;
  }

  int max_ihh12_first_cap(int q_now) const;

  // Build cv[0], cv[1], and EHH12 StepFunction sf together in a single
  // descending offset sweep from the PBWT divergences of blocks 0 and 1.
  bool build_phased_with_ehh12(const int* EHH_RESTRICT d_all, int m0, int m1,
                               int q_now, int c0_init, int c1_init, int c_12,
                               int t_cap_s, double cutoff, bool alt) {
    if (!wk12 || c_12 < 0) return false;
    if (!wk1) wk1.reset(new BlockCurveWork(M_hap));
    // the joint sweep orders and merges the edges with the 32-bit arrays
    wk.idx.ensure32(M_hap);
    wk1->idx.ensure32(M_hap);
    const int M = m0 + m1;
    if (static_cast<int64_t>(c_12) > 8 * static_cast<int64_t>(M) + 64) {
      return false;
    }
    cv[0].P0 = n_pairs(m0);
    cv[0].m = m0;
    cv[0].alt = alt;
    cv[1].P0 = n_pairs(m1);
    cv[1].m = m1;
    cv[1].alt = alt;

    int c0 = std::max(c0_init, c_12);
    int c1 = std::max(c1_init, c_12);
    const int n0 = select_block_to_cutoff(d_all, m0, q_now, c0, t_cap_s,
                                          cutoff, cv[0], wk);
    const int n1 = select_block_to_cutoff(d_all + m0, m1, q_now, c1, t_cap_s,
                                          cutoff, cv[1], *wk1);
    // (caps far above the number of kept edges: build_block_curve() uses
    // its monotone stack instead, see BlockCurveWork)
    auto too_sparse = [](int nb, int cb) {
      return nb > 0 &&
             static_cast<int64_t>(cb) > 16 * static_cast<int64_t>(nb) + 256;
    };
    if (too_sparse(n0, c0) || too_sparse(n1, c1)) {
      return false;
    }

    auto prep_block = [](int nb, int cb, BlockCurveWork& wkb, PairCurve& cvb,
                         int& ev_out) {
      cvb.tc.clear();
      cvb.wc.clear();
      if (nb == 0) {
        wkb.idx.lo32[0] = 0;
        wkb.idx.hi32[0] = 0;
        ev_out = 0;
        return;
      }
      const size_t need = static_cast<size_t>(cb) + 2;
      if (wkb.cnt.size() < need) {
        size_t sz = std::max(need, 2 * wkb.cnt.size());
        wkb.cnt.resize(sz);
      }
      int* EHH_RESTRICT cnt = wkb.cnt.data();
      const int* EHH_RESTRICT et = wkb.et.data();
      std::memset(cnt + 1, 0, static_cast<size_t>(cb) * sizeof(int));
      for (int i = 1; i <= nb; i++) cnt[et[i]]++;
      int total = 0, n_ev = 0;
      for (int t = cb; t >= 1; t--) {
        int ct = cnt[t];
        cnt[t] = total;
        total += ct;
        n_ev += (ct != 0);
      }
      int* EHH_RESTRICT ord = wkb.idx.sorted32.data();
      for (int i = 1; i <= nb; i++) ord[cnt[et[i]]++] = i;
      const size_t nbytes = static_cast<size_t>(nb + 1) * sizeof(int);
      std::memcpy(wkb.idx.lo32.data(), wkb.idx.iota32.data(), nbytes);
      std::memcpy(wkb.idx.hi32.data(), wkb.idx.iota32.data(), nbytes);
      cvb.tc.resize(n_ev);
      cvb.wc.resize(n_ev);
      ev_out = n_ev;
    };

    int ev0 = 0, ev1 = 0;
    prep_block(n0, c0, wk, cv[0], ev0);
    prep_block(n1, c1, *wk1, cv[1], ev1);

    const int* EHH_RESTRICT ek0 = wk.ek.data();
    const int* EHH_RESTRICT cnt0 = wk.cnt.data();
    const int* EHH_RESTRICT ord0 = wk.idx.sorted32.data();
    int* EHH_RESTRICT lo0 = wk.idx.lo32.data();
    int* EHH_RESTRICT hi0 = wk.idx.hi32.data();
    int* EHH_RESTRICT tc0 = cv[0].tc.data();
    double* EHH_RESTRICT wc0 = cv[0].wc.data();

    const int* EHH_RESTRICT ek1 = wk1->ek.data();
    const int* EHH_RESTRICT cnt1 = wk1->cnt.data();
    const int* EHH_RESTRICT ord1 = wk1->idx.sorted32.data();
    int* EHH_RESTRICT lo1 = wk1->idx.lo32.data();
    int* EHH_RESTRICT hi1 = wk1->idx.hi32.data();
    int* EHH_RESTRICT tc1 = cv[1].tc.data();
    double* EHH_RESTRICT wc1 = cv[1].wc.data();

    int start0 = 0, start1 = 0;
    // Merge offsets strictly above c_12 without touching BlockSizes.
    if (n0 > 0 && c0 > c_12) {
      for (int t = c0; t > c_12; t--) {
        int end0 = cnt0[t];
        if (end0 == start0) continue;
        int64_t acc = 0;
        for (int j = start0; j < end0; j++) {
          const int i = ord0[j];
          const int L = lo0[i - 1], R = hi0[i], km = ek0[i];
          acc += static_cast<int64_t>(km - ek0[L]) * (ek0[R + 1] - km);
          hi0[L] = R;
          lo0[R] = L;
        }
        --ev0;
        tc0[ev0] = t;
        wc0[ev0] = static_cast<double>(acc);
        start0 = end0;
      }
    }
    if (n1 > 0 && c1 > c_12) {
      for (int t = c1; t > c_12; t--) {
        int end1 = cnt1[t];
        if (end1 == start1) continue;
        int64_t acc = 0;
        for (int j = start1; j < end1; j++) {
          const int i = ord1[j];
          const int L = lo1[i - 1], R = hi1[i], km = ek1[i];
          acc += static_cast<int64_t>(km - ek1[L]) * (ek1[R + 1] - km);
          hi1[L] = R;
          lo1[R] = L;
        }
        --ev1;
        tc1[ev1] = t;
        wc1[ev1] = static_cast<double>(acc);
        start1 = end1;
      }
    }

    // Initialize BlockSizes and the total pairs P from the active runs at
    // offset c_12.
    BlockSizes& bs = wk12->bs;
    bs.clear();
    int64_t two_P = 0;
    for (int r = 0; r <= n0;) {
      int R = hi0[r];
      int sz = ek0[R + 1] - ek0[r];
      bs.add(sz);
      two_P += static_cast<int64_t>(sz) * (sz - 1);
      r = R + 1;
    }
    for (int r = 0; r <= n1;) {
      int R = hi1[r];
      int sz = ek1[R + 1] - ek1[r];
      bs.add(sz);
      two_P += static_cast<int64_t>(sz) * (sz - 1);
      r = R + 1;
    }
    int64_t P = two_P >> 1;

    // Joint sweep t = c_12 down to 1: build cv[0], cv[1], and EHH12 together.
    const double Z = static_cast<double>(M) * (M - 1.0) / 2.0;
    wk12->rev.clear();
    int* EHH_RESTRICT bcnt = bs.cnt.data();
    uint64_t* EHH_RESTRICT bbits = bs.bits.data();
    int max_sz = bs.max_size;
    int first, second;

    for (int t = c_12; t >= 1; t--) {
      const int end0 = (n0 > 0 && t <= c0) ? cnt0[t] : start0;
      const int end1 = (n1 > 0 && t <= c1) ? cnt1[t] : start1;
      if (end0 == start0 && end1 == start1) continue;
      bs.max_size = max_sz;
      bs.top2(first, second);
      wk12->rev.emplace_back(t, ehh12_value(P, first, second, Z));
      if (end0 > start0) {
        int64_t acc = 0;
        for (int j = start0; j < end0; j++) {
          const int i = ord0[j];
          const int L = lo0[i - 1], R = hi0[i], km = ek0[i];
          const int a = km - ek0[L], b = ek0[R + 1] - km;
          const int ca = --bcnt[a];
          bbits[a >> 6] &= ~(static_cast<uint64_t>(ca == 0) << (a & 63));
          const int cb = --bcnt[b];
          bbits[b >> 6] &= ~(static_cast<uint64_t>(cb == 0) << (b & 63));
          const int ab = a + b;
          bcnt[ab]++;
          bbits[ab >> 6] |= static_cast<uint64_t>(1) << (ab & 63);
          if (ab > max_sz) max_sz = ab;
          const int64_t w = static_cast<int64_t>(a) * b;
          acc += w;
          P += w;
          hi0[L] = R;
          lo0[R] = L;
        }
        --ev0;
        tc0[ev0] = t;
        wc0[ev0] = static_cast<double>(acc);
        start0 = end0;
      }
      if (end1 > start1) {
        int64_t acc = 0;
        for (int j = start1; j < end1; j++) {
          const int i = ord1[j];
          const int L = lo1[i - 1], R = hi1[i], km = ek1[i];
          const int a = km - ek1[L], b = ek1[R + 1] - km;
          const int ca = --bcnt[a];
          bbits[a >> 6] &= ~(static_cast<uint64_t>(ca == 0) << (a & 63));
          const int cb = --bcnt[b];
          bbits[b >> 6] &= ~(static_cast<uint64_t>(cb == 0) << (b & 63));
          const int ab = a + b;
          bcnt[ab]++;
          bbits[ab >> 6] |= static_cast<uint64_t>(1) << (ab & 63);
          if (ab > max_sz) max_sz = ab;
          const int64_t w = static_cast<int64_t>(a) * b;
          acc += w;
          P += w;
          hi1[L] = R;
          lo1[R] = L;
        }
        --ev1;
        tc1[ev1] = t;
        wc1[ev1] = static_cast<double>(acc);
        start1 = end1;
      }
    }
    bs.max_size = max_sz;
    bs.top2(first, second);
    wk12->rev.emplace_back(0, ehh12_value(P, first, second, Z));

    sf.t.clear();
    sf.h.clear();
    for (auto it = wk12->rev.rbegin(); it != wk12->rev.rend(); ++it) {
      if (!sf.t.empty() && it->first == sf.t.back()) {
        sf.h.back() = it->second;
      } else {
        sf.t.push_back(it->first);
        sf.h.push_back(it->second);
      }
    }
    cap[0] = c0;
    cap[1] = c1;
    sf_cap = c_12;
    return true;
  }

  // (called after at_core(q_now))
  void ensure_ehh12(const int* d_all, int q_now, int M, int need) {
    if (sf_cap >= need) return;
    enable_ehh12();
    ehh12_steps(d_all, q_now, M, need, sf, *wk12);
    sf_cap = need;
  }
};

class SingleScorer final : public Scorer {
 public:
  // cache: shared with the other single-population scorers of the sweep,
  // or null for a cache of its own
  SingleScorer(const TaskView& task, const ScanParams& p, ScanOutput o,
               const SweepGeometry& g, bool forward,
               CurveCache* cache = nullptr)
    : p(p), o(o), g(g), n(static_cast<int>(task.cols.size())),
      M(p.phased ? 2 * static_cast<int>(task.rows.size())
                 : static_cast<int>(task.rows.size())),
      n_val(p.phased ? 2 : 4), dir(forward ? 0 : 1), // forward = downstream
      own(cache ? nullptr : new CurveCache(M)),
      cache(cache ? cache : own.get()) {
    cc.tc.reserve(M);
    cc.wc.reserve(M);
  }
  void score(int r, int s, Pbwt& pb) override {

    int q = r;
    // counts of each allele at the core (the sizes of the blocks)
    const int* m = pb.cnt;
    // a core must be polymorphic, i.e. carry both alleles (unphased: allele
    // 1 is absent if all individuals are homozygous 0, allele 0 if all are
    // homozygous 2); other cores are skipped, with status ST_NOT_CORE, as in
    // XpScorer. (An all-heterozygous unphased core carries both alleles:
    // it has too many hets if maf > 0, below, and too few homozygotes
    // otherwise.)
    if (m[0] == M || m[p.phased ? 1 : 2] == M) return;
    int* status = o.status + dir * n;

    if (!p.phased) {
      // too many heterozygotes: decided from the counts alone, before the
      // curves are built
      double freq_het = m[1] / static_cast<double>(M);
      if (freq_het > 1 - p.maf) {
        status[s] = ST_HETS;
        return;
      }
    }
    // too few haplotypes (phased) or homozygous individuals (unphased)
    // carrying the derived or the ancestral allele for their EHH to be
    // defined: fewer than 2, or 1 with alt (see ST_TOO_FEW in ehh_core.h)
    if (m[p.phased ? 1 : 2] < (p.alt ? 1 : 2) || m[0] < (p.alt ? 1 : 2)) {
      status[s] = ST_TOO_FEW;
      return;
    }

    // the largest offset that can be needed
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    int b_der = p.phased ? 1 : 2;
    int b_anc = 0;
    double cutoff = p.cutoff;

    // EHH curve within each allele: the haplotypes carrying allele b form
    // a block of the sorted order, and the edges between blocks have
    // len = -1, so that each block is a separate sorted list. Phased data:
    // the curve of each allele is integrated up to its own decay (or less),
    // so that each block first gets the events up to the guess of its own
    // decay (see BlockDecayCap). Unphased data: the curves of the blocks are
    // also merged and integrated up to the later decay (T_star), so that
    // blocks 0 and 2 first get the events up to the larger guess, and every
    // block finally has the events up to min(T_star, t_cap).
    int start[3] = {0, m[0], m[0] + m[1]};
    // the curves of the blocks, possibly shared with other scorers (see
    // CurveCache); this scorer reads the events up to cap[b]
    cache->at_core(q, pb.inv_since, pb.inv_parity);
    PairCurve* cv = cache->cv;
    for (int b = 0; b < 3; b++) cv[b].alt = p.alt;
    int cap[3] = {-1, -1, -1}; // -1: block not built yet
    auto build = [&](int b, int c, bool check_cut) -> bool {
      const bool check = check_cut && c < t_cap && cutoff < 1.0;
      if (cache->cap[b] >= c) {
        // the curve has the events up to c: only the early check of
        // build_block_curve() (EHH at c above the cutoff; with m[b] <= 1 or
        // c <= 0, P_at(c) is P0, as there)
        if (check && cv[b].H(cv[b].P_at(c)) > cutoff) return false;
        cap[b] = c;
        return true;
      }
      cv[b].P0 = n_pairs(m[b]);
      cv[b].m = m[b];
      bool built = build_block_curve(pb.d.data() + start[b], m[b], q, c,
                                     cutoff, check, cv[b], cache->wk);
      cache->cap[b] = built ? c : -1;
      if (built) cap[b] = c;
      return built;
    };
    auto build_to_decay = [&](int b, int c0) -> int {
      // the curve of another scorer may already show the decay: the first
      // offset at which EHH falls to the cutoff is the same whatever the
      // cap with which it is found (within t_cap), so no curve is built
      const int c_have = std::min(cache->cap[b], t_cap);
      if (c_have >= 0) {
        int T = cv[b].first_decay(cutoff, 1.0, c_have);
        if (T != T_INF || c_have >= t_cap) {
          cap[b] = c_have;
          return T;
        }
      }
      int c = c0;
      while (!build(b, c, true)) {
        c = DecayCap::next(c, t_cap);
      }
      int T = cv[b].first_decay(cutoff, 1.0, cap[b]);
      while (T == T_INF && cap[b] < t_cap) {
        c = DecayCap::next(cap[b], t_cap);
        while (!build(b, c, true)) {
          c = DecayCap::next(c, t_cap);
        }
        T = cv[b].first_decay(cutoff, 1.0, cap[b]);
      }
      return T;
    };
    const int bin_anc = BlockDecayCap::bin_of(m[b_anc], M);
    const int bin_der = BlockDecayCap::bin_of(m[b_der], M);
    int c_anc0 = dcap.first(bin_anc, t_cap);
    int c_der0 = dcap.first(bin_der, t_cap);
    if (!p.phased) {
      int c = std::max(c_anc0, c_der0);
      c_anc0 = c;
      c_der0 = c;
    }
    if (p.phased && !cache->ihh12_users.empty() &&
        cache->cap[0] < 0 && cache->cap[1] < 0 && cache->sf_cap < 0) {
      int c_12 = cache->max_ihh12_first_cap(q);
      cache->build_phased_with_ehh12(pb.d.data(), m[0], m[1], q, c_anc0,
                                     c_der0, c_12, t_cap, cutoff, p.alt);
    }
    // EHH starts at 1 at the core (as in selscan)
    int T_a = build_to_decay(b_anc, c_anc0);
    int T_d = build_to_decay(b_der, c_der0);
    dcap.update(bin_der, T_d);
    dcap.update(bin_anc, T_a);
    int T_star = std::max(T_d, T_a);
    if (!p.phased && p.stat == 1 && T_star != T_INF) {
      // unphased nSL has no cutoff: the complementary curves are integrated
      // until their own EHH is 0, i.e. until all individuals are distinct
      // (the heterozygotes too), or up to the maximum extension, as in
      // selscan v3 (v2.0 stopped them with the homozygous curves)
      int T_h = build_to_decay(1, std::min(T_star, t_cap));
      T_star = std::max(T_star, T_h);
    }
    if (p.alt) {
      // with alt, EHH never falls below 1 / m, and selscan v3.1.0 also stops
      // the extension once all haplotypes (unphased: all individuals,
      // heterozygotes included) are distinct. The alleles (genotypes) are
      // distinct at the core, so that is the latest offset at which the
      // members of each block are all distinct; it matters only if earlier
      // than T_star
      int lim = std::min(T_star, t_cap);
      int T_u = 0;
      for (int b = 0; b < (p.phased ? 2 : 3); b++) {
        if (m[b] < 2) continue;
        if (cap[b] < lim) build(b, lim, false);
        int z = cv[b].first_distinct(cap[b]);
        if (z == T_INF) {
          T_u = T_INF;
          break;
        }
        T_u = std::max(T_u, z);
      }
      T_star = std::min(T_star, std::max(T_u, 1));
    }
    if (!p.phased) {
      // min(T_star, t_cap) is T_fin, below
      int need = std::min(T_star, t_cap);
      if (cap[b_anc] < need) build(b_anc, need, false);
      if (cap[b_der] < need) build(b_der, need, false);
      if (cap[1] < need) build(1, need, false);
    }

    double* out = o.out;
    int base_col = dir * n_val;

    int T_end = std::min(T_star, T_m);
    int T_fin = std::min(T_end, q);
    int G = g.first_gap(q);
    if (G <= T_fin) {
      status[s] = ST_GAP;
      return;
    }
    if (T_end > q && !p.trunc_ok) {
      status[s] = ST_EDGE;
      return;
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

 private:
  const ScanParams p;
  const ScanOutput o;
  const SweepGeometry& g;
  const int n, M, n_val, dir;
  std::unique_ptr<CurveCache> own; // the cache, if not shared
  CurveCache* cache;
  BlockDecayCap dcap; // guesses of the decay, by allele count
  PairCurve cc;
};

/******************************************************************************/
// Cross-population scan (XP-EHH, XP-nSL) for one sweep

// Output columns (per direction): ihh_pop1, ihh_pop2

// The three curves of a cross-population core (pooled, population 0,
// population 1), shared by the XP scorers of a sweep (XP-EHH and XP-nSL),
// as CurveCache for the single-population scorers: they hold the events up
// to cap, whatever the statistic, and each scorer reads them up to its own
// cap.
struct XpCurveCache {
  int q = -1;   // the core of the curves
  int cap = -1; // events up to cap (-1: not built)
  PairCurve cvs[3];
  XpCurveWork wk;

  explicit XpCurveCache(int M) : wk(M) {
    for (int c = 0; c < 3; c++) {
      cvs[c].tc.reserve(M);
      cvs[c].wc.reserve(M);
    }
  }
  void at_core(int q_now, int inv_since) {
    if (q_now == q) return;
    if (q >= inv_since && cap >= 0) {
      const int delta = q_now - q;
      for (int c = 0; c < 3; c++) {
        for (int& tv : cvs[c].tc) tv += delta;
      }
      cap += delta;
      q = q_now;
      return;
    }
    q = q_now;
    cap = -1;
  }
};

class XpScorer final : public Scorer {
 public:
  // cache: shared with the other XP scorers of the sweep, or null for a
  // cache of its own
  XpScorer(const TaskView& task, const ScanParams& p, ScanOutput o,
           const SweepGeometry& g, bool forward,
           XpCurveCache* cache = nullptr)
    : p(p), o(o), g(g), n(static_cast<int>(task.cols.size())),
      M(p.phased ? 2 * static_cast<int>(task.rows.size())
                 : static_cast<int>(task.rows.size())),
      n_val(2), dir(forward ? 0 : 1), hap_pop(M),
      own(cache ? nullptr : new XpCurveCache(M)),
      cache(cache ? cache : own.get()) {
    int n_ind = static_cast<int>(task.rows.size());
    for (int i = 0; i < n_ind; i++) {
      if (p.phased) {
        hap_pop[2 * i] = task.pop[i];
        hap_pop[2 * i + 1] = task.pop[i];
      } else {
        hap_pop[i] = task.pop[i];
      }
    }
    for (int h = 0; h < M; h++) m_pop[hap_pop[h]]++;
    // Check whether all population-0 haplotypes precede all population-1
    // haplotypes (always true in tidygensel): then hpop[h] is just (h >= m0).
    for (int h = 0; h < m_pop[0]; h++) {
      if (hap_pop[h] != 0) {
        pop_split = false;
        break;
      }
    }
    // a population with fewer than 2 haplotypes (1 with alt), i.e. unphased
    // data from a single individual: its EHH is not defined, and every core
    // gets ST_TOO_FEW (see ehh_core.h)
    too_few = m_pop[0] < (p.alt ? 1 : 2) || m_pop[1] < (p.alt ? 1 : 2);
  }

  void score(int r, int s, Pbwt& pb) override {
    {
      // a core must segregate in the pooled sample: for unphased data, loci
      // where all individuals share the same genotype (e.g. all
      // heterozygous) are not cores, although both alleles are present
      const int* n_al = pb.cnt;
      if (n_al[0] == M || n_al[1] == M || n_al[2] == M) return;
    }
    if (too_few) {
      o.status[dir * n + s] = ST_TOO_FEW;
      return;
    }

    int q = r;
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    // the curves, possibly shared with another XP scorer (see
    // XpCurveCache), read up to the cap of this scorer
    cache->at_core(q, pb.inv_since);
    PairCurve* cvs = cache->cvs;
    PairCurve& cv_pool = cvs[0];
    PairCurve* cv_pop = cvs + 1;
    const int m_c[3] = {M, m_pop[0], m_pop[1]};
    for (int c = 0; c < 3; c++) {
      cvs[c].alt = p.alt;
      cvs[c].m = m_c[c];
    }
    // the decay of the pooled EHH may already be in the shared curves (it
    // is the same whatever the cap with which it is found, within t_cap)
    int T_pool = T_INF;
    bool found = false;
    const int c_have = std::min(cache->cap, t_cap);
    if (c_have >= 0) {
      T_pool = cv_pool.first_decay(p.cutoff, cv_pool.at(0), c_have);
      found = (T_pool != T_INF || c_have >= t_cap);
    }
    // Build the kept edges up to the decay cap and the three curves (the retry
    // loop is kept for safety; dcap.first(..., true) is a proven bound).
    if (!found) {
      for (int cap = dcap.first(q, t_cap, true);;
           cap = DecayCap::next(cap, t_cap)) {
        if (cap > cache->cap) {
          cache->wk.build_from_pbwt(pb.a.data(), pb.d.data(), hap_pop.data(),
                                    pop_split, m_pop[0], pb.cnt, M, m_pop[1],
                                    q, cap);
          build_xp_curves(cache->wk, cap, cvs);
          cache->cap = cap;
        }
        T_pool = cv_pool.first_decay(p.cutoff, cv_pool.at(0), cap);
        if (cap >= t_cap || T_pool != T_INF) break;
      }
    }
    dcap.update(q, T_pool);

    int* status = o.status + dir * n;
    int base_col = dir * n_val;
    double* out = o.out;

    int T_end = std::min(T_pool, T_m);
    int T_fin = std::min(T_end, q);
    int G = g.first_gap(q);
    if (G <= T_fin) {
      status[s] = ST_GAP;
      return;
    }
    if (T_end > q && !p.trunc_ok) {
      status[s] = ST_EDGE;
      return;
    }
    status[s] = ST_OK;
    for (int k = 0; k < 2; k++) {
      out[(base_col + k) * n + s] =
        integrate_curve(cv_pop[k], cv_pop[k].at(0), T_fin, q, g);
    }
  }

 private:
  const ScanParams p;
  const ScanOutput o;
  const SweepGeometry& g;
  const int n, M, n_val, dir;
  std::vector<int> hap_pop;
  int m_pop[2] = {0, 0};
  bool pop_split = true;
  bool too_few = false;
  std::unique_ptr<XpCurveCache> own; // the cache, if not shared
  XpCurveCache* cache;
  DecayCap dcap;
};

/******************************************************************************/
// iHH12 scorer

// Output columns (per direction): ihh12
class Ihh12Scorer final : public Scorer {
 public:
  Ihh12Scorer(const TaskView& task, const ScanParams& p, ScanOutput o,
              const SweepGeometry& g, bool forward,
              CurveCache* cache = nullptr)
    : p(p), o(o), g(g), n(static_cast<int>(task.cols.size())),
      M(2 * static_cast<int>(task.rows.size())), dir(forward ? 0 : 1),
      own(cache ? nullptr : new CurveCache(M)),
      cache(cache ? cache : own.get()) {
    this->cache->enable_ehh12();
    this->cache->ihh12_users.push_back(this);
  }

  int first_cap_at(int q_now) const {
    int T_m = g.first_max_extend(q_now, p.max_extend, p.stat);
    return dcap.first(q_now, std::min(q_now, T_m), true);
  }

  void score(int r, int s, Pbwt& pb) override {
    // a core must be polymorphic, as for iHS (EHH12 would be defined at a
    // monomorphic core, but neither tidygensel nor gensel uses such a core,
    // and selscan's iHS skips it): other cores are skipped, with status
    // ST_NOT_CORE
    if (pb.cnt[0] == M || pb.cnt[1] == M) return;

    int q = r;
    int T_m = g.first_max_extend(q, p.max_extend, p.stat);
    int t_cap = std::min(q, T_m);

    // EHH12 itself decides when to stop (Torres et al. 2018; selscan from
    // v3.1.0): its step function up to a cap c is exact, so that its decay
    // is found if it is at or below c. The cap is a bound (see DecayCap):
    // the groups of identical haplotypes at offset t from this core refine
    // those at offset t - (q - q') from the previous core q', and EHH12
    // never increases when its groups are refined, so a single attempt
    // suffices (the loop is kept for safety). The step function may
    // already be known up to sf_cap (built by another iHH12 scorer, or by
    // the joint sweep of an iHS or nSL scorer): it is read up to this
    // scorer's own cap, and extended only if the decay is not found there.
    cache->at_core(q, pb.inv_since, pb.inv_parity);
    int T_12 = T_INF;
    bool found = false;
    const int c_have = std::min(cache->sf_cap, t_cap);
    if (c_have >= 0) {
      T_12 = first_decay_steps(cache->sf, p.cutoff, c_have);
      found = (T_12 != T_INF || c_have >= t_cap);
    }
    if (!found) {
      int c0 = dcap.first(q, t_cap, true);
      if (cache->sf_cap >= c0) c0 = DecayCap::next(cache->sf_cap, t_cap);
      for (int cap = c0;; cap = DecayCap::next(cap, t_cap)) {
        cache->ensure_ehh12(pb.d.data(), q, M, cap);
        T_12 = first_decay_steps(cache->sf, p.cutoff, cap);
        if (cap >= t_cap || T_12 != T_INF) break;
      }
    }
    dcap.update(q, T_12);
    int T_end = std::min(T_12, T_m);
    int T_fin = std::min(T_end, q);
    int* status = o.status + dir * n;
    int G = g.first_gap(q);
    if (G <= T_fin) {
      status[s] = ST_GAP;
      return;
    }
    if (T_end > q && !p.trunc_ok) {
      status[s] = ST_EDGE;
      return;
    }
    status[s] = ST_OK;
    o.out[dir * n + s] = integrate_steps(cache->sf, T_fin, q, g);
  }

 private:
  const ScanParams p;
  const ScanOutput o;
  const SweepGeometry& g;
  const int n, M, dir;
  std::unique_ptr<CurveCache> own;
  CurveCache* cache;
  DecayCap dcap;
};

int CurveCache::max_ihh12_first_cap(int q_now) const {
  int c = 0;
  for (const Ihh12Scorer* u : ihh12_users) {
    c = std::max(c, u->first_cap_at(q_now));
  }
  return c;
}

// Process steps r_begin to r_end - 1 of a sweep for all the statistics of
// a scan, starting from the PBWT state pb after step r_begin - 1 (see
// run_scan): each locus is decoded and added to the PBWT once, then each
// statistic scores the core. geos[k] is the geometry of statistic k. A
// missing genotype sets *err (one flag per chunk of a sweep, so that
// concurrent chunks never write to the same flag).
template <class Src>
void run_sweep(const TaskView& task, const std::vector<ScanOutput>& outs,
               const std::vector<ScanParams>& ps, const Src& src, bool forward,
               int r_begin, int r_end,
               const std::vector<const SweepGeometry*>& geos, Pbwt& pb,
               int* err) {
  int n = static_cast<int>(task.cols.size());
  int n_ind = static_cast<int>(task.rows.size());
  int M = ps[0].phased ? 2 * n_ind : n_ind;
  if (M == 0) return; // no haplotypes: no core can be scored
  std::vector<std::unique_ptr<Scorer>> scorers;
  scorers.reserve(ps.size());
  // the curves of the allele blocks (and EHH12 step function), shared by the
  // single-population scorers (iHS, nSL and iHH12)
  int n_single_all = 0;
  for (const ScanParams& p : ps) n_single_all += (!p.xp);
  std::unique_ptr<CurveCache> shared(n_single_all > 1 ? new CurveCache(M)
                                                      : nullptr);
  // and the curves of the XP scorers
  int n_xp = 0;
  for (const ScanParams& p : ps) n_xp += p.xp;
  std::unique_ptr<XpCurveCache> shared_xp(n_xp > 1 ? new XpCurveCache(M)
                                                   : nullptr);
  for (size_t k = 0; k < ps.size(); k++) {
    const ScanParams& p = ps[k];
    if (p.xp) {
      scorers.emplace_back(new XpScorer(task, p, outs[k], *geos[k], forward,
                                        shared_xp.get()));
    } else if (p.stat == 2) {
      scorers.emplace_back(new Ihh12Scorer(task, p, outs[k], *geos[k],
                                           forward, shared.get()));
    } else {
      scorers.emplace_back(new SingleScorer(task, p, outs[k], *geos[k],
                                           forward, shared.get()));
    }
  }
  const int n_sc = static_cast<int>(scorers.size());
  // the order in which the scorers are called at a core: the results do
  // not depend on it, but the single-population scorers that share the
  // curves (CurveCache) do less work if those that need the longest curves
  // come first: the lowest cutoff first (nSL, whose cutoff is 0, before
  // iHS), so that the curves they build often hold the events that the
  // others need
  std::vector<int> order(n_sc);
  for (int k = 0; k < n_sc; k++) order[k] = k;
  // (the same for the XP scorers, which share XpCurveCache)
  auto kind = [&](int i) { return ps[i].xp ? 1 : (ps[i].stat == 2 ? 2 : 0); };
  std::stable_sort(order.begin(), order.end(), [&](int i, int j) {
    if (kind(i) != kind(j)) return kind(i) < kind(j);
    return ps[i].cutoff < ps[j].cutoff;
  });
  typename ColumnsOf<Src>::type cols(src, task, M);
  int al_cnt[3] = {0, 0, 0};
  int prev_poly_cnt[3] = {-1, -1, -1};
  bool has_prev_poly = false;
  pb.inv_since = r_begin;
  pb.inv_parity = 0;

  for (int r = r_begin; r < r_end; r++) {
    int s = forward ? r : n - 1 - r;
    if (!cols.load(task.cols[s], al_cnt)) {
      *err = 1;
      return;
    }
    const bool mono = (al_cnt[0] == M || al_cnt[1] == M ||
                       (pb.K == 3 && al_cnt[2] == M));
    if (mono) {
      cols.update(pb, r, al_cnt);
    } else if (has_prev_poly &&
               al_cnt[0] == prev_poly_cnt[0] &&
               al_cnt[1] == prev_poly_cnt[1] &&
               al_cnt[2] == prev_poly_cnt[2] &&
               cols.same_as_prev()) {
      pb.update_same_poly(r, al_cnt);
    } else if (has_prev_poly && pb.K == 2 &&
               al_cnt[0] == prev_poly_cnt[1] &&
               cols.complement_of_prev()) {
      pb.update_flip_2(r, al_cnt);
      cols.keep_as_prev();
      prev_poly_cnt[0] = al_cnt[0];
      prev_poly_cnt[1] = al_cnt[1];
      pb.inv_parity ^= 1;
    } else {
      cols.update(pb, r, al_cnt);
      cols.keep_as_prev();
      prev_poly_cnt[0] = al_cnt[0];
      prev_poly_cnt[1] = al_cnt[1];
      prev_poly_cnt[2] = al_cnt[2];
      has_prev_poly = true;
      pb.inv_since = r;
      pb.inv_parity = 0;
    }
    if (!task.is_core[s]) continue;
    for (int k : order) scorers[k]->score(r, s, pb);
  }
}

} // namespace

/******************************************************************************/
// Public interface

int values_per_direction(const ScanParams& p) {
  // 2 for XP (one per population), 1 for iHH12, 2 for phased and 4 for
  // unphased iHS/nSL
  return p.xp ? 2 : (p.stat == 2 ? 1 : (p.phased ? 2 : 4));
}

namespace {

// The checks of the parameters of one statistic: nullptr if they pass, else
// the message
const char* check_params(const ScanParams& p) {
  // iHH12 is only defined for phased data (its sweep decodes two
  // haplotypes per individual into a two-allele PBWT), and only for a
  // single population
  if (p.stat < 0 || p.stat > 2) {
    return "stat should be 0 (iHS, XP-EHH), 1 (nSL, XP-nSL) or 2 (iHH12)";
  }
  if (p.stat == 2 && (!p.phased || p.xp)) {
    return "iHH12 (stat = 2) is only defined for phased data and a "
      "single population";
  }
  // the numeric parameters (maf only where it is used: unphased iHS and
  // nSL); infinite values are allowed where they have a meaning
  if (!(p.cutoff >= 0 && p.cutoff <= 1)) {
    return "cutoff should be a number between 0 and 1";
  } else if (std::isnan(p.max_extend)) {
    return "max_extend should be a number (not NaN)";
  } else if (!(p.gap_scale > 0)) {
    return "gap_scale should be a number > 0";
  } else if (std::isnan(p.max_gap)) {
    return "max_gap should be a number (not NaN)";
  } else if (!p.phased && !p.xp && !(p.maf >= 0 && p.maf <= 0.5)) {
    return "maf should be a number between 0 and 0.5 (for unphased data)";
  }
  return nullptr;
}

// The dimensions of the genotype matrix (bytes or packed), for the checks
struct MatrixShape {
  size_t nrow, ncol;
};

// The checks of task i (0-based) against the matrix. xp: the statistics are
// cross-population; use_gpos: some statistic uses gpos; max_loci: the most
// loci a task can have; no_output: the task has loci and some output is
// not allocated (or, multi_output, is missing)
int check_task(const MatrixShape& g, const TaskView& t, size_t i, bool xp,
               bool use_gpos, size_t max_loci, bool no_output,
               bool multi_output, std::string* message) {
  // the sweeps index the haplotypes with int: at most 2 * rows + 2
  // haplotype slots
  const size_t max_rows =
    static_cast<size_t>(std::numeric_limits<int>::max() / 2 - 1);
  // positions must be finite and must not decrease
  auto sorted = [](const std::vector<double>& v) {
    for (size_t j = 0; j < v.size(); j++) {
      if (!std::isfinite(v[j]) || (j > 0 && v[j] < v[j - 1])) return false;
    }
    return true;
  };
  size_t n = t.cols.size();
  if (t.pos.size() != n || t.gpos.size() != n || t.is_core.size() != n) {
    if (message) {
      *message = "inconsistent lengths in task " + std::to_string(i + 1);
    }
    return VAL_LENGTHS;
  }
  if (t.rows.size() > max_rows) {
    if (message) {
      *message = "too many rows in task " + std::to_string(i + 1);
    }
    return VAL_LENGTHS;
  }
  for (size_t j = 0; j < t.rows.size(); j++) {
    if (t.rows[j] >= g.nrow) {
      if (message) *message = "row index out of bounds";
      return VAL_ROW_RANGE;
    }
  }
  if (xp) {
    if (t.pop.size() != t.rows.size()) {
      if (message) {
        *message = "pop should have one value per row in task " +
          std::to_string(i + 1);
      }
      return VAL_POP;
    }
    for (size_t j = 0; j < t.pop.size(); j++) {
      if (t.pop[j] != 0 && t.pop[j] != 1) {
        if (message) {
          *message = "pop should be 0 or 1 in task " + std::to_string(i + 1);
        }
        return VAL_POP;
      }
    }
  }
  for (size_t j = 0; j < n; j++) {
    if (t.cols[j] >= g.ncol) {
      if (message) *message = "column index out of bounds";
      return VAL_COL_RANGE;
    }
  }
  if (multi_output) {
    if (message) {
      *message = "task " + std::to_string(i + 1) +
        " should have one output per statistic";
    }
    return VAL_OUTPUT;
  }
  if (n > 0 && no_output) {
    if (message) {
      *message = "the outputs of task " + std::to_string(i + 1) +
        " have not been allocated";
    }
    return VAL_OUTPUT;
  }
  if (n > max_loci) {
    if (message) {
      *message = "too many loci in task " + std::to_string(i + 1);
    }
    return VAL_LENGTHS;
  }
  // (genetic positions are not used by nSL and XP-nSL)
  const char* bad_pos = !sorted(t.pos) ? "pos" :
    (use_gpos && !sorted(t.gpos)) ? "gpos" : nullptr;
  if (bad_pos) {
    if (message) {
      *message = std::string(bad_pos) + " should be finite and "
        "non-decreasing in task " + std::to_string(i + 1);
    }
    return VAL_POSITIONS;
  }
  return VAL_OK;
}

// the output values are indexed with int: 2 * values_per_direction(p)
// values per locus
size_t max_loci_of(const std::vector<ScanParams>& ps) {
  int v = 1;
  for (const ScanParams& p : ps) v = std::max(v, values_per_direction(p));
  return static_cast<size_t>(std::numeric_limits<int>::max()) /
    static_cast<size_t>(2 * v);
}

int validate_params(const std::vector<ScanParams>& ps, std::string* message,
                    int* task_index) {
  const char* bad = nullptr;
  if (ps.empty()) {
    bad = "a scan needs at least one statistic";
  } else {
    for (const ScanParams& p : ps) {
      bad = check_params(p);
      if (bad) break;
      if (p.phased != ps[0].phased || p.xp != ps[0].xp) {
        bad = "the statistics of a scan should all be phased or all "
          "unphased, and all cross-population or all single-population";
        break;
      }
    }
  }
  if (bad) {
    if (task_index) *task_index = -1;
    if (message) *message = bad;
    return VAL_PARAMS;
  }
  return VAL_OK;
}

} // namespace

namespace {

// validate_tasks() of a scan of one statistic, for a matrix of this shape
int validate_single(const MatrixShape& g, const std::vector<ScanTask>& tasks,
                    const ScanParams& p, std::string* message,
                    int* task_index) {
  const std::vector<ScanParams> ps(1, p);
  int v = validate_params(ps, message, task_index);
  if (v != VAL_OK) return v;
  const size_t max_loci = max_loci_of(ps);
  for (size_t i = 0; i < tasks.size(); i++) {
    const ScanTask& t = tasks[i];
    if (task_index) *task_index = static_cast<int>(i);
    v = check_task(g, TaskView(t), i, p.xp, p.stat != 1, max_loci,
                   t.out == nullptr || t.status == nullptr, false, message);
    if (v != VAL_OK) return v;
  }
  if (task_index) *task_index = -1;
  if (message) message->clear();
  return VAL_OK;
}

// and of a scan of several statistics
int validate_multi(const MatrixShape& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps, std::string* message,
                   int* task_index) {
  int v = validate_params(ps, message, task_index);
  if (v != VAL_OK) return v;
  const size_t max_loci = max_loci_of(ps);
  bool use_gpos = false;
  for (const ScanParams& p : ps) use_gpos = use_gpos || p.stat != 1;
  for (size_t i = 0; i < tasks.size(); i++) {
    const MultiScanTask& t = tasks[i];
    if (task_index) *task_index = static_cast<int>(i);
    bool no_output = false;
    for (const ScanOutput& o : t.outputs) {
      no_output = no_output || o.out == nullptr || o.status == nullptr;
    }
    v = check_task(g, TaskView(t), i, ps[0].xp, use_gpos, max_loci,
                   no_output, t.outputs.size() != ps.size(), message);
    if (v != VAL_OK) return v;
  }
  if (task_index) *task_index = -1;
  if (message) message->clear();
  return VAL_OK;
}

// The checks of a packed matrix itself (VAL_MATRIX), before those of the
// tasks
int check_packed(const PackedGenotypeMatrix& g, std::string* message,
                 int* task_index) {
  const char* bad = nullptr;
  if (g.words_per_col < (2 * g.nrow + 63) / 64) {
    bad = "words_per_col is too small for the rows of the packed matrix";
  } else if (g.base == nullptr && g.nrow > 0 && g.ncol > 0) {
    bad = "the packed matrix has no genotypes";
  } else if (g.missing_index != nullptr) {
    if (g.missing == nullptr && g.n_masks > 0) {
      bad = "the packed matrix has no missing masks";
    } else {
      for (size_t j = 0; j < g.ncol && !bad; j++) {
        const int64_t k = g.missing_index[j];
        if (k < -1 || (k >= 0 && static_cast<uint64_t>(k) >= g.n_masks)) {
          bad = "missing_index names a mask that the packed matrix does "
            "not have";
        }
      }
    }
  }
  if (bad) {
    if (task_index) *task_index = -1;
    if (message) *message = bad;
    return VAL_MATRIX;
  }
  return VAL_OK;
}

} // namespace

int validate_tasks(const GenotypeMatrix& g, const std::vector<ScanTask>& tasks,
                   const ScanParams& p, std::string* message,
                   int* task_index) {
  return validate_single(MatrixShape{g.nrow, g.ncol}, tasks, p, message,
                         task_index);
}

int validate_tasks(const GenotypeMatrix& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps, std::string* message,
                   int* task_index) {
  return validate_multi(MatrixShape{g.nrow, g.ncol}, tasks, ps, message,
                        task_index);
}

int validate_tasks(const PackedGenotypeMatrix& g,
                   const std::vector<ScanTask>& tasks, const ScanParams& p,
                   std::string* message, int* task_index) {
  int v = check_packed(g, message, task_index);
  if (v != VAL_OK) return v;
  return validate_single(MatrixShape{g.nrow, g.ncol}, tasks, p, message,
                         task_index);
}

int validate_tasks(const PackedGenotypeMatrix& g,
                   const std::vector<MultiScanTask>& tasks,
                   const std::vector<ScanParams>& ps, std::string* message,
                   int* task_index) {
  int v = check_packed(g, message, task_index);
  if (v != VAL_OK) return v;
  return validate_multi(MatrixShape{g.nrow, g.ncol}, tasks, ps, message,
                        task_index);
}

namespace {

// The geometries of one sweep, one per statistic (statistics with the same
// distances and gaps share one)
struct SweepGeos {
  std::vector<std::unique_ptr<const SweepGeometry>> own;
  std::vector<const SweepGeometry*> of; // the geometry of each statistic

  SweepGeos(const TaskView& t, const std::vector<ScanParams>& ps,
            bool forward) {
    for (size_t k = 0; k < ps.size(); k++) {
      const SweepGeometry* gk = nullptr;
      for (size_t j = 0; j < k && !gk; j++) {
        if ((ps[j].stat == 1) == (ps[k].stat == 1) &&
            ps[j].gap_scale == ps[k].gap_scale &&
            ps[j].max_gap == ps[k].max_gap) {
          gk = of[j];
        }
      }
      if (!gk) {
        own.emplace_back(new SweepGeometry(t, ps[k], forward));
        gk = own.back().get();
      }
      of.push_back(gk);
    }
  }
};

// Run the sweeps of all the tasks (validated), for all the statistics ps;
// errors[i] is set to 1 for each task where a missing genotype was found
template <class Src>
void run_tasks(const Src& src, const std::vector<TaskView>& tasks,
               const std::vector<std::vector<ScanOutput>>& outs,
               const std::vector<ScanParams>& ps, int n_cores,
               std::vector<int>& errors) {
  int n_tasks = static_cast<int>(tasks.size());
  errors.assign(n_tasks, 0);
  if (n_tasks == 0) return;
  if (n_cores < 1) n_cores = 1;
  const ScanParams& p = ps[0]; // phased, min_chunk and pack_min

  int min_chunk = std::max(1, p.min_chunk);

  // one flag per task, set (only on the error path) by any of the sweeps
  // and chunks of that task
  std::vector<std::atomic<int>> err(n_tasks);
  for (int i = 0; i < n_tasks; i++) err[i].store(0, std::memory_order_relaxed);
  // the first exception raised inside the parallel region, rethrown after it
  std::exception_ptr first_exc;

  // Each sweep (task x direction) is split into chunks of steps, processed
  // in parallel, when there are fewer than 2 x n_cores sweeps (at most
  // ceil(4 n_cores / n_sweeps) chunks per sweep, each of at least min_chunk
  // steps). The PBWT state at
  // the start of each chunk is obtained by a first pass over the preceding
  // steps (PBWT updates only), which spawns each chunk as soon as its state
  // is known, and processes the last chunk itself. The states are exact, so
  // that the results do not depend on the number of chunks. Without OpenMP
  // tasks (EHH_OMP_TASKS, above), the sweeps are not split, and run in a
  // parallel loop (with OpenMP 2.0) or one after the other (without OpenMP).
  int n_sweeps = 2 * n_tasks;
  int K = p.phased ? 2 : 3; // (iHH12 is phased)
  int n_chunks_max = 1;
#ifdef EHH_OMP_TASKS
  if (n_cores > 1 && n_sweeps < 2 * n_cores) {
    n_chunks_max = (4 * n_cores + n_sweeps - 1) / n_sweeps;
  }
#endif
  const TaskView* tasks_p = tasks.data();
  const std::vector<ScanOutput>* outs_p = outs.data();
  const std::vector<ScanParams>* ps_p = &ps;
  std::atomic<int>* err_p = err.data();
  std::exception_ptr* exc_p = &first_exc;
#ifdef EHH_OMP_TASKS
#pragma omp parallel num_threads(n_cores)
#pragma omp single
#endif
  {
#if defined(_OPENMP) && !defined(EHH_OMP_TASKS)
    // without OpenMP tasks: one sweep per iteration (n_chunks_max is 1)
#pragma omp parallel for num_threads(n_cores) schedule(dynamic, 1)
#endif
    for (int job = 0; job < n_sweeps; job++) {
#ifdef EHH_OMP_TASKS
#pragma omp task firstprivate(job)
#endif
      {
        try {
          const TaskView* tp = tasks_p + job / 2;
          const std::vector<ScanOutput>* op = outs_p + job / 2;
          std::atomic<int>* ep = err_p + job / 2;
          bool forward = (job % 2) == 0;
          int n = static_cast<int>(tp->cols.size());
          int n_ind = static_cast<int>(tp->rows.size());
          int M = p.phased ? 2 * n_ind : n_ind;
          int n_chunks = std::max(1, std::min(n_chunks_max, n / min_chunk));
          // the positions and distances of the sweep, shared by its chunks
          auto geo = std::make_shared<const SweepGeos>(*tp, ps, forward);
          // For any core q >= r_begin, no match extending before
          // r_warm = r_begin - first_max_extend(r_begin) is ever used (since
          // dist is non-decreasing, q - first_max_extend(q) >= r_warm for all
          // q >= r_begin). Starting a chunk's PBWT at r_warm with d = r_warm
          // produces bit-identical results while letting all chunks start in
          // parallel with no serial pre-pass.
          // (with several statistics, the earliest r_warm of all)
          auto warm_start = [&](int r_begin) -> int {
            if (r_begin <= 0) return 0;
            int r_warm = r_begin;
            for (size_t k = 0; k < ps.size(); k++) {
              int T_m = geo->of[k]->first_max_extend(r_begin, ps[k].max_extend,
                                                     ps[k].stat);
              if (T_m == T_INF || T_m >= r_begin) return 0;
              r_warm = std::min(r_warm, r_begin - T_m);
            }
            return r_warm;
          };
          auto sum_warm = [&](int nc) -> long long {
            long long w = 0;
            for (int c = 1; c < nc; c++) {
              int rb = static_cast<int>(static_cast<long long>(n) * c / nc);
              w += rb - warm_start(rb);
            }
            return w;
          };
          int n_indep = 1;
#ifdef EHH_OMP_TASKS
          if (n_cores > 1 && n_sweeps < 2 * n_cores) {
            int max_c = std::max(1, n / min_chunk);
            // Choose a chunk count per sweep that fills all n_cores threads
            // evenly (either 1x or 2x threads_per_sweep, avoiding awkward
            // waves like 6 chunks on 4 threads).
            int t1 = (n_cores + n_sweeps - 1) / n_sweeps;
            int t2 = 2 * t1;
            if (t2 <= max_c && t2 > 1 && sum_warm(t2) <= n / 3) {
              n_indep = t2;
            } else if (t1 <= max_c && t1 > 1 && sum_warm(t1) <= n) {
              n_indep = t1;
            } else if (max_c > 1 && max_c < t1 && sum_warm(max_c) <= n) {
              n_indep = max_c;
            }
          }
#endif
          if (n_indep > 1) {
            // Balance chunk 0 (no warm-up) against chunks 1..n_indep-1
            // (which each pay a PBWT-only warm-up, ~0.45x the cost per locus
            // of a full scan chunk), so all chunks finish together.
            std::vector<int> bounds(n_indep + 1);
            bounds[0] = 0;
            bounds[n_indep] = n;
            // Estimate warm-up length from the midpoint of the sweep.
            int mid = n / 2;
            int est_warm = mid - warm_start(mid);
            // Warm-up is PBWT-only (~0.45x of a scanned locus).
            int bonus = static_cast<int>(0.45 * est_warm);
            // Chunk 0 gets L1 + bonus, chunks 1..n_indep-1 get L1 each,
            // with L0 + (n_indep - 1) * L1 = n.
            int l1 = std::max(1, (n - bonus) / n_indep);
            int l0 = n - (n_indep - 1) * l1;
            if (l0 < n && l0 > 0) {
              bounds[1] = l0;
              for (int c = 2; c < n_indep; c++) {
                bounds[c] = l0 + static_cast<int>(
                  static_cast<long long>(n - l0) * (c - 1) / (n_indep - 1));
              }
            } else {
              for (int c = 1; c < n_indep; c++) {
                bounds[c] = static_cast<int>(
                  static_cast<long long>(n) * c / n_indep);
              }
            }
            // Independent warm-up chunks: spawn chunks 0..n_indep-2 immediately
            // so all threads start at t = 0, and run the last chunk here.
            auto run_chunk = [&](int r_begin, int r_end) {
              int r_warm = warm_start(r_begin);
              Pbwt pb_chunk(M, K, r_warm);
              pb_chunk.pack_min = p.pack_min;
              int e = 0;
              if (r_warm < r_begin && M > 0) {
                typename ColumnsOf<Src>::type cw(src, *tp, M);
                int al_cnt[3];
                for (int r = r_warm; r < r_begin; r++) {
                  int s = forward ? r : n - 1 - r;
                  if (!cw.load(tp->cols[s], al_cnt)) {
                    e = 1;
                    break;
                  }
                  cw.update(pb_chunk, r, al_cnt);
                }
              }
              if (!e) {
                run_sweep(*tp, *op, *ps_p, src, forward, r_begin,
                          r_end, geo->of, pb_chunk, &e);
              }
              if (e) ep->store(1, std::memory_order_relaxed);
            };
            for (int c = 0; c < n_indep - 1; c++) {
              int r_begin = bounds[c];
              int r_end = bounds[c + 1];
              int r_warm = warm_start(r_begin);
#ifdef EHH_OMP_TASKS
#pragma omp task firstprivate(tp, op, ep, forward, r_begin, r_end, r_warm, M, K, n, geo)
#endif
              {
                try {
                  Pbwt pb_chunk(M, K, r_warm);
                  pb_chunk.pack_min = p.pack_min;
                  int e = 0;
                  if (r_warm < r_begin && M > 0) {
                    typename ColumnsOf<Src>::type cw(src, *tp, M);
                    int al_cnt[3];
                    for (int r = r_warm; r < r_begin; r++) {
                      int s = forward ? r : n - 1 - r;
                      if (!cw.load(tp->cols[s], al_cnt)) {
                        e = 1;
                        break;
                      }
                      cw.update(pb_chunk, r, al_cnt);
                    }
                  }
                  if (!e) {
                    run_sweep(*tp, *op, *ps_p, src, forward,
                              r_begin, r_end, geo->of, pb_chunk, &e);
                  }
                  if (e) ep->store(1, std::memory_order_relaxed);
                } catch (...) {
#ifdef _OPENMP
#pragma omp critical(ehh_scan_exception)
#endif
                  if (!*exc_p) *exc_p = std::current_exception();
                }
              }
            }
            run_chunk(bounds[n_indep - 1], n);
          } else {
            // Fallback when max_extend is unbounded or larger than the
            // chromosome: exact serial PBWT pre-pass.
            Pbwt pb(M, K);
            pb.pack_min = p.pack_min;
            typename ColumnsOf<Src>::type cw(src, *tp, M);
            int al_cnt[3];
            for (int c = 0; c < n_chunks; c++) {
              int r_begin = static_cast<int>(static_cast<long long>(n) * c /
                                             n_chunks);
              int r_end = static_cast<int>(static_cast<long long>(n) * (c + 1) /
                                           n_chunks);
              if (c == n_chunks - 1) {
                int e = 0;
                run_sweep(*tp, *op, *ps_p, src, forward, r_begin,
                          r_end, geo->of, pb, &e);
                if (e) ep->store(1, std::memory_order_relaxed);
                break;
              }
              // the chunk works on its own copy of the PBWT state (order and
              // divergences only), taken here, inside the try block: a copy
              // made by the task construct itself (firstprivate(pb)) happens
              // inside the OpenMP runtime, where an exception (bad_alloc)
              // cannot be caught and terminates the program, whereas copying
              // a shared_ptr cannot throw
              auto st = std::make_shared<PbwtState>(PbwtState{pb.a, pb.d});
#ifdef EHH_OMP_TASKS
#pragma omp task firstprivate(tp, op, ep, forward, r_begin, r_end, M, st, geo)
#endif
              {
                // (pb must not be named in here: as a variable private to the
                // enclosing task, it would be firstprivate by default)
                try {
                  Pbwt pb_chunk(M, K, std::move(*st));
                  pb_chunk.pack_min = p.pack_min;
                  st.reset();
                  int e = 0;
                  run_sweep(*tp, *op, *ps_p, src, forward,
                            r_begin, r_end, geo->of, pb_chunk, &e);
                  if (e) ep->store(1, std::memory_order_relaxed);
                } catch (...) {
#ifdef _OPENMP
#pragma omp critical(ehh_scan_exception)
#endif
                  if (!*exc_p) *exc_p = std::current_exception();
                }
              }
              // advance the PBWT to the start of the next chunk
              bool ok = true;
              for (int r = r_begin; r < r_end && ok; r++) {
                int s = forward ? r : n - 1 - r;
                ok = cw.load(tp->cols[s], al_cnt);
                if (ok) cw.update(pb, r, al_cnt);
              }
              if (!ok) {
                ep->store(1, std::memory_order_relaxed);
                break;
              }
            }
          }
        } catch (...) {
#ifdef _OPENMP
#pragma omp critical(ehh_scan_exception)
#endif
          if (!*exc_p) *exc_p = std::current_exception();
        }
      }
    }
  }

  if (first_exc) std::rethrow_exception(first_exc);

  for (int i = 0; i < n_tasks; i++) {
    errors[i] = err[i].load(std::memory_order_relaxed) ? 1 : 0;
  }
}

} // namespace

namespace {

// run_scan() of one statistic, on validated tasks, from the source src
template <class Src>
int run_single(const Src& src, std::vector<ScanTask>& tasks,
               const ScanParams& p, int n_cores) {
  for (ScanTask& t : tasks) t.error = 0;
  std::vector<TaskView> views;
  std::vector<std::vector<ScanOutput>> outs;
  views.reserve(tasks.size());
  outs.reserve(tasks.size());
  for (const ScanTask& t : tasks) {
    views.emplace_back(t);
    ScanOutput o;
    o.out = t.out;
    o.status = t.status;
    outs.emplace_back(1, o);
  }
  std::vector<int> errors;
  run_tasks(src, views, outs, std::vector<ScanParams>(1, p), n_cores,
            errors);
  int first_error = 0;
  for (size_t i = 0; i < tasks.size(); i++) {
    tasks[i].error = errors[i];
    if (errors[i] && first_error == 0) first_error = static_cast<int>(i) + 1;
  }
  return first_error;
}

// and of several statistics
template <class Src>
int run_multi(const Src& src, std::vector<MultiScanTask>& tasks,
              const std::vector<ScanParams>& ps, int n_cores) {
  for (MultiScanTask& t : tasks) t.error = 0;
  std::vector<TaskView> views;
  std::vector<std::vector<ScanOutput>> outs;
  views.reserve(tasks.size());
  outs.reserve(tasks.size());
  for (const MultiScanTask& t : tasks) {
    views.emplace_back(t);
    outs.push_back(t.outputs);
  }
  std::vector<int> errors;
  run_tasks(src, views, outs, ps, n_cores, errors);
  int first_error = 0;
  for (size_t i = 0; i < tasks.size(); i++) {
    tasks[i].error = errors[i];
    if (errors[i] && first_error == 0) first_error = static_cast<int>(i) + 1;
  }
  return first_error;
}

} // namespace

int run_scan(const GenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, const ByteCode& code, int n_cores) {
  std::string msg;
  if (validate_tasks(g, tasks, p, &msg, nullptr) != VAL_OK) {
    throw std::invalid_argument(msg);
  }
  const Decoder dec(p.phased, code);
  return run_single(ByteSource{dec, g.base, g.nrow}, tasks, p, n_cores);
}

int run_scan(const GenotypeMatrix& g, std::vector<MultiScanTask>& tasks,
             const std::vector<ScanParams>& ps, const ByteCode& code,
             int n_cores) {
  std::string msg;
  if (validate_tasks(g, tasks, ps, &msg, nullptr) != VAL_OK) {
    throw std::invalid_argument(msg);
  }
  const Decoder dec(ps[0].phased, code);
  return run_multi(ByteSource{dec, g.base, g.nrow}, tasks, ps, n_cores);
}

int run_scan(const PackedGenotypeMatrix& g, std::vector<ScanTask>& tasks,
             const ScanParams& p, int n_cores) {
  std::string msg;
  if (validate_tasks(g, tasks, p, &msg, nullptr) != VAL_OK) {
    throw std::invalid_argument(msg);
  }
  return run_single(PackedSource{g, p.phased}, tasks, p, n_cores);
}

int run_scan(const PackedGenotypeMatrix& g,
             std::vector<MultiScanTask>& tasks,
             const std::vector<ScanParams>& ps, int n_cores) {
  std::string msg;
  if (validate_tasks(g, tasks, ps, &msg, nullptr) != VAL_OK) {
    throw std::invalid_argument(msg);
  }
  return run_multi(PackedSource{g, ps[0].phased}, tasks, ps, n_cores);
}

int set_simd_level(int level, bool idx32) {
  g_simd_cap = (level < 0) ? -1 : level;
  g_force_idx32 = idx32;
  return simd_level();
}

} // namespace ehh
