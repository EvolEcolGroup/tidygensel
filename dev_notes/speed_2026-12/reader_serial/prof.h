// Temporary phase timers for profiling the reader (not for committing).
#pragma once
#include <chrono>
#include <cstdio>
namespace prof {
enum { VCF_OPEN, MAP, FREAD, INFLATE, NLPUSH, REFILL, PARSE, PHASE1, PHASE2,
       PHASE3, COPY, FINISHCHR, SCAN, KERNEL, FINISH_OUT, TOTAL, N };
inline const char* names[N] = {"vcf_open", "map", "fread", "inflate",
  "nl_push", "refill", "parse", "phase1", "phase2", "phase3", "copy",
  "finish_chr", "scan", "kernel", "finish_out", "total"};
inline double acc[N] = {};
inline long cnt[N] = {};
using clk = std::chrono::steady_clock;
inline clk::time_point now() { return clk::now(); }
inline void add(int k, clk::time_point t0) {
  acc[k] += std::chrono::duration<double>(clk::now() - t0).count(); cnt[k]++;
}
struct Timer { int k; clk::time_point t0; explicit Timer(int k) : k(k), t0(now()) {} ~Timer() { add(k, t0); } };
struct Report { ~Report() { for (int k = 0; k < N; k++) std::fprintf(stderr, "[prof] %-10s %8.3f s  (%ld)\n", names[k], acc[k], cnt[k]); } };
inline Report report;
}

