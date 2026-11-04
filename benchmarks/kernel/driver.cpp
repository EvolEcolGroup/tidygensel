// Standalone driver of the kernel (src/ehh_core.cpp), without R: runs one
// scan captured from R by capture_args.R, for perf stat and bit-for-bit checks.
// usage: driver <scan.bin> [n_cores=1] [reps=1] [out.bin|-] [min_chunk]
// Writes, for each task, the output doubles then the statuses (int32) to
// out.bin.
#include "ehh_core.h"
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

static FILE* fin;
static int ri() { int v; if (fread(&v, 4, 1, fin) != 1) exit(3); return v; }
static double rd() { double v; if (fread(&v, 8, 1, fin) != 1) exit(3); return v; }
template <class T> static void rvi(std::vector<T>& v, int n) { v.resize(n); for (int i = 0; i < n; i++) v[i] = ri(); }
static void rvd(std::vector<double>& v, int n) { v.resize(n); if (n && fread(v.data(), 8, n, fin) != (size_t)n) exit(3); }

int main(int argc, char** argv) {
  fin = fopen(argv[1], "rb");
  int n_cores = argc > 2 ? atoi(argv[2]) : 1;
  int reps = argc > 3 ? atoi(argv[3]) : 1;
  const char* outf = (argc > 4 && strcmp(argv[4], "-")) ? argv[4] : nullptr;
  int nbk = ri(); std::string bk(nbk, ' '); if (fread(&bk[0], 1, nbk, fin) != (size_t)nbk) return 3;
  size_t nrow = (size_t)rd(), ncol = (size_t)rd();
  ehh::ScanParams p;
  p.stat = ri(); p.phased = ri(); p.trunc_ok = ri(); p.alt = ri(); p.xp = ri(); p.min_chunk = ri();
  p.cutoff = rd(); p.max_extend = rd(); p.gap_scale = rd(); p.max_gap = rd(); p.maf = rd();
  if (argc > 5) p.min_chunk = atoi(argv[5]);
  ehh::ByteCode code;
  for (int b = 0; b < 256; b++) code.hap1[b] = ri();
  for (int b = 0; b < 256; b++) code.hap2[b] = ri();
  for (int b = 0; b < 256; b++) code.dosage[b] = ri();
  int nt = ri();
  std::vector<ehh::ScanTask> tasks(nt);
  for (auto& t : tasks) {
    rvi(t.rows, ri()); rvi(t.pop, ri());
    int n = ri(); rvi(t.cols, n); rvd(t.pos, n); rvd(t.gpos, n); rvi(t.is_core, n);
  }
  fclose(fin);
  int fd = open(bk.c_str(), O_RDONLY);
  struct stat st; fstat(fd, &st);
  void* m = mmap(nullptr, st.st_size, PROT_READ, MAP_SHARED, fd, 0);
  ehh::GenotypeMatrix g{static_cast<const unsigned char*>(m), nrow, ncol};
  int nv = ehh::values_per_direction(p);
  std::vector<std::vector<double>> outs(nt);
  std::vector<std::vector<int>> stats(nt);
  for (int r = 0; r < reps; r++) {
    for (int i = 0; i < nt; i++) {
      size_t n = tasks[i].cols.size();
      outs[i].assign(n * 2 * nv, NAN);
      stats[i].assign(n * 2, 0);
      tasks[i].out = outs[i].data();
      tasks[i].status = stats[i].data();
    }
    auto t0 = std::chrono::steady_clock::now();
    int e = ehh::run_scan(g, tasks, p, code, n_cores);
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    if (!getenv("QUIET")) fprintf(stderr, "run %d: %.3f s (err %d)\n", r + 1, dt, e);
  }
  if (outf) {
    FILE* fo = fopen(outf, "wb");
    for (int i = 0; i < nt; i++) {
      fwrite(outs[i].data(), 8, outs[i].size(), fo);
      fwrite(stats[i].data(), 4, stats[i].size(), fo);
    }
    fclose(fo);
  }
  return 0;
}
