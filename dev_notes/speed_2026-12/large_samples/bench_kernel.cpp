// Time ehh::run_scan() on a raw genotype matrix (see sim.py), with gensel's
// default parameters. Usage:
//   bench_kernel <bin> <pos> <stat: ihs|nsl|ihh12> <threads> [out] [n_ind_use]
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

int main(int argc, char** argv) {
  if (argc < 5) return 2;
  std::vector<double> pos;
  { FILE* f = fopen(argv[2], "r"); double x; while (fscanf(f, "%lf", &x) == 1) pos.push_back(x); fclose(f); }
  size_t n = pos.size();
  int fd = open(argv[1], O_RDONLY); struct stat sb; fstat(fd, &sb);
  size_t nrow = sb.st_size / n;
  const unsigned char* base = static_cast<const unsigned char*>(
    mmap(nullptr, sb.st_size, PROT_READ, MAP_PRIVATE | MAP_POPULATE, fd, 0));
  std::string stat = argv[3];
  int threads = atoi(argv[4]);
  size_t n_use = argc > 6 ? strtoul(argv[6], nullptr, 10) : nrow;
  ehh::ScanParams p{};
  p.stat = stat == "nsl" ? 1 : stat == "ihh12" ? 2 : 0;
  p.phased = true; p.cutoff = stat == "nsl" ? 0 : 0.05;
  p.max_extend = stat == "nsl" ? 100 : 1e6; p.gap_scale = 20000; p.max_gap = 200000;
  p.trunc_ok = false; p.alt = false; p.maf = 0.05; p.xp = false; p.min_chunk = 2000;
  if (getenv("MIN_CHUNK")) p.min_chunk = atoi(getenv("MIN_CHUNK"));
  ehh::ByteCode code;
  for (int b = 0; b < 256; b++) code.hap1[b] = code.hap2[b] = code.dosage[b] = -1;
  int h1[5] = {0, 0, 1, -1, 1}, h2[5] = {0, 1, 1, -1, 0};
  for (int b = 0; b < 5; b++) { code.hap1[b] = h1[b]; code.hap2[b] = h2[b]; }
  std::vector<ehh::ScanTask> tasks(1);
  ehh::ScanTask& t = tasks[0];
  t.rows.resize(n_use); for (size_t i = 0; i < n_use; i++) t.rows[i] = i;
  t.cols.resize(n); for (size_t j = 0; j < n; j++) t.cols[j] = j;
  t.pos = pos; t.gpos.resize(n); for (size_t j = 0; j < n; j++) t.gpos[j] = pos[j] * 1e-6;
  t.is_core.assign(n, 1);
  if (getenv("CORE_MAF")) { double maf = atof(getenv("CORE_MAF")); long nc = 0;
    #pragma omp parallel for reduction(+:nc)
    for (size_t j = 0; j < n; j++) { const unsigned char* c = base + nrow * j; size_t a = 0;
      for (size_t i = 0; i < n_use; i++) a += h1[c[i]] + h2[c[i]];
      double f = a / (2.0 * n_use); t.is_core[j] = (f >= maf && f <= 1 - maf); nc += t.is_core[j]; }
    fprintf(stderr, "cores=%ld\n", nc); }
  int nv = ehh::values_per_direction(p);
  std::vector<double> out(n * 2 * nv, NAN); std::vector<int> status(n * 2, 0);
  t.out = out.data(); t.status = status.data();
  ehh::GenotypeMatrix g{base, nrow, n};
  auto t0 = std::chrono::steady_clock::now();
  int e = ehh::run_scan(g, tasks, p, code, threads);
  double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  long ok = 0; for (int s : status) ok += (s == ehh::ST_OK);
  printf("%s rows=%zu loci=%zu threads=%d scan=%.3f s err=%d ok=%ld\n",
         stat.c_str(), n_use, n, threads, sec, e, ok);
  if (argc > 5 && strcmp(argv[5], "-") != 0) {
    FILE* f = fopen(argv[5], "wb");
    fwrite(out.data(), sizeof(double), out.size(), f);
    fwrite(status.data(), sizeof(int), status.size(), f); fclose(f);
  }
  return 0;
}
