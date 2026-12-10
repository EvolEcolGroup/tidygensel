# add_timers.py <gensel source dir>: phase timers (prof.h) for profiling the
# reader; works on dev and on perf/reader-serial (anchors that both have)
import sys, shutil, re
d = sys.argv[1]
shutil.copy(sys.argv[2], d + '/src/prof.h')
def patch(path, edits):
    s = open(path).read()
    for old, new in edits:
        if isinstance(old, re.Pattern):
            assert len(old.findall(s)) == 1, (path, old.pattern)
            s = old.sub(new, s)
        else:
            assert s.count(old) == 1, (path, old)
            s = s.replace(old, new)
    s = s.replace('#include "', '#include "prof.h"\n#include "', 1)
    open(path, 'w').write(s)
patch(d + '/src/vcf.cpp', [
  ("bool LineReader::refill_chunk() {\n", "bool LineReader::refill_chunk() {\n  prof::Timer _tr(prof::REFILL);\n"),
  ("void VcfFile::parse_chunk() {\n", "void VcfFile::parse_chunk() {\n  prof::Timer _tp(prof::PARSE);\n"),
])
patch(d + '/src/reader.cpp', [
  ("    batch_.clear();\n    bool chrom_ended = false;", "    auto _p1 = prof::now();\n    batch_.clear();\n    bool chrom_ended = false;"),
  ("    // Commit the pending site from the previous batch once", "    prof::add(prof::PHASE1, _p1);\n    // Commit the pending site from the previous batch once"),
  ("    const size_t K = batch_.size();\n    if (K > 0) {", "    const size_t K = batch_.size();\n    auto _p2 = prof::now();\n    if (K > 0) {"),
  ("      // Phase 3 (serial): check errors", "      prof::add(prof::PHASE2, _p2);\n      auto _p3 = prof::now();\n      // Phase 3 (serial): check errors"),
  ("      defer_copies_ = false;\n      copy_columns(cd);", "      defer_copies_ = false;\n      prof::add(prof::PHASE3, _p3);\n      { prof::Timer _tc(prof::COPY); copy_columns(cd); }"),
  ("  if (pending_.valid) commit_pending(cd);\n  finish_chromosome(cd);", "  if (pending_.valid) commit_pending(cd);\n  { prof::Timer _tf(prof::FINISHCHR); finish_chromosome(cd); }"),
])
patch(d + '/src/scan.cpp', [
  ("  auto t0 = std::chrono::steady_clock::now();\n  log_.line(version_string());", "  prof::Timer _tt(prof::TOTAL);\n  auto t0 = std::chrono::steady_clock::now();\n  log_.line(version_string());"),
  ("  VcfFile vcf(opt_.vcf, 1 << 23, opt_.threads);", "  auto _po = prof::now();\n  VcfFile vcf(opt_.vcf, 1 << 23, opt_.threads);\n  prof::add(prof::VCF_OPEN, _po);"),
  (re.compile(r'      (map\.load\(opt_\.map_file[^;]*\);)'), r'      { prof::Timer _tm(prof::MAP); \1 }'),
  ("    scan_chromosome(cd);\n", "    { prof::Timer _ts(prof::SCAN); scan_chromosome(cd); }\n"),
  ("    int bad = ehh::run_scan(gm, tasks, params_, code_, opt_.threads);", "    auto _pk = prof::now();\n    int bad = ehh::run_scan(gm, tasks, params_, code_, opt_.threads);\n    prof::add(prof::KERNEL, _pk);"),
  ("    writers_[o]->finish(by_freq, opt_.bins, opt_.min_bin_size);", "    { prof::Timer _tw(prof::FINISH_OUT); writers_[o]->finish(by_freq, opt_.bins, opt_.min_bin_size); }"),
])
print('timers added to', d)
