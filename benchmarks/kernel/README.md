# Tools for working on the kernel without R

These tools measure and check `src/ehh_core.cpp` alone, outside R. They were
used for the performance work of November 2026 (see
`dev_notes/standalone_review_2026-11.md`). Whole-process timings of an R
scan are dominated by R itself and by the allele counting in tidypopgen.
Here `perf stat` counts the kernel only, and two versions of the kernel can
be compared bit for bit.

| file | what it does |
|---|---|
| `capture_args.R` | Runs each scan of a dataset through R and saves the exact arguments of `ehh_scan_cpp` as `<tag>.<scan>.bin` |
| `driver.cpp`, `build_driver.sh` | A C++ driver that reads a `.bin` file and runs `ehh::run_scan`, built against any copy of `ehh_core.{h,cpp}` |
| `check.sh` | Compares the outputs of two driver builds byte for byte: 1 and 4 threads, and tiny chunks |
| `measure.sh` | `perf stat` (instructions, cycles, branch misses) of a driver at 1 thread |
| `fuzz.cpp`, `build_fuzz.sh` | A differential fuzzer: two kernels linked into one program and compared on random inputs |

## Typical session

The datasets come from `benchmarks/make_data.R`; `L` is two populations of
500 individuals with 100,000 loci. `<work>` is any scratch directory.

```sh
# 1. capture the scans once (any build of the package will do)
TG_LIB=<lib> Rscript benchmarks/kernel/capture_args.R <data>/L.gt <work>/args L

# 2. build the reference kernel and the one being changed
git archive <ref> src | tar -x -C <work>/ref
benchmarks/kernel/build_driver.sh <work>/ref/src <work>/drv_ref
benchmarks/kernel/build_driver.sh src <work>/drv_new

# 3. same outputs?
benchmarks/kernel/check.sh <work>/drv_ref <work>/drv_new <work>/args/*.bin

# 4. faster? (check the load first: the machine may be shared)
benchmarks/kernel/measure.sh <work>/drv_ref 3 <work>/args/L.*.bin
benchmarks/kernel/measure.sh <work>/drv_new 3 <work>/args/L.*.bin

# 5. same outputs on inputs that R never passes?
benchmarks/kernel/build_fuzz.sh <work>/ref/src src <work>/fuzz
(cd <work> && ./fuzz 1 20000 0 4)      # seeds 1..20000, up to 4 threads
benchmarks/kernel/build_fuzz.sh <work>/ref/src src <work>/fuzz_san \
  -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer
```

## Notes

- **Build flags.** `build_driver.sh` uses R's -O2 flags plus
  `-Wa,-mbranches-within-32B-boundaries`. On CPUs affected by the JCC
  erratum (Skylake derivatives, such as the development laptop's i7-10510U),
  code alignment alone can change the cycles of the hot loops by about 8%
  (`dev_notes/implementation.md`, section 3.1). Compare instructions as well as
  cycles.
- **Profiling.** To split the time between the kernel's functions, which
  are inlined at -O2, profile a scratch copy where they are marked
  `__attribute__((noinline))`: `perf record -g`, then `perf report`.
- **What the fuzzer checks.**
  - It compares only. A change of behaviour, for example new validation of
    the inputs, shows up as mismatches on the affected inputs. These are
    expected, and their seeds are dumped to `mismatch_<seed>.txt`.
  - Its inputs include cores R never passes: monomorphic cores, empty
    populations in XP, and odd parameters.
  - With more than one thread, it also compares chunked and unchunked runs.
  - When a change adds a rarely taken path (a retry, a fallback), check that
    the fuzzer reaches it. Count with `g_cnt` in an instrumented scratch copy
    of the kernel, and test deliberately broken copies (mutants), which must
    give mismatches.
- **R-level checks** of the same kind are `benchmarks/save_outputs.R` and
  `benchmarks/compare_outputs.R`. They run all the scans with several
  parameter sets and compare the results with `identical()`.
