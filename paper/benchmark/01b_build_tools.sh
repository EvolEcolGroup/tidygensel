#!/usr/bin/env bash
# 01b - Build (or locate) the other tools of the benchmark, and smoke test
# each one on its own example data.
#
# Usage: bash 01b_build_tools.sh [what ...]
#   what: selscan21 | selscan203 | gensel | hapbin | rehh | all (default:
#         everything the configuration uses)
#
#   selscan21   selscan v2.1 (git tag $SELSCAN21_TAG, default v2.1.1, the version
#               of the selscan 2.1 paper), built from the source tarball of the
#               tag with its own Makefile (-O3), into $BENCH_WORK/bin/selscan-2.1.
#               Used for TIMING.
#   selscan203  selscan v2.0.3 (optional, RUN_SELSCAN203=1): the version whose
#               rules tidygensel implements, for the ACCURACY comparison only.
#   hapbin      hapbin v1.3.0 (ihsbin, xpehhbin, hapbinconv): taken from the
#               PATH if the conda environment provides it (bioconda hapbin=1.3.0),
#               otherwise built from the source tarball of the tag with CMake.
#   rehh        the R package rehh (CRAN, 3.x): checked, and installed into
#               $REHH_LIB if INSTALL_REHH=1.
#   gensel      the command-line front end of tidygensel: a clone of
#               $GENSEL_REPO at $GENSEL_REF with its tidygensel submodule (or
#               the checkout $GENSEL_SRC), built with CMake in Release mode
#               (-O2, its defaults, including the JCC erratum mitigation on
#               x86-64), into $BENCH_WORK/bin/gensel. GENSEL_CORE_DIR compiles
#               the shared C++ code of another directory instead of the
#               submodule (e.g. the src/ of the tidygensel commit under test).
# selscan v3.0.1 is a release binary, fetched by 01_download.sh selscan.
#
# Builds run with `nice` and BUILD_JOBS parallel jobs (default 1). Nothing is
# rebuilt if the binary already exists; delete it to force a rebuild.
set -euo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
mkdirs
SRC_DIR=$BENCH_WORK/src
mkdir -p "$SRC_DIR" "$BENCH_WORK/bin"
BUILD_JOBS=${BUILD_JOBS:-1}

fetch_tarball() { # fetch_tarball <url> <dest> [pre-downloaded copy]
  local url=$1 dest=$2 local_copy=${3:-}
  if [ -s "$dest" ]; then return 0; fi
  if [ -n "$local_copy" ] && [ -s "$local_copy" ]; then
    cp "$local_copy" "$dest"
    return 0
  fi
  if [ "${DRY_RUN:-0}" = 1 ]; then
    printf 'DRY: download %s\n' "$url" >&2
    return 0
  fi
  msg "downloading $(basename "$dest")"
  wget -q -O "$dest.part" "$url" && mv "$dest.part" "$dest"
}

# ------------------------------------------------------------------- selscan
# build_selscan <tag> <installed binary> [pre-downloaded tarball]
build_selscan() {
  local tag=$1 bin=$2 local_copy=${3:-}
  if [ -x "$bin" ]; then
    msg "have $bin"
    smoke_selscan "$bin"
    return 0
  fi
  local ver=${tag#v}
  local tarball=$SRC_DIR/selscan-$tag.tar.gz
  fetch_tarball "https://github.com/szpiech/selscan/archive/refs/tags/$tag.tar.gz" \
    "$tarball" "$local_copy"
  [ "${DRY_RUN:-0}" = 1 ] && { printf 'DRY: build selscan %s -> %s\n' "$tag" "$bin" >&2; return 0; }
  # a fresh directory for the extracted sources
  local dir=$SRC_DIR/selscan-$ver
  rm -rf "$dir"
  mkdir -p "$dir"
  tar -xzf "$tarball" -C "$dir" --strip-components=1
  # v2.1 and later have Makefile_linux; v2.0.x has Makefile.lin
  local mk
  if [ -f "$dir/src/Makefile_linux" ]; then mk=Makefile_linux
  elif [ -f "$dir/src/Makefile.lin" ]; then mk=Makefile.lin
  else die "no Linux Makefile in $dir/src"; fi
  msg "building selscan $tag ($mk, $BUILD_JOBS job(s))"
  # we build the sources, never use the binaries shipped in the tarball (bin/)
  nice -n "${NICE:-19}" make -C "$dir/src" -f "$mk" -j "$BUILD_JOBS" selscan \
    > "$dir/build.log" 2>&1 || { tail -20 "$dir/build.log" >&2; die "selscan $tag did not build"; }
  cp "$dir/src/selscan" "$bin"
  chmod +x "$bin"
  msg "built $bin"
  smoke_selscan "$bin" "$dir/example"
}

# Run a selscan binary on selscan's own example data (iHS, 1 thread) and
# check that it writes a non-empty output.
smoke_selscan() {
  local bin=$1 ex=${2:-}
  [ -n "$ex" ] && [ -f "$ex/example.hap" ] || ex=$(ls -d "$SRC_DIR"/selscan-*/example 2> /dev/null | head -1)
  if [ -z "$ex" ] || [ ! -f "$ex/example.hap" ]; then
    msg "no example data to smoke test $bin (skipping)"
    return 0
  fi
  local out
  out=$(mktemp -d "$BENCH_WORK/smoke.XXXXXX")
  local t0=$SECONDS
  "$bin" --ihs --hap "$ex/example.hap" --map "$ex/example.map" --threads 1 \
    --out "$out/ex" > "$out/stdout" 2>&1 || {
      tail -5 "$out/stdout" >&2
      die "$bin failed on the example data"
    }
  local n
  n=$(($(wc -l < "$out/ex.ihs.out") - 1))
  [ "$n" -gt 100 ] || die "$bin wrote only $n loci on the example data"
  msg "smoke test OK: $(basename "$bin") scored $n loci of example.hap in $((SECONDS - t0)) s"
  rm -rf "$out"
}

# -------------------------------------------------------------------- hapbin
build_hapbin() {
  local dest=$BENCH_WORK/bin
  if command -v ihsbin > /dev/null 2>&1 && command -v xpehhbin > /dev/null 2>&1; then
    local p
    for p in ihsbin xpehhbin hapbinconv; do
      command -v "$p" > /dev/null 2>&1 && ln -sf "$(command -v "$p")" "$dest/$p"
    done
    msg "using hapbin from the PATH ($(command -v ihsbin))"
  elif [ -x "$dest/ihsbin" ] && [ -x "$dest/xpehhbin" ]; then
    msg "have $dest/ihsbin"
  else
    need cmake
    local tag=$HAPBIN_TAG
    local tarball=$SRC_DIR/hapbin-$tag.tar.gz
    fetch_tarball "https://github.com/evotools/hapbin/archive/refs/tags/$tag.tar.gz" \
      "$tarball" "${HAPBIN_TARBALL:-}"
    [ "${DRY_RUN:-0}" = 1 ] && { printf 'DRY: build hapbin %s\n' "$tag" >&2; return 0; }
    local dir=$SRC_DIR/hapbin-${tag#v}
    rm -rf "$dir"
    mkdir -p "$dir"
    tar -xzf "$tarball" -C "$dir" --strip-components=1
    mkdir -p "$dir/build"
    msg "building hapbin $tag (cmake, no MPI, $BUILD_JOBS job(s))"
    # MPI off: the benchmark runs on one node, with OpenMP threads as in the
    # paper (OMP_NUM_THREADS). -march=native is hapbin's default (on).
    (cd "$dir/build" && nice -n "${NICE:-19}" cmake ../src -DUSE_MPI=OFF \
      -DCMAKE_BUILD_TYPE=Release > ../build.log 2>&1 &&
      nice -n "${NICE:-19}" make -j "$BUILD_JOBS" ihsbin xpehhbin hapbinconv \
        >> ../build.log 2>&1) || { tail -20 "$dir/build.log" >&2; die "hapbin did not build"; }
    local p
    for p in ihsbin xpehhbin hapbinconv; do cp "$dir/build/$p" "$dest/$p"; done
    msg "built hapbin into $dest"
  fi
  smoke_hapbin
}

# hapbin on a tiny input made from selscan's example data (if available).
smoke_hapbin() {
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local ex
  ex=$(ls -d "$SRC_DIR"/selscan-*/example 2> /dev/null | head -1)
  if [ -z "$ex" ] || [ ! -f "$ex/example.thap" ]; then
    msg "no example data to smoke test hapbin (skipping)"
    return 0
  fi
  local out
  out=$(mktemp -d "$BENCH_WORK/smoke.XXXXXX")
  # example.thap is in IMPUTE layout (one row per locus), which is hapbin's
  OMP_NUM_THREADS=1 "$BENCH_WORK/bin/ihsbin" --hap "$ex/example.thap" \
    --map "$ex/example.map" --out "$out/ex.ihs" --binom --minmaf 0.05 \
    --cutoff 0.05 --scale 20000 --max-extend 1000000 > "$out/stdout" 2>&1 || {
      tail -5 "$out/stdout" >&2
      die "ihsbin failed on the example data"
    }
  local n
  n=$(($(wc -l < "$out/ex.ihs") - 1))
  [ "$n" -gt 100 ] || die "ihsbin wrote only $n loci on the example data"
  msg "smoke test OK: ihsbin scored $n loci of example.thap"
  rm -rf "$out"
}

# -------------------------------------------------------------------- gensel
build_gensel() {
  local bin=$GENSEL
  if [ -x "$bin" ]; then
    msg "have $bin ($("$bin" --version 2> /dev/null))"
    smoke_gensel
    return 0
  fi
  need cmake
  local dir=${GENSEL_SRC:-$SRC_DIR/gensel}
  if [ -z "$GENSEL_SRC" ]; then
    need git
    if [ "${DRY_RUN:-0}" = 1 ]; then
      printf 'DRY: git clone --recurse-submodules %s %s; checkout %s\n' \
        "$GENSEL_REPO" "$dir" "$GENSEL_REF" >&2
      return 0
    fi
    if [ ! -d "$dir/.git" ]; then
      msg "cloning gensel ($GENSEL_REPO)"
      git clone -q "$GENSEL_REPO" "$dir"
    fi
    git -C "$dir" fetch -q origin
    git -C "$dir" checkout -q "$GENSEL_REF"
    git -C "$dir" submodule update -q --init --recursive
  fi
  [ "${DRY_RUN:-0}" = 1 ] && { printf 'DRY: build gensel in %s\n' "$dir" >&2; return 0; }
  [ -f "$dir/CMakeLists.txt" ] || die "no gensel sources in $dir"
  local -a core=()
  if [ -n "$GENSEL_CORE_DIR" ]; then core=(-DGENSEL_CORE_DIR="$GENSEL_CORE_DIR"); fi
  local build=$BENCH_WORK/build-gensel
  rm -rf "$build"
  msg "building gensel ($(git -C "$dir" describe --always --dirty 2> /dev/null || echo "?"), $BUILD_JOBS job(s))"
  (nice -n "${NICE:-19}" cmake -S "$dir" -B "$build" -DCMAKE_BUILD_TYPE=Release \
    "${core[@]}" > "$BENCH_WORK/build-gensel.log" 2>&1 &&
    nice -n "${NICE:-19}" cmake --build "$build" -j "$BUILD_JOBS" --target gensel \
      >> "$BENCH_WORK/build-gensel.log" 2>&1) ||
    { tail -20 "$BENCH_WORK/build-gensel.log" >&2; die "gensel did not build"; }
  cp "$build/gensel" "$bin"
  chmod +x "$bin"
  msg "built $bin ($("$bin" --version))"
  smoke_gensel
}

# gensel on the example VCF of its own tests (selscan's example data).
smoke_gensel() {
  [ "${DRY_RUN:-0}" = 1 ] && return 0
  local dir=${GENSEL_SRC:-$SRC_DIR/gensel}
  local vcf=$dir/tests/data/example.vcf.gz
  if [ ! -f "$vcf" ]; then
    msg "no example data to smoke test gensel (skipping)"
    return 0
  fi
  local out
  out=$(mktemp -d "$BENCH_WORK/smoke.XXXXXX")
  "$GENSEL" ihs --vcf "$vcf" --pmap --threads 1 --out "$out/ex" \
    > "$out/stdout" 2>&1 || { tail -5 "$out/stdout" >&2; die "gensel failed on the example data"; }
  local n
  n=$(($(wc -l < "$out/ex.ihs.tsv") - 1))
  [ "$n" -gt 100 ] || die "gensel wrote only $n loci on the example data"
  msg "smoke test OK: gensel scored $n loci of its example VCF"
  rm -rf "$out"
}

# ---------------------------------------------------------------------- rehh
check_rehh() {
  local lib_arg=""
  [ -n "${REHH_LIB:-}" ] && lib_arg="lib.loc = '$REHH_LIB'"
  if "$RSCRIPT" -e "suppressMessages(library(rehh, $lib_arg)); cat(as.character(packageVersion('rehh', $lib_arg)), '\n')" \
    > "$BENCH_WORK/rehh_version.txt" 2>&1; then
    msg "rehh $(tail -1 "$BENCH_WORK/rehh_version.txt")"
    return 0
  fi
  if [ "${INSTALL_REHH:-0}" = 1 ]; then
    [ -n "${REHH_LIB:-}" ] || die "set REHH_LIB to the library to install rehh into"
    mkdir -p "$REHH_LIB"
    msg "installing rehh from CRAN into $REHH_LIB"
    nice -n "${NICE:-19}" "$RSCRIPT" -e "install.packages(c('rehh', 'vcfR'), lib = '$REHH_LIB', repos = 'https://cloud.r-project.org')"
    check_rehh
  else
    die "rehh is not installed; install.packages('rehh') (3.x), or rerun with INSTALL_REHH=1 REHH_LIB=<lib>"
  fi
}

what=("$@")
[ ${#what[@]} -gt 0 ] || what=(all)
for w in "${what[@]}"; do
  case $w in
    selscan21) build_selscan "$SELSCAN21_TAG" "$SELSCAN21" "${SELSCAN21_TARBALL:-}" ;;
    selscan203) build_selscan v2.0.3 "$SELSCAN203" "${SELSCAN203_TARBALL:-}" ;;
    gensel) build_gensel ;;
    hapbin) build_hapbin ;;
    rehh) check_rehh ;;
    all) # what TOOLS (and RUN_SELSCAN203) use
      case " $TOOLS " in *" selscan21 "*)
        build_selscan "$SELSCAN21_TAG" "$SELSCAN21" "${SELSCAN21_TARBALL:-}" ;;
      esac
      if [ "$RUN_SELSCAN203" = 1 ]; then
        build_selscan v2.0.3 "$SELSCAN203" "${SELSCAN203_TARBALL:-}"
      fi
      case " $TOOLS " in *" gensel "*) build_gensel ;; esac
      case " $TOOLS " in *" hapbin "*) build_hapbin ;; esac
      case " $TOOLS " in *" rehh "*) check_rehh ;; esac
      ;;
    *) die "usage: 01b_build_tools.sh [selscan21|selscan203|gensel|hapbin|rehh|all]" ;;
  esac
done
msg "01b_build_tools: done"
