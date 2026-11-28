#!/bin/bash
# Build the kernel driver against the kernel sources in a directory.
#
# usage: benchmarks/kernel/build_driver.sh <dir> <out>
#   <dir>: a directory holding ehh_core.cpp and ehh_core.h (e.g. src/ of a
#          checkout, or of `git archive <ref>`)
#   <out>: the driver binary to write
#
# Flags: those of R's own -O2 build on Debian/Ubuntu (frame pointers,
# hardening), plus the assembler's mitigation of the JCC erratum, so that
# two builds compare by their code, not by where the hot loops happen to
# fall relative to 32-byte boundaries (dev_notes/implementation.md,
# section 3.1). Override with CXXFLAGS_KERNEL.
set -e
here=$(cd "$(dirname "$0")" && pwd)
src=$1; out=$2
[ -f "$src/ehh_core.cpp" ] && [ -n "$out" ] || { echo "usage: $0 <dir with ehh_core.cpp/h> <out>"; exit 2; }
b=$(mktemp -d)
trap 'rm -rf "$b"' EXIT
cp "$src/ehh_core.cpp" "$src/ehh_core.h" "$b/"
FL=${CXXFLAGS_KERNEL:-"-std=gnu++20 -g -O2 -fno-omit-frame-pointer -mno-omit-leaf-frame-pointer -fstack-protector-strong -fstack-clash-protection -fcf-protection -D_FORTIFY_SOURCE=3 -DNDEBUG -fopenmp -fpic -Wa,-mbranches-within-32B-boundaries"}
nice -n 10 g++ $FL -c "$b/ehh_core.cpp" -o "$b/ehh_core.o"
nice -n 10 g++ $FL -I"$b" -c "$here/driver.cpp" -o "$b/driver.o"
g++ -fopenmp -o "$out" "$b/driver.o" "$b/ehh_core.o"
echo "built $out"
