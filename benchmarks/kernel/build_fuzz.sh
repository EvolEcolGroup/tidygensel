#!/bin/bash
# Build the differential fuzzer: two versions of the kernel linked into one
# program (namespaces renamed to ehh_old and ehh_new), compared byte for
# byte on random inputs (fuzz.cpp).
#
# usage: benchmarks/kernel/build_fuzz.sh <old dir> <new dir> <out> [flags...]
#   <old dir>, <new dir>: directories holding ehh_core.cpp and ehh_core.h,
#     e.g. src/ of `git archive <ref>` for the reference, and src/ of the
#     checkout being changed
#   flags: compiler flags (default -O2); e.g. for the sanitizers
#     -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer
set -e
here=$(cd "$(dirname "$0")" && pwd)
old=$1; new=$2; out=$3; shift 3 || true
[ -f "$old/ehh_core.cpp" ] && [ -f "$new/ehh_core.cpp" ] && [ -n "$out" ] ||
  { echo "usage: $0 <old dir> <new dir> <out> [flags...]"; exit 2; }
FLAGS=${*:-"-O2"}
b=$(mktemp -d)
trap 'rm -rf "$b"' EXIT
mkdir -p "$b/old" "$b/new"
cp "$old/ehh_core.cpp" "$old/ehh_core.h" "$b/old/"
cp "$new/ehh_core.cpp" "$new/ehh_core.h" "$b/new/"
cp "$here/fuzz.cpp" "$b/"
FL="-std=gnu++20 -fopenmp -fpic $FLAGS"
nice -n 10 g++ $FL -Dehh=ehh_old -I"$b/old" -c "$b/old/ehh_core.cpp" -o "$b/old.o"
nice -n 10 g++ $FL -Dehh=ehh_new -I"$b/new" -c "$b/new/ehh_core.cpp" -o "$b/new.o"
nice -n 10 g++ $FL -I"$b" -c "$b/fuzz.cpp" -o "$b/fuzz.o"
g++ $FL -o "$out" "$b/fuzz.o" "$b/old.o" "$b/new.o"
echo "built $out"
