#!/bin/bash
# build.sh <src dir with ehh_core.*> <output binary>  (-O2 -g, as R builds it, with OpenMP)
g++ -std=c++17 -O2 -g -fopenmp -DNDEBUG -I"$1" bench_kernel.cpp "$1/ehh_core.cpp" -o "$2"
