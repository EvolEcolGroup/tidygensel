#!/bin/bash
# Compare the outputs of two driver builds, bit for bit, on captured scans.
#
# usage: benchmarks/kernel/check.sh <ref driver> <new driver> <args.bin...>
#
# The reference runs at 1 thread; the new driver at 1 and 4 threads, and at
# 4 and 3 threads with tiny chunks (min_chunk 7 and 13), so that chunked
# sweeps are compared too. Prints one line per difference, then a summary;
# exits with status 1 if any output differs.
ref=$1; new=$2; shift 2
[ -x "$ref" ] && [ -x "$new" ] && [ $# -gt 0 ] || { echo "usage: $0 <ref driver> <new driver> <args.bin...>"; exit 2; }
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
bad=0; n=0
for a in "$@"; do
  QUIET=1 nice -n 10 "$ref" "$a" 1 1 "$tmp/ref.bin"
  for cfg in "1 -" "4 -" "4 7" "3 13"; do
    set -- $cfg
    mc=$2; [ "$mc" = - ] && mc=""
    QUIET=1 nice -n 10 "$new" "$a" "$1" 1 "$tmp/new.bin" $mc
    n=$((n + 1))
    if ! cmp -s "$tmp/new.bin" "$tmp/ref.bin"; then
      echo "DIFF $(basename "$a") threads=$1 min_chunk=$2"
      bad=$((bad + 1))
    fi
  done
done
echo "$n comparisons, $bad different"
[ $bad -eq 0 ]
