#!/usr/bin/env bash
# Run a command under `/usr/bin/time -v` with the memory sampler of
# lib/common.sh, so that the R driver can time a subprocess the same way the
# shell scripts do.
# Usage: bash lib/run_timed.sh <tag> <timefile> -- <command...>
set -uo pipefail
BENCH_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
. "$BENCH_DIR/config.sh"
. "$BENCH_DIR/lib/common.sh"
tag=$1
timefile=$2
shift 2
[ "${1:-}" = "--" ] && shift
run_timed "$tag" "$timefile" -- "$@"
