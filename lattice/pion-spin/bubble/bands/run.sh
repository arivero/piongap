#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-}" in
  timing|production) mode=$1;;
  *) echo "Use run.sh timing or run.sh production" >&2; exit 64;;
esac
shift
root=${BAND_OUT:-/tmp/closures-cont-band-run}
mkdir -p "$root"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
binary="$root/bands"
if [[ ! -x "$binary" || bands.cpp -nt "$binary" ]]; then
    tmp="$binary.$$.tmp"
    trap 'rm -f -- "$tmp"' EXIT
    nice -n 12 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wpedantic bands.cpp -l:libfftw3.so.3 -o "$tmp"
    mv "$tmp" "$binary"
    trap - EXIT
fi
exec "$binary" "$mode" "$root" "$@"
