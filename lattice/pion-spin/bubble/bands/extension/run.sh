#!/bin/bash
# Time-limited extension. No production or pilot without an explicit launch.
set -euo pipefail
case "${1:-}" in
  build|schedule|launch) mode=$1;;
  *) echo "Use run.sh build, run.sh schedule, or run.sh launch" >&2; exit 64;;
esac
[[ $# == 1 ]] || exit 64
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
src=/tmp/closures-cont-band-extension-src
root=/tmp/closures-cont-band-extension-run
baseline=/tmp/closures-cont-band-run
out=/tmp/closures-cont-band-extension-analysis
mkdir -p "$src" "$root" "$out"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec 8>"$src/build.lock"
flock -n 8 || { echo "Extension build or supervisor already in progress" >&2; exit 1; }
fingerprint=$(sha256sum plan.md extension.cpp pilot.hpp run.sh | sha256sum | cut -d' ' -f1)
bin="$src/extension"
if [[ ! -x "$bin" || ! -s "$src/build.sha" || $(<"$src/build.sha") != "$fingerprint" ]]; then
    if [[ -e "$root/run.lock" ]]; then
        echo 'A launch has already opened this result tree. Preserve the matching build for restart.' >&2
        exit 1
    fi
    cp plan.md extension.cpp pilot.hpp run.sh "$src/"
    nice -n 12 g++ -std=c++17 -O3 -march=native -Wall -Wextra -Wpedantic "$src/extension.cpp" -l:libfftw3.so.3 -o "$bin.tmp"
    mv "$bin.tmp" "$bin"
    printf '%s\n' "$fingerprint" > "$src/build.sha"
    (cd "$src"; sha256sum plan.md extension.cpp pilot.hpp run.sh extension > SHA256SUMS)
fi
(cd "$src"; sha256sum --status -c SHA256SUMS)
if [[ "$mode" == build ]]; then echo "Built $bin"; exit 0; fi
exec "$bin" "$mode" "$root" "$baseline"
