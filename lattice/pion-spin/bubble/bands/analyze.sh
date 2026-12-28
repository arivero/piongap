#!/bin/bash
# Single-threaded analysis. Inputs read-only. Usage: bash analyze.sh z4x4 [z4x8 ...]
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
root=${BAND_OUT:-/tmp/closures-cont-band-run}
dst=${BAND_ANALYSIS:-/tmp/closures-cont-band-analysis}
if (($# == 0)); then echo 'Specify each completed tag, e.g. z4x4' >&2; exit 64; fi
mkdir -p "$dst"
dst=$(cd "$dst" && pwd)
root=$(cd "$root" && pwd)
[[ "$dst" != "$root" && "$dst" != "$root"/* ]] || { echo "Use a separate analysis tree" >&2; exit 64; }
exec 9>"$dst/analyze.lock"
flock -n 9 || { echo 'An analysis in this directory is already running.' >&2; exit 1; }
analyze="$dst/analyze"
if [[ ! -x "$analyze" || "$src/analyze.cpp" -nt "$analyze" ]]; then
    nice -n 12 g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic "$src/analyze.cpp" -o "$analyze.tmp"
    mv "$analyze.tmp" "$analyze"
fi
for tag in "$@"; do
    [[ $tag =~ ^z[0-9]+x[0-9]+$ ]] || exit 64
    grep -Eq "^geometry=$tag wall=[^ ]+ exit=0$" "$root/production.log" ||
        { echo "$tag has not completed" >&2; exit 1; }
    scratch=$(mktemp -d "$dst/.work-$tag-XXXXXX")
    nice -n 12 "$analyze" fit "$root/production/$tag" "$scratch"
    if [[ -e "$dst/$tag" ]]; then mv "$dst/$tag" "$scratch.previous"; fi
    mv "$scratch" "$dst/$tag"
done
for tag in z4x8 z6x4; do
    if [[ -s "$dst/z4x4/summary.tsv" && -s "$dst/$tag/summary.tsv" ]]; then
        nice -n 12 "$analyze" compare "$dst/$tag" "$dst/z4x4" > "$dst/$tag-minus-z4x4.tsv.tmp"
        mv "$dst/$tag-minus-z4x4.tsv.tmp" "$dst/$tag-minus-z4x4.tsv"
    fi
done
