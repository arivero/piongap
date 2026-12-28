#!/bin/bash
# Standalone extension analysis. Only the analysis output tree is writable.
set -euo pipefail
export LC_ALL=C
here=$(cd "$(dirname "$0")" && pwd)
dst=${BAND_EXTRA_ANALYSIS:-/tmp/closures-cont-band-extension-analysis}
base=${BAND_BASELINE_INPUT:-/tmp/closures-cont-band-analysis/unpacked}
live=${BAND_EXTENSION_INPUT:-/tmp/closures-cont-band-extension-run}
dst=$(realpath -m "$dst")
live=$(realpath -m "$live")
base=$(realpath -m "$base")
[[ "$dst" != "$live" && "$dst" != "$live"/* && "$dst" != "$base" && "$dst" != "$base"/* ]] ||
    { echo "Use a separate analysis directory" >&2; exit 64; }
mkdir -p "$dst/fits" "$dst/packages"
exec 9>"$dst/analysis.lock"
flock -n 9 || { echo "Analysis output in use" >&2; exit 1; }
bin="$dst/analyze-extra"
if [[ ! -x "$bin" || "$here/analyze-extra.cpp" -nt "$bin" ]]; then
    nice -n 12 g++ -std=c++17 -O3 -Wall -Wextra -Wpedantic "$here/analyze-extra.cpp" -o "$bin.tmp"
    mv "$bin.tmp" "$bin"
fi
"$bin" grid > "$dst/grid.tsv.tmp"
mv "$dst/grid.tsv.tmp" "$dst/grid.tsv"
mode=${1:-help}
case "$mode" in
    grid) echo "$dst/grid.tsv"; exit 0;;
    report) ;;
    baseline|completed|pack)
        (($#>1)) || { echo "Specify completed tags" >&2; exit 64; }
        shift
        for tag in "$@"; do
            case "$mode:$tag" in
                baseline:z4x4|baseline:z4x6|baseline:z4x8|baseline:z6x4) folder="$base/$tag";;
                completed:z4x10|completed:z4x12|completed:z6x6|pack:z4x10|pack:z4x12|pack:z6x6)
                    folder="$live/production/$tag";;
                *) echo "Unexpected command or tag: $mode $tag" >&2; exit 64;;
            esac
            # Validate the four completion markers and parameters before opening any rows.
            "$bin" validate "$folder"
            if [[ "$mode" == pack ]]; then
                [[ -s "$dst/fits/$tag/analyzed.txt" ]] || { echo "Fit all rows first" >&2; exit 1; }
                files=("selection/$tag.txt")
                for c in 0 1 2 3; do
                    for f in parameters.txt bins.tsv rows.tsv bands.tsv orbit-counts.tsv orbit.tsv progress.log complete.txt; do
                        files+=("production/$tag/c$c/$f")
                    done
                done
                pkg="$dst/packages"
                scratch=$(mktemp -d "$pkg/.pack.XXXXXX")
                (
                   cd "$live"
                   sha256sum "${files[@]}" > "$scratch/$tag.files.sha256"
                   tar --format=ustar --mtime=@0 --owner=0 --group=0 --numeric-owner --mode=0644 -cf - "${files[@]}" |
                      nice -n 12 xz -T1 -4 -c > "$scratch/$tag.tar.xz"
                   cd "$scratch"
                   sha256sum "$tag.tar.xz" "$tag.files.sha256" > "$tag.sha256"
                   mkdir unpacked
                   tar -xJf "$tag.tar.xz" -C unpacked
                   cd unpacked
                   sha256sum --quiet -c "../$tag.files.sha256"
                )
                cmp "$scratch/$tag.files.sha256" "$dst/fits/$tag/source.sha256"
                mv "$scratch/$tag."* "$pkg/"
                rm -r -- "$scratch/unpacked"
                rmdir "$scratch"
                echo "Verified $pkg/$tag.tar.xz"
            else
                scratch=$(mktemp -d "$dst/.work-$tag.XXXXXX")
                nice -n 12 "$bin" fit "$folder" "$scratch/result"
                if [[ "$mode" == completed ]]; then
                    files=("selection/$tag.txt")
                    for c in 0 1 2 3; do
                        for f in parameters.txt bins.tsv rows.tsv bands.tsv orbit-counts.tsv orbit.tsv progress.log complete.txt; do
                            files+=("production/$tag/c$c/$f")
                        done
                    done
                    (cd "$live"; sha256sum "${files[@]}") > "$scratch/result/source.sha256"
                fi
                if [[ -e "$dst/fits/$tag" ]]; then mv "$dst/fits/$tag" "$scratch.previous"; fi
                mv "$scratch/result" "$dst/fits/$tag"
                rmdir "$scratch"
            fi
        done;;
    *) echo 'Usage: analyze-extra.sh grid | baseline z4x8 ... | completed z4x10 ... | pack z4x10 ... | report' >&2; exit 64;;
esac
"$bin" combine "$dst/fits" > "$dst/contrasts.tsv.tmp"
mv "$dst/contrasts.tsv.tmp" "$dst/contrasts.tsv"
echo "$dst/contrasts.tsv"
