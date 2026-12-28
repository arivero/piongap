#!/bin/bash
# Archive only complete measurements, retaining excluded pilot input separately.
set -euo pipefail
root=${CURVE_OUT:-/tmp/closures-cont-curvature-run}
dst=${CURVE_ANALYSIS:-/tmp/closures-cont-curvature-analysis}
if (($# == 0)); then echo 'Specify each completed tag.' >&2; exit 64; fi
mkdir -p "$dst/packages"
dest=$(cd "$dst/packages" && pwd)
root=$(cd "$root" && pwd)
[[ "$dest" != "$root" && "$dest" != "$root"/* ]] || exit 64
cd "$root"
for tag in "$@"; do
    [[ $tag =~ ^(z4x4|z4x8|z8x4|z4x6)$ ]] || exit 64
    read -r name decision phase _ < "selection/$tag.txt"
    [[ $name == "$tag" && $decision == accepted && $phase =~ ^(1|2)$ ]] || exit 1
    files=("selection/$tag.txt")
    for stage in pilot1 pilot2 production; do
        if [[ $stage == pilot2 && $phase != 2 ]]; then continue; fi
        if [[ $stage != production ]]; then files+=("$stage/$tag/gate.txt" "$stage/$tag/match.tsv"); fi
        for c in 0 1 2 3; do
            directory="$stage/$tag/c$c"
            read -r magic name beta h burn rows seed j mode < "$directory/parameters.txt"
            [[ $mode == "$stage" && $name == "$tag" && $j == "$c" && $magic == curvature-v1 ]] || exit 1
            cmp "$directory/parameters.txt" <(head -1 "$directory/complete.txt")
            [[ $(wc -l < "$directory/rows.tsv") == $((rows+1)) && $(wc -l < "$directory/modes.tsv") == $((rows+1)) ]] || exit 1
            for file in parameters.txt bins.tsv rows.tsv modes.tsv progress.log complete.txt; do files+=("$directory/$file"); done
        done
    done
    (
      sha256sum "${files[@]}" > "$dest/$tag.files.sha256"
      tar --format=ustar --mtime=@0 --owner=0 --group=0 --numeric-owner --mode=0644 -cf - "${files[@]}" |
        nice -n 12 xz -T1 -4 -c > "$dest/$tag.tar.xz.tmp"
      mv "$dest/$tag.tar.xz.tmp" "$dest/$tag.tar.xz"
      cd "$dest"
      sha256sum "$tag.tar.xz" "$tag.files.sha256" > "$tag.sha256"
    )
done
