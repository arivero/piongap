#!/bin/bash
# Serialize exactly the completed production summary files. No restarts or timing rows.
set -euo pipefail
root=${BAND_OUT:-/tmp/closures-cont-band-run}
dst=${BAND_ANALYSIS:-/tmp/closures-cont-band-analysis}
if (($# == 0)); then echo 'Specify one or more completed tags.' >&2; exit 64; fi
mkdir -p "$dst/packages"
dest=$(cd "$dst/packages" && pwd)
root=$(cd "$root" && pwd)
[[ "$dest" != "$root" && "$dest" != "$root"/* ]] || exit 64
for tag in "$@"; do
    [[ $tag =~ ^z[0-9]+x[0-9]+$ ]] || exit 64
    grep -Eq "^geometry=$tag wall=[^ ]+ exit=0$" "$root/production.log" || { echo "unfinished $tag" >&2; exit 1; }
    files=()
    for c in 0 1 2 3; do
        directory="$root/production/$tag/c$c"
        read -r magic name beta h burn rows seed j mode < "$directory/parameters.txt"
        [[ "$mode" == production && "$name" == "$tag" && "$j" == "$c" && "$magic" == bands-v1 ]] || exit 1
        tail -n 1 "$directory/progress.log" | grep -q " done=$((burn+rows))/$((burn+rows)) saved=$rows " || exit 1
        [[ $(wc -l < "$directory/rows.tsv") == $((rows+1)) && $(wc -l < "$directory/bands.tsv") == $((rows/4+1)) ]] || exit 1
        for file in parameters.txt bins.tsv rows.tsv bands.tsv progress.log; do
            files+=("$tag/c$c/$file")
        done
    done
    (
      cd "$root/production"
      sha256sum "${files[@]}" > "$dest/$tag.files.sha256"
      tar --format=ustar --mtime=@0 --owner=0 --group=0 --numeric-owner --mode=0644 -cf - "${files[@]}" |
        nice -n 12 xz -T1 -4 -c > "$dest/$tag.tar.xz.tmp"
      mv "$dest/$tag.tar.xz.tmp" "$dest/$tag.tar.xz"
      cd "$dest"
      sha256sum "$tag.tar.xz" "$tag.files.sha256" > "$tag.sha256"
    )
done
