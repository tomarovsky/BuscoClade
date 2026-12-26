#!/usr/bin/env bash
# Run from the repository root with Apptainer and squashfs-tools on PATH.
set -euo pipefail
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
repo="$tmp/release"
mkdir -p "$repo" "$tmp/root/opt/buscoclade"
printf 'sample workflow\n' > "$repo/Snakefile"
git -C "$repo" init -q
git -C "$repo" add Snakefile
cp "$repo/Snakefile" "$tmp/root/opt/buscoclade/"
echo v1 > "$tmp/root/opt/buscoclade/.release_tag"
echo revision > "$tmp/root/opt/buscoclade/.revision"
mksquashfs "$tmp/root" "$tmp/root.squashfs" -noappend -processors 1 >/dev/null
apptainer sif new "$tmp/test.sif"
apptainer sif add --datatype 4 --parttype 2 --partfs 1 --partarch 2 "$tmp/test.sif" "$tmp/root.squashfs"
verify=(bash .github/scripts/verify-sif.sh "$tmp/test.sif" "$repo" v1 revision)
"${verify[@]}"
echo changed > "$repo/Snakefile"
if "${verify[@]}"; then
    echo 'Verification accepted a mismatched release file' >&2
    exit 1
fi
