#!/usr/bin/env bash
set -euo pipefail

sif=$1
release=$2
tag=$3
revision=$4
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

# Read the primary SquashFS partition directly, without mounting or running the image.
offset=$(apptainer sif list "$sif" | awk -F '|' '/FS \(Squashfs\/\*System\// {print $4 + 0}')
[[ $offset =~ ^[1-9][0-9]*$ ]]
image_dir=opt/buscoclade
paths=(Snakefile LICENSE config workflow profile resources)
unsquashfs -no-xattrs -offset "$offset" -dest "$tmp/root" "$sif" \
    "$image_dir"/{.release_tag,.revision} "${paths[@]/#/$image_dir/}"

cd "$tmp/root/$image_dir"
test "$(cat .revision)" = "$revision"
test "$(cat .release_tag)" = "$tag"
(cd "$release" && git ls-files -z -- "${paths[@]}" | xargs -0 sha256sum) | sha256sum -c -
