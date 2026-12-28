#!/bin/sh
# Use the exact same image for Docker and the cluster. No registry upload.
set -eu
if [ "$#" -ne 3 ]; then
    echo "Usage: sh build_apptainer.sh <docker-save.tar> <sha256> <new-external-directory>" >&2
    exit 2
fi
image=$(realpath "$1")
expected=$2
test -f "$image"
actual=$(sha256sum < "$image" | cut -d' ' -f1)
if [ "$actual" != "$expected" ]; then
    echo "Docker archive digest mismatch" >&2
    exit 1
fi
checkout=$(CDPATH='' cd "$(dirname "$0")/.." && pwd -P)
parent=$(CDPATH='' cd "$(dirname "$3")" && pwd -P)
out="$parent/$(basename "$3")"
case "$out/" in
    "$checkout/"*) echo "Use a new output directory outside the source checkout" >&2; exit 2 ;;
esac
mkdir "$out"
apptainer build --disable-cache --mksquashfs-args "-processors 2 -comp gzip -Xcompression-level 1" \
    "$out/liverbio.sif" "docker-archive:$image"
test "$actual" = "$(sha256sum < "$image" | cut -d' ' -f1)"
cd "$out"
printf '%s\n' "$actual" > docker-archive.sha256
sha256sum liverbio.sif > SHA256SUMS
sha256sum -c SHA256SUMS
