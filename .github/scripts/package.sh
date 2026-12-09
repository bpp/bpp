#!/usr/bin/env bash
# Assemble one release package in the layout of earlier BPP releases.
#
# usage: package.sh VERSION PLATFORM BINARY OUTDIR
#   VERSION   e.g. 4.8.8
#   PLATFORM  e.g. linux-x86_64, macos-aarch64, win-x86_64
#   BINARY    path to the built bpp (or bpp.exe) executable
#   OUTDIR    directory to write the .tar.gz (or .zip for Windows) into
#
# Unix packages put the executable in bin/; the Windows package puts
# bpp.exe at the top level, as in previous releases.

set -euo pipefail

version=$1
platform=$2
binary=$3
outdir=$(mkdir -p "$4" && cd "$4" && pwd)

name="bpp-$version-$platform"
stage=$(mktemp -d)
trap 'rm -rf "$stage"' EXIT
root="$stage/$name"
mkdir -p "$root"

case "$platform" in
  win-*)
    cp "$binary" "$root/bpp.exe"
    ;;
  *)
    mkdir -p "$root/bin"
    cp "$binary" "$root/bin/bpp"
    chmod 755 "$root/bin/bpp"
    ;;
esac

cp -R examples "$root/examples"
cp README.md ChangeLog.md "$root/"
for doc in bpp4DOC.pdf msci-create.pdf; do
  if [ -f "$doc" ]; then
    cp "$doc" "$root/"
  else
    echo "warning: $doc not found in repository, not packaged" >&2
  fi
done

case "$platform" in
  win-*)
    (cd "$stage" && zip -qr "$outdir/$name.zip" "$name")
    echo "$outdir/$name.zip"
    ;;
  *)
    tar -C "$stage" -czf "$outdir/$name.tar.gz" "$name"
    echo "$outdir/$name.tar.gz"
    ;;
esac
