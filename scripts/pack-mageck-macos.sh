#!/usr/bin/env bash
# Run from the source root with Python 3, conda and conda-pack 0.8.1 available.
set -euo pipefail
[[ "$(uname -s)-$(uname -m)" == Darwin-arm64 ]]
[[ "$(conda-pack --version)" == *0.8.1 ]]
target=packaging/runtime/macos-arm64/mageck
if [[ -e "$target" ]]; then
  echo "Runtime already exists at $target" >&2
  exit 1
fi
staging=$(mktemp -d)
trap 'rm -rf "$staging"' EXIT
lock=$(python3 -c 'import json; print(json.load(open("packaging/runtime-manifest.json"))["mageck"]["condaLock"])')
conda create --yes --prefix "$staging/env" --file "$lock"
conda-pack --prefix "$staging/env" --output "$staging/runtime.tar" --format tar
mkdir "$staging/bundle"
tar -xf "$staging/runtime.tar" -C "$staging/bundle"
cp packaging/sources/MAGeCK-LICENSE "$staging/bundle/"
python3 -B scripts/mageck_runtime.py "$staging/bundle"
mkdir -p "$(dirname "$target")"
mv "$staging/bundle" "$target"
