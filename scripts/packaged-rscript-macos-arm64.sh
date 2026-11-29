#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
software_root="$(cd "${script_dir}/.." && pwd)"

if [[ $# -lt 1 ]]; then
  echo "Usage: packaged-rscript-macos-arm64.sh script.R [arguments ...]" >&2
  exit 1
fi

exec /bin/sh "${script_dir}/run-macos-r.sh" "${software_root}/packaging/runtime/macos-arm64" bundled "$@"
