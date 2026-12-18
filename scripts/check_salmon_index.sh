#!/usr/bin/env bash
# Check that a Salmon index was built by the same Salmon version that is on PATH.
#
# Usage: bash scripts/check_salmon_index.sh <index_dir>
#
# Salmon 2.x cannot read 1.x indexes, and an index built by a different 2.x
# release may be refused or misread, so the match must be exact.
#   2.x index: info.json        -> "salmon_version": "X.Y.Z"
#   1.x index: versionInfo.json -> "salmonVersion": "X.Y.Z"
# Plain bash + grep/sed only (the bioconda salmon env has no python).
#
# Exit codes: 0 = versions match; 1 = mismatch or unreadable index version;
#             2 = usage error, missing directory, or no salmon on PATH.
set -euo pipefail

if [[ $# -ne 1 ]]; then
  echo "Usage: $0 <index_dir>" >&2
  exit 2
fi
INDEX_DIR="$1"

if [[ ! -d "${INDEX_DIR}" ]]; then
  echo "ERROR: Salmon index directory not found: ${INDEX_DIR}" >&2
  exit 2
fi

if ! command -v salmon >/dev/null 2>&1; then
  echo "ERROR: no 'salmon' on PATH; activate the pipeline environment first." >&2
  exit 2
fi

# `salmon --version` prints "salmon X.Y.Z"
SALMON_VER="$(salmon --version 2>&1 | sed -n 's/^salmon[[:space:]]\{1,\}\([0-9][0-9A-Za-z.+-]*\).*/\1/p' | head -n 1)"
if [[ -z "${SALMON_VER}" ]]; then
  echo "ERROR: could not parse the output of 'salmon --version'." >&2
  exit 2
fi

# Extract the string value of a JSON key from a flat JSON file (first match).
json_string() {
  local key="$1" file="$2"
  [[ -f "${file}" ]] || return 0
  tr '\r\n' '  ' < "${file}" 2>/dev/null \
    | grep -o "\"${key}\"[[:space:]]*:[[:space:]]*\"[^\"]*\"" \
    | head -n 1 | sed 's/.*:[[:space:]]*"\([^"]*\)"$/\1/' || true
}

INDEX_VER="$(json_string salmon_version "${INDEX_DIR}/info.json")"
if [[ -z "${INDEX_VER}" ]]; then
  INDEX_VER="$(json_string salmonVersion "${INDEX_DIR}/versionInfo.json")"
fi

FIX="Fix: use the Salmon version pinned in workflow/envs/salmon.yaml (Snakemake: run with --sdm conda) together with an index built by that same version. To build one: salmon index -t <ref> [-d decoys.txt] -i <new_dir> -k 31 -p <threads>. Do not overwrite or delete the old index in place."

if [[ -z "${INDEX_VER}" ]]; then
  echo "ERROR: cannot read the Salmon version that built ${INDEX_DIR}" >&2
  echo "  (no \"salmon_version\" in info.json and no \"salmonVersion\" in versionInfo.json)." >&2
  echo "  salmon on PATH: ${SALMON_VER}" >&2
  echo "  ${FIX}" >&2
  exit 1
fi

if [[ "${INDEX_VER}" != "${SALMON_VER}" ]]; then
  echo "ERROR: Salmon index/version mismatch." >&2
  echo "  index:          ${INDEX_DIR}" >&2
  echo "  built by:       salmon ${INDEX_VER}" >&2
  echo "  salmon on PATH: ${SALMON_VER}" >&2
  echo "  ${FIX}" >&2
  exit 1
fi

echo "Salmon index OK: ${INDEX_DIR} (built by salmon ${INDEX_VER}, matches salmon on PATH)"
