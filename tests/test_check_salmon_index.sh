#!/usr/bin/env bash
# Tests for scripts/check_salmon_index.sh using small fake index directories.
# Needs a `salmon` on PATH (any version); fixtures are built relative to it.
# Usage: bash tests/test_check_salmon_index.sh
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
GUARD="${REPO}/scripts/check_salmon_index.sh"
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT

HAVE="$(salmon --version 2>&1 | awk '/^salmon /{print $2; exit}')"
if [[ -z "${HAVE}" ]]; then
  echo "SKIP/FAIL: no salmon on PATH" >&2
  exit 1
fi
echo "salmon on PATH: ${HAVE}"

fails=0
expect() {  # expect <exit_code> <grep_pattern|-> <label> <index_dir>
  local want="$1" pat="$2" label="$3" dir="$4" out rc
  out="$(bash "${GUARD}" "${dir}" 2>&1)"; rc=$?
  if [[ "${rc}" -ne "${want}" ]]; then
    echo "FAIL ${label}: exit ${rc}, expected ${want}"; echo "${out}" | sed 's/^/    /'; fails=$((fails + 1)); return
  fi
  if [[ "${pat}" != "-" ]] && ! grep -q -- "${pat}" <<<"${out}"; then
    echo "FAIL ${label}: output lacks '${pat}'"; echo "${out}" | sed 's/^/    /'; fails=$((fails + 1)); return
  fi
  echo "PASS ${label} (exit ${rc})"
}

# 1) matching 2.x index (info.json written like salmon 2.x does)
mkdir -p "${TMP}/match"
printf '{\n  "k": 31,\n  "num_decoys": 0,\n  "index_version": 3,\n  "salmon_version": "%s"\n}\n' "${HAVE}" > "${TMP}/match/info.json"
expect 0 "Salmon index OK" "matching index" "${TMP}/match"

# 2) 1.x index: versionInfo.json + 1.x-style info.json without salmon_version
mkdir -p "${TMP}/v1"
printf '{\n    "indexVersion": 6,\n    "salmonVersion": "1.11.4"\n}\n' > "${TMP}/v1/versionInfo.json"
printf '{\n    "index_version": 4,\n    "num_decoys": 0\n}\n' > "${TMP}/v1/info.json"
expect 1 "built by:       salmon 1.11.4" "1.x index" "${TMP}/v1"

# 3) another 2.x release
mkdir -p "${TMP}/other2"
printf '{"index_version": 3, "salmon_version": "2.9.0"}\n' > "${TMP}/other2/info.json"
expect 1 "built by:       salmon 2.9.0" "other 2.x index" "${TMP}/other2"

# 4) index directory with no version metadata
mkdir -p "${TMP}/nometa"
touch "${TMP}/nometa/refseq.bin"
expect 1 "cannot read the Salmon version" "index with no metadata" "${TMP}/nometa"

# 5) info.json present but without a version key
mkdir -p "${TMP}/nokey"
printf '{"k": 31}\n' > "${TMP}/nokey/info.json"
expect 1 "cannot read the Salmon version" "info.json without version" "${TMP}/nokey"

# version split over lines is still valid JSON
mkdir -p "${TMP}/split"
printf '{"salmon_version":\n  "%s"}\n' "${HAVE}" > "${TMP}/split/info.json"
expect 0 "Salmon index OK" "version on its own line" "${TMP}/split"

# 6) missing directory
expect 2 "not found" "missing directory" "${TMP}/does_not_exist"

# 7) usage error
out="$(bash "${GUARD}" 2>&1)"; rc=$?
if [[ "${rc}" -eq 2 ]]; then echo "PASS no argument (exit 2)"; else echo "FAIL no argument: exit ${rc}"; fails=$((fails + 1)); fi

if [[ "${fails}" -gt 0 ]]; then
  echo "${fails} test(s) failed"; exit 1
fi
echo "All check_salmon_index.sh tests passed"
