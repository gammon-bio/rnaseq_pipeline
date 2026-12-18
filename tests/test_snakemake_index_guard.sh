#!/usr/bin/env bash
# Tests the load-time Salmon index version guard in workflow/rules/common.smk via
# Snakemake dry-runs against small fake index directories (passed with --config,
# so nothing is written inside the repo). Needs `snakemake` on PATH and the
# placeholder inputs that the CI dry-run creates (data/fastq, references).
# Usage: bash tests/test_snakemake_index_guard.sh
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "${REPO}"
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT
WANT="$(sed -n 's/^[[:space:]]*-[[:space:]]*salmon[[:space:]]*=\{1,2\}[[:space:]]*\([0-9][^[:space:]#]*\).*/\1/p' workflow/envs/salmon.yaml | head -n 1)"
echo "pinned salmon: ${WANT}"

fails=0
run() {  # run <expect: pass|fail> <label> <index_dir> [grep_pattern] [extra_config]
  local expect="$1" label="$2" idx="$3" pat="${4:-}" extra="${5:-}" out rc
  out="$(snakemake -n all --configfile config/config.test.yaml --config "salmon_index=${idx}" ${extra:+"${extra}"} 2>&1)"; rc=$?
  if [[ "${expect}" == pass && "${rc}" -ne 0 ]] || [[ "${expect}" == fail && "${rc}" -eq 0 ]]; then
    echo "FAIL ${label}: exit ${rc}"; echo "${out}" | tail -n 15 | sed 's/^/    /'; fails=$((fails + 1)); return
  fi
  if [[ -n "${pat}" ]] && ! grep -q -- "${pat}" <<<"${out}"; then
    echo "FAIL ${label}: output lacks '${pat}'"; echo "${out}" | tail -n 15 | sed 's/^/    /'; fails=$((fails + 1)); return
  fi
  echo "PASS ${label} (exit ${rc})"
}

run pass "missing index (rule will build it)" "${TMP}/absent" "salmon_index"

mkdir -p "${TMP}/match"
printf '{"index_version": 3, "salmon_version": "%s"}\n' "${WANT}" > "${TMP}/match/info.json"
run pass "matching index" "${TMP}/match"

mkdir -p "${TMP}/v1"
printf '{"indexVersion": 6, "salmonVersion": "1.11.4"}\n' > "${TMP}/v1/versionInfo.json"
run fail "1.x index" "${TMP}/v1" "found:   1.11.4"

mkdir -p "${TMP}/nometa"
run fail "index with no metadata" "${TMP}/nometa" "unreadable"

# Existing quantifications from another Salmon version: warn, but still load.
mkdir -p "${TMP}/out/salmon/s1/aux_info"
touch "${TMP}/out/salmon/s1/quant.sf"
printf '{"salmon_version": "1.11.4"}\n' > "${TMP}/out/salmon/s1/aux_info/meta_info.json"
run pass "stale quant warning" "${TMP}/absent" "1 by salmon 1.11.4" "out_dir=${TMP}/out"
printf '{"salmon_version": ["1.11.4"]}\n' > "${TMP}/out/salmon/s1/aux_info/meta_info.json"
run pass "stale quant, malformed version" "${TMP}/absent" "unknown version" "out_dir=${TMP}/out"
rm "${TMP}/out/salmon/s1/aux_info/meta_info.json"
run pass "stale quant, no metadata" "${TMP}/absent" "unknown version" "out_dir=${TMP}/out"

if [[ "${fails}" -gt 0 ]]; then echo "${fails} test(s) failed"; exit 1; fi
echo "All Snakemake index-guard tests passed"
