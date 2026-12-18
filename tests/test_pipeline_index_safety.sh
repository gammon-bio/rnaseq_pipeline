#!/usr/bin/env bash
# Tests that salmon_pipeline.sh never deletes an index built by another Salmon version,
# and still rebuilds its own no-decoy index. Uses stub tools in a temp copy; no real data.
# Usage: bash tests/test_pipeline_index_safety.sh
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TMP="$(mktemp -d)"
trap 'rm -rf "${TMP}"' EXIT
V="$(sed -n 's/^SALMON_VERSION="\(.*\)"/\1/p' "${REPO}/salmon_pipeline.sh")"
P="${TMP}/repo"; BIN="${TMP}/bin"; IDX="${P}/salmon_index_${V}"
mkdir -p "${P}/scripts" "${P}/data/references/fa" "${P}/data/fastq" "${P}/out/trimmed" "${BIN}"
cp "${REPO}/salmon_pipeline.sh" "${P}/"; cp "${REPO}/scripts/check_salmon_index.sh" "${P}/scripts/"
touch "${P}/data/references/fa/gentrome.fa.gz" "${P}/data/references/fa/decoys.txt"
touch "${P}/out/trimmed/s_R1_trimmed.fastq.gz" "${P}/out/trimmed/s_R2_trimmed.fastq.gz"
cat > "${BIN}/salmon" <<STUB
#!/usr/bin/env bash
if [[ "\$1" == "--version" ]]; then echo "salmon ${V}"; exit 0; fi
if [[ "\$1" == "index" ]]; then
  while [[ \$# -gt 0 ]]; do if [[ "\$1" == "-i" ]]; then d="\$2"; fi; shift; done
  mkdir -p "\$d"; printf '{"salmon_version": "${V}", "num_decoys": 61}\n' > "\$d/info.json"
fi
STUB
for t in fastp fastqc multiqc; do printf '#!/bin/sh\nexit 0\n' > "${BIN}/${t}"; done
chmod +x "${BIN}"/*

fails=0
check() { if eval "$2"; then echo "PASS $1"; else echo "FAIL $1"; fails=$((fails + 1)); fi; }
run() { env PATH="${BIN}:/usr/bin:/bin" bash "${P}/salmon_pipeline.sh" "$1" > "${TMP}/log" 2>&1; rc=$?; }
reset() { rm -rf "${IDX}"; mkdir -p "${IDX}"; touch "${IDX}/keep"; }

for mode in all salmon; do
  reset; printf '{"num_decoys": 0}\n' > "${IDX}/info.json"; printf '{"salmonVersion": "1.11.4"}\n' > "${IDX}/versionInfo.json"
  run "${mode}"; check "${mode}: 1.x index refused and kept" '[[ $rc -ne 0 && -e "${IDX}/keep" ]] && grep -q 1.11.4 "${TMP}/log"'
  reset; printf '{"salmon_version": "2.9.0", "num_decoys": 0}\n' > "${IDX}/info.json"
  run "${mode}"; check "${mode}: other 2.x index refused and kept" '[[ $rc -ne 0 && -e "${IDX}/keep" ]]'
done
reset; printf '{"salmon_version": "%s", "num_decoys": 61}\n' "${V}" > "${IDX}/info.json"
run salmon; check "matching decoy index reused" '[[ $rc -eq 0 && -e "${IDX}/keep" ]]'
reset; printf '{"salmon_version": "%s", "num_decoys": 0}\n' "${V}" > "${IDX}/info.json"
run salmon; check "own no-decoy index rebuilt with decoys" '[[ $rc -eq 0 && ! -e "${IDX}/keep" ]] && grep -q "61" "${IDX}/info.json"'

if [[ "${fails}" -gt 0 ]]; then tail -n 15 "${TMP}/log"; echo "${fails} test(s) failed"; exit 1; fi
echo "All salmon_pipeline.sh index-safety tests passed"
