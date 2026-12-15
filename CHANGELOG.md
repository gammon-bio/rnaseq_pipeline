# Changelog

## 2026-12-15 -- Salmon 2.13.0

- Salmon pinned to exactly 2.13.0 in `workflow/envs/salmon.yaml`, `environment.yml` and the
  `conda create` in `salmon_pipeline.sh` (was 1.11.x). Salmon 1.11.x/1.12.x could discard reads
  when the index contained genome decoys, mostly from minus-strand genes; 2.13.0 does not.
- Index paths now carry the Salmon version: `salmon_index_2.13.0` (default config and
  `salmon_pipeline.sh`) and `resources/salmon_index_2.13.0_gse52778_cdna` (test config).
  `.gitignore` ignores every `salmon_index*` path.
- Index version guard: the workflow refuses at load an existing index built by any Salmon version
  other than the pin; `scripts/check_salmon_index.sh` re-checks the index against the `salmon` on
  PATH before quantifying (Snakemake `salmon_quant`, and `salmon_pipeline.sh` before trimming and
  before quant). `salmon_pipeline.sh` also stops if the `salmon` on PATH is not the pinned version,
  and its no-decoy rebuild can only delete an index built by the pinned version.
- The workflow warns at load when the output folder holds samples quantified by another Salmon
  version. They are not requantified automatically; use a new `out_dir` or `--forcerun salmon_quant`.
- `--validateMappings` removed from the quant flags (no effect in 2.x). `-l A` and `--gcBias` kept.
- New `scripts/check_decoy_regression.py`: per-gene reads from the same sample quantified with and
  without decoys; nonzero exit when a gene is out of tolerance, missing, or has no reads.
- CI asserts the installed Salmon equals the pin and tests both guard layers with fake index
  directories and the regression script with unit tests.
- Migration: 1.x indexes cannot be read by 2.x; build a new index. Results from decoy-aware
  1.11.x/1.12.x runs should be requantified.
