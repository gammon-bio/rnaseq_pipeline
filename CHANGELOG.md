# Changelog

## 2026-12-15

- Added opt-in two-timepoint Wald comparisons and a one-degree-of-freedom interaction LRT. The single-result configuration remains the default.
- Added a 12-sample example, isolated FASTQ and output paths, offline contrast checks and Snakemake dry-run coverage.
- Verified contrast signs, reversed references, malformed layouts, default and example workflow plans, and mock report/volcano rendering. No DESeq2 model was fitted. The example needs real sample IDs and reference paths before analysis.

- Audited the completed first run with independent count import, alternative DESeq2 model coding, and threshold checks. Audit scripts and evidence are stored with the local run outputs.

## 2026-12-17

- Fixed the interaction LRT for designs with 7 or more samples per cell. It used `nbinomLRT()` on the fitted object, which ignores DESeq2's outlier-replaced counts: affected genes lost their p-value and could report a wrong fold change. It now runs the full `DESeq(test = "LRT")` pipeline. Results with fewer than 7 samples per cell are unchanged.
- Reworded the interaction volcano legend. The sign shows whether the log2 fold change is higher or lower at the second timepoint, not whether the effect is larger or smaller.
- Added `tests/timecourse_deseq2.R`, which fits real DESeq2 models on simulated counts and compares all three result tables with independently coded fits.
- Noted: PCA ellipses need at least 4 samples per group (was 3). This also applies to the default single-result mode.
