# ADR 0007: Lipidomics group analyses use biological samples only; fold changes describe normalized data

**Status:** Accepted.

## Context

Lipidomics was wired into the main targets plan in this change. Two questions
had to be settled once, because several stages answer them:

- **Which samples are compared.** Pooled QC, QC and blank samples are useful in
  normalization and in the QC diagnostics. Left in the analysis, a pool becomes
  an extra level of the limma design (its small variance moves the pooled
  residual variance) and an extra class in PLS-DA and Random Forest. Before
  this change the only protection was removing pools when the data was loaded,
  which also removed them from the QC plots.
- **What a fold change is.** Differential analysis tested the normalized,
  transformed matrix, but reported fold changes as ratios of raw `expr_filt`
  means: not sample-normalized, and still holding the zeros and NAs that the
  missing-value policy replaces. A loading difference between groups then shows
  up in the fold change while the p-value has it removed.

## Decision

1. **One biological view.** `lipid_biological_pre()` restricts the preprocessed
   object to biological samples, and the plan exposes it as `lipid_pre_bio`.
   Every stage that compares or models the experimental groups reads it:
   differential analysis, clustering, feature selection, class analysis,
   PERMANOVA, biomarker, pathway, final results and the report. The QC
   diagnostics keep `lipid_pre`, with every sample.
2. **One rule for "biological".** The mask is `is_biological_sample()`, the
   rule metabolomics differential abundance already applies through
   `filter_to_biological()`. Lipidomics does not define its own.
3. **Scaling follows the analysed samples.** Feature scaling is recomputed on
   the biological samples, from the unscaled matrix.
4. **Fold changes are in log2 units and describe normalized data.** With limma
   on a log2 transform it is the model coefficient. In every other case it is
   log2 of the ratio of group mean normalized intensities (`expr_norm_lin`).
   `de_res$fold_change_from` records which, and the report states it.
5. **Sums use normalized linear intensities.** Class, category and chain totals
   are summed from `expr_norm_lin`.

## Rationale

A single view fixes the sample set in one place instead of in each module, so a
new analysis cannot forget it. Reusing the metabolomics rule keeps one
definition of a technical sample across both modes. A fold change taken from
the matrix that was tested cannot disagree with its p-value about what was
normalized.

## Alternatives considered

- **Remove pools at load only** (the previous behaviour). Simple, but the QC
  plots then never show the pools.
- **A lipidomics copy of the metabolomics engines with its own sample rule and
  fold-change code** (PR #496). Rejected: it forked functions that main had
  since improved, and kept two definitions of the same statistics.
- **Mean difference on the tested matrix, converted to log2** (PR #496). Equal
  to the limma coefficient for a log2 transform; for log10 or glog10 it needs a
  unit conversion that glog10 does not have exactly. The ratio of normalized
  means needs none.

## Consequences

- The missingness filter counts biological groups only, so a lipid seen only in
  the pools is dropped.
- Excel and the report list biological samples only; pools appear in the QC
  outputs and the pool CV.
- Paired designs, BioPAN, functional lipid indices, enzyme mapping and the
  retention-time model from PR #496 are not part of this decision and are
  tracked separately.

## References

- PR #496 (Ifat Gavish-Abramovich), where `lipid_pre_bio` and the normalized
  linear matrix were first proposed.
- `R/domain/lipidomics/02b_bio_samples.R`, `R/domain/lipidomics/03_differential.R`,
  `R/pipeline/lipidomics/00_pipe_lipidomics.R`.
