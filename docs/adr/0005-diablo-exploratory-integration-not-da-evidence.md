# ADR 0005: DIABLO is exploratory integration, not differential-abundance evidence

**Status:** Accepted.

## Context

DIABLO (`run_diablo_integration()`, legacy route and bundle mode) fits a
non-sparse `mixOmics::block.plsda`: every feature of every layer receives a
loading, and the reported top features are the 50 with the largest absolute
loading per component and layer. The report and its commentary described this
as sparse, LASSO-like selection, read group separation as a reliable biomarker
panel, and read circos links as regulatory relationships.

WP4b (issue #490) asked whether DIABLO adds evidence that univariate
differential-abundance (DA) analysis does not: specifically, whether it can
recover weak but genuinely condition-associated features in one omics block by
borrowing from a strongly condition-associated block, beyond matched-size limma
ranking.

A synthetic simulation compared non-sparse `block.plsda` (comp-1 top-k by
|loading|), sparse `block.splsda` (fixed keepX = 10 per block) and limma
(moderated t, top-k at the same k), at design weights 0, 0.1 and 1, with n = 8
and n = 16 balanced samples and 20 replicates per setting.

- **Blocks:** an anchor block (500 features, 20 condition-associated with a
  1.5 SD class difference), a target block (100 features) and a third block
  without condition signal (200 features).
- **Target block:** 10 weak condition-associated features (±0.75 SD), 10
  condition-neutral features sharing a within-class latent factor with the
  anchor, 10 condition-neutral decoys and 70 noise features.
- **Scenarios** (each a separate set of simulated datasets on this block layout):
  - **W1:** the target's weak and neutral features share within-class covariance
    with the anchor.
  - **W2:** the same target data, without that cross-block covariance.
  - **W3:** as W1, but the target's weak features have no class effect.

Truth came from the data-generating mechanism. Results were evaluated on the
target block at a selection budget of 10.

## Decision

- DIABLO remains in the pipeline as an **exploratory, supervised** multi-omics
  integration method.
- Its loadings, top-feature tables, sample plots and cross-omics links describe
  multivariate structure and contributions to the fitted components. They are
  **not** evidence of differential abundance, statistical significance, causal
  or regulatory relationships, or validated biomarkers.
- Evidence for a condition effect comes from the per-omics DA results.
  User-facing text says so wherever it presents DIABLO output.
- The DIABLO model, its feature handling and its outputs are unchanged by this
  decision.

## Rationale

Key findings at n = 16, Top 10 in the target block:

- **Recovery of the 10 true weak features (W1).** Mean recovered: limma 4.50,
  non-sparse DIABLO (design 1) 3.16, sparse DIABLO (design 1) 3.40. The
  non-sparse value rests on 19 valid replicates (one fit excluded); the others
  on 20.
- **Effect of genuine cross-omics covariance.** Non-sparse DIABLO (design 1)
  recovered 0.74 more true features in W1 than in W2, 95% interval
  [0.18, 1.29], over 19 valid paired replicates. DIABLO can exploit real
  cross-omics covariance, but here that did not bring it to limma's recovery.
- **Selection of condition-neutral correlated features (W3).** Mean number of
  class-neutral, anchor-correlated features selected: limma 2.10, non-sparse
  DIABLO (design 1) 4.80, sparse DIABLO (design 1) 4.30. Strong cross-omics
  coupling increased the selection of features with no condition effect.

The intervals are exploratory and unadjusted for multiple comparisons. Separately, a supervised model fitted with
few samples and many features can separate the groups it was fitted on even
when there is no real difference, so visual separation cannot stand in for
predictive or biomarker evidence.

## Limitations

- The findings apply only to the simulated conditions: linear Gaussian data,
  one shared latent factor, the block sizes, effect sizes and sample sizes
  above, and the selection criterion evaluated (top 10 per block on
  component 1, fixed keepX for the sparse model). They are not general
  performance claims for DIABLO.
- The ratio of truly condition-associated to merely correlated features is
  fixed by the simulation; on real data it is unknown, so the net trade-off is
  unknown too.
- With 20 replicates per setting, small differences are not resolved. An
  interval that includes zero is not evidence of no effect.

## Alternatives considered

- **Treating high DIABLO loadings as DA or biomarker evidence:** rejected. The
  loadings are fitted to the labels, and the simulation showed both lower
  recovery than limma and more condition-neutral selections.
- **Switching production to sparse `block.splsda` with fixed keepX:** not
  adopted. It did not recover more weak features than limma under the tested
  conditions and also selected condition-neutral correlated features. (The
  separate stability analysis in `11_stability_analysis.R` already uses
  `block.splsda`; this decision does not change it.)

## Consequences

- Report and commentary text describe the model as non-sparse `block.plsda`,
  rank top features explicitly by loading, describe circos links as
  component-derived associations, and point to the per-omics DA results for
  condition effects. The existing caveat on DIABLO loadings enrichment stays.
- Model fitting, feature handling, design matrices, cross-validation and
  exported files are unchanged; no numerical result changes.
- Any future claim that DIABLO output supports DA or biomarker conclusions
  needs new evidence and a new ADR.

## References

- Issue #490 (WP4b).
- Full-run evidence: `summary_weak_tables.md` from the WP4b weak-signal
  simulation, kept outside this repository with the POC scripts.
- `R/domain/multiomics/04_integration_diablo.R` (`run_diablo_integration()`,
  `extract_diablo_top_features()`), `R/domain/multiomics/11_stability_analysis.R`,
  `R/domain/multiomics/report_template_multiomics.Rmd`,
  `R/domain/multiomics/13_commentary.R`, `R/domain/multiomics/13b_commentary_fallbacks.R`.
