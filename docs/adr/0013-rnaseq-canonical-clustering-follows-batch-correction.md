# ADR 0013: RNA-seq display values and clustering are batch-corrected when the correction protects the clustering group

**Status:** Accepted.

## Context

`modes.rna.batch_correction` corrects the display matrices
(`compute_rna_batch_correction()`); the DE model, its input and its statistics
never see the corrected values. Until now the corrected values were an
exploratory side view: the payload's expression, PCA and clustering, the Excel
clustering columns and the cluster-based ORA all used the uncorrected values,
and a second clustering of the corrected matrix was shown next to them.

The original RNA-seq analysis (`Neat_RNA-Seq_1.0.Rmd`) replaces the analysis
matrix with the corrected one when a correction succeeds, so every
clustering-derived result describes corrected values. Proteomics already makes
its corrected values canonical for display and records it in the Shiny payload
with `batch_qc$qc_keys_corrected = TRUE` and a `batch_qc$uncorrected` side.

The correction keeps one column in its design, the group the DE compares.
Clustering summarizes by `clustering$group_col`, which may be another column,
and `classify_rna_clustering_group()` decides how that column relates to what
the correction kept.

## Decision

1. **One decision.** The corrected values are canonical when a correction ran
   and either clustering is disabled or the clustering group is protected:
   the `same` column as the kept group, or `determined_by_kept_group`.
   `resolve_rna_batch_canonical()` decides it once, inside
   `compute_rna_batch_correction()`, and records it (`canonical`,
   `clustering_relation`) in `batch_correction.tsv`.
2. **One selector.** `select_rna_canonical()` is the only place a consumer is
   switched to corrected values. It picks `rna_pre_canonical` (`rna_pre` with
   the corrected analysis matrix) and the corrected QC objects
   (`rna_qc_corrected_obj`, built from the corrected QC matrix). The canonical
   clustering runs on `rna_pre_canonical`, so the cluster-based ORA, the
   payload's `clust_*` keys and, where the hierarchical step gives the Excel its
   clustering order, the Excel clustering and z-score columns follow it.
3. **Follow proteomics in the payload.** When canonical, the payload's
   `expr_norm`, `de_expr_norm`, `expr_long`, `pca_*`, `samples_hm` and
   `clust_*` are corrected, `batch_qc$qc_keys_corrected` is `TRUE`, and the
   uncorrected side is in `batch_qc$uncorrected`. No new key or field.
4. **Unprotected groups are not clustered on corrected values.** For
   `not_protected`, `batch_column` and `confounded_with_batch`, everything stays
   uncorrected, the correction warns, the corrected values are not clustered,
   and the report says why. The before/after QC is still shown.
5. **What does not change.** DE (model, input, statistics, gene selection),
   the count-based gating of binary patterns (`expr_filt`), GSEA, the Excel
   `.norm` and `Mean.*` columns (DESeq2-normalized counts) and the report's QC
   figures and fact sheet keep the uncorrected values. When a correction ran,
   the report and the fact sheet say so.
6. **Comparison.** When canonical, the uncorrected values are clustered too,
   into `Uncorrected_comparison/Clustering`, with a table of both assignments.
7. **Labels follow what ran.** Titles and report headings come from
   `rna_clustering_title_tag()`, reading the record: `— Batch-corrected` for
   the canonical corrected clustering, `— Uncorrected (comparison)` for the
   comparison, `— Uncorrected` when a correction ran but was not canonical,
   and the standard titles without a correction.

## Rationale

- Clusters, their z-scores and the views that show them should describe the
  same values, and when batch is corrected for those are the corrected ones.
- A clustering group the correction did not protect may have had part of its
  signal removed, so its clusters are not computed on corrected values.
- Reusing proteomics' `qc_keys_corrected` gives the app one rule for both omics.

## Alternatives considered

- **A separate payload flag for the clustering (`clust_keys_corrected`).**
  Rejected: a second flag for the same decision, and clustering and expression
  on different matrices in one payload.
- **Replace `rna_pre`, as the original analysis does.** Rejected: it would
  change the DE input.
- **Make the report's QC figures canonical too.** Rejected for now: it would
  change the QC files, the fact sheet and their wording; the report's
  before/after section already shows the corrected side.

## Consequences

- For runs whose correction protects the clustering group, clustering-derived
  results change: cluster numbers, Excel order and z-scores (where the
  hierarchical step ran), cluster ORA (and
  the omics bundle's cluster ORA, through `pathway_res`), and the payload's
  expression and PCA keys.
- In the Excel, `.zscore` columns no longer derive from the `.norm` columns
  next to them in those runs; the report says so. Without the hierarchical
  step the Excel has no clustering columns and its `.zscore` columns are
  computed from the filtered counts, as before this decision.
- The app's before/after PCA and sample-distance views must pick the other side
  by `qc_keys_corrected` and title the sides accordingly.
- Proteomics and the other omics are not affected.

## References

- `R/domain/rnaseq/04c_batch_correction.R`, `R/modules/rnaseq/01b_mod_batch_qc.R`,
  `R/modules/rnaseq/04b_mod_clustering_batch.R`, `R/pipeline/rnaseq/00_pipe_rnaseq.R`
- `docs/SHINY_PAYLOAD_HANDOFF.md`, section 3
- PR #424 (the earlier exploratory corrected clustering), PR #564
