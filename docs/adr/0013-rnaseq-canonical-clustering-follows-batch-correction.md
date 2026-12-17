# ADR 0013: RNA-seq clustering is canonical on the batch-corrected matrix when the correction protects the clustering group

**Status:** Accepted. Implemented in two steps: the Shiny payload field
`batch_qc$clust_keys_corrected` first (always `FALSE`), then the promotion
itself, once the app reads that field.

## Context

`modes.rna.batch_correction` corrects the display matrices
(`compute_rna_batch_correction()`); the DE model, its input and its statistics
never see the corrected values. The clustering of the corrected matrix was
added next to the uncorrected one as an interim, exploratory view
(`mod_rnaseq_clustering_batch_corr()`): the uncorrected clustering stayed
behind the Excel order, the cluster-based ORA and the Shiny payload, and the
corrected R object was discarded once its files were written.

The original RNA-seq analysis (`Neat_RNA-Seq_1.0.Rmd`) replaces the analysis
matrix with the corrected one when a correction succeeds, so every
clustering-derived result describes corrected values. When batch is a real
nuisance in the design, clusters of uncorrected values partly describe batch.

The correction keeps one column in its design, the group the DE compares.
Clustering summarizes by `clustering$group_col`, which may be another column,
and `classify_rna_clustering_group()` already decides how that column relates
to what the correction kept.

## Decision

1. **Canonical rule.** The clustering of the corrected matrix is the
   canonical clustering when a correction ran, the clustering of it
   completed, and the clustering group is `same` as the kept group or
   `determined_by_kept_group`. Otherwise the uncorrected clustering is
   canonical, as before.
2. **Unprotected groups are not clustered on corrected values.** For
   `not_protected` (identifiable next to batch, but not in the correction's
   model), and as before for `batch_column` and `confounded_with_batch`, the
   corrected clustering is skipped, not shown as a comparison, and the report
   says why. The uncorrected clustering is labelled `Uncorrected`.
3. **One rule, one selector.** `classify_rna_clustering_group()` is the only
   place the rule is decided; it is written to the runtime record
   (`clustering_batch_correction.tsv`). One target, `rna_clustering_obj`,
   selects the canonical result from that record. Every consumer reads
   `rna_clustering_obj` and none re-derives the choice: hierarchical,
   partition and binary-pattern results, the cluster-based ORA, the Excel
   clustering columns, order and z-scores, and the Shiny `clust_*` keys.
   The uncorrected clustering is kept as the comparison when the corrected one
   is canonical.
4. **What does not change.** DE (model, input, statistics), the DE gene
   selection, the count-based gating of binary patterns (`expr_filt`) and GSEA
   read `rna_pre` and are unchanged. Without a correction, the outputs are
   those of the uncorrected clustering, as before.
5. **Excel.** `<sample>.norm` and `Mean.*` stay the DESeq2-normalized counts.
   The clustering columns and `<sample>.zscore` follow the canonical
   clustering; the column descriptions say which matrix they come from. The
   corrected matrix is not added to the workbook; it is exported on its own.
6. **Labels follow what ran.** Clustering plot titles and report headings come
   from one labelling helper that reads the runtime record:
   `— Batch-corrected (<method>)` for the canonical corrected clustering,
   `— Uncorrected (comparison)` for the uncorrected one next to it,
   `— Uncorrected` when a correction ran but its clustering was skipped, and
   the existing titles when no correction ran.
7. **Shiny.** `batch_qc$clust_keys_corrected` tells the app which matrix the
   clustering keys belong to (`batch_qc$corrected$expr_norm` when `TRUE`).
   The canonical `expr_norm` stays uncorrected; no matrix is added. The
   promotion is enabled only once the app reads the field.
8. **File tracking.** The corrected clustering is an object target; its files
   are a separate `format = "file"` target derived from it, so a deleted
   output file is still rewritten.

## Rationale

- Clusters should describe the expression values a reader sees them with, and
  when batch is corrected for, those are the corrected ones.
- A clustering group the correction did not protect may have had part of its
  signal removed. Showing clusters of such values, even as a comparison,
  invites reading them as the result.
- One decision in one place keeps the Excel, the enrichment, the report and
  the app from disagreeing about which clustering they show.

## Alternatives considered

- **Keep the uncorrected clustering canonical** (the interim state). Leaves
  the clusters describing batch where batch matters.
- **Promote for `not_protected` as well.** Rejected for the reason above.
- **Show `not_protected` as a comparison only.** Rejected: a comparison of
  values whose group signal may be altered is still read as a result.
- **Replace `rna_pre$expr_work`, as the original analysis does.** Rejected:
  it would also change the DE input.

## Consequences

- With a correction that protects the clustering group, clustering-derived
  results change for such runs: cluster numbers, Excel order and z-scores,
  cluster ORA, and the omics bundle's cluster ORA (through `pathway_res`).
- In the Excel, `.zscore` columns no longer derive from the `.norm` columns
  next to them when the corrected clustering is canonical; the descriptions
  say so.
- The app must pick the expression matrix by `clust_keys_corrected`.
- Proteomics and the other omics are not affected.

## References

- `R/domain/rnaseq/04c_batch_correction.R` (`classify_rna_clustering_group()`,
  `rna_batch_clustering_record()`)
- `R/modules/rnaseq/04b_mod_clustering_batch.R`
- `R/pipeline/rnaseq/00_pipe_rnaseq.R`
- `docs/SHINY_PAYLOAD_HANDOFF.md`, section 3 (`clust_keys_corrected`)
- PR #424 (the interim corrected clustering)
