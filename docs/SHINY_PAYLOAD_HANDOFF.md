# Shiny payload: contract and handoff (v2.0)

> **Status: for review by the app owner.**
> This document describes what the `multiomics-core` pipeline **emits**. It was
> written without access to the app code, so nothing here has been checked
> against what the app actually reads. Section 8 lists the questions that only
> the app owner can answer.

For contributors extending the payload, see the [developer quickstart](developer_quickstart.md#example-adding-a-batch-correction-plot). App-side behavior still needs validation by the app owner.

## Quick start

1. Load the file for your omics and check `payload$payload_source` and
   `payload$payload_version` (`"2.0"`); file names are in section 1.
2. **Canonical keys** (section 3) are always in the list, `NULL` when they do not
   apply. Use `is.null()`. **Extension keys** (section 5) exist only for
   metabolomics; treat missing as `NULL`. Payloads from older runs lack the keys
   added later (section 7).
3. Three things differ by omics: what `expr_norm` is (4.1), what `de_final_table`
   contains (4.2), and how per-contrast columns in `de_stats` are named (4.3).
   Use `contrasts` and `de_summary` for the contrast list instead of parsing
   column names (except proteomics without a contrasts file, see 4.3).
4. `de_final_table` is a clean data.frame in all three omics.
5. What changed compared with earlier payloads: section 7. What we need from
   you: section 8.
6. Lipidomics (`payload_source == "lipidomics"`) follows the same contract with
   its own extension keys; everything specific to it is in section 9.

## 1. What you receive

Each omics run writes one RDS file next to its other outputs, named
`shiny_payload_<omics>_<run_name>.rds`, where `<omics>` is `rnaseq`,
`proteomics`, `metabolomics` or `lipidomics` and `<run_name>` is the run directory name
without its `Results_` prefix (project name and analysis round):

```r
payload <- readRDS("shiny_payload_metabolomics_My_Project_A07.rds")
payload$payload_source   # "rnaseq" | "proteomics" | "metabolomics" | "lipidomics"
payload$payload_version  # "2.0"
```

The payload is a named list. The contract is defined in code by
`get_payload_key_definitions()` in `R/core/07_shiny_contract.R`; the builders are
`build_shiny_payload_{rnaseq,proteomics,metabolomics}()`.

**R packages needed to load and draw the objects:** `ggplot2` (plus `ggrepel` for
the mummichog plots), `plotly` (`pca_3d`), `pheatmap`/`grid` (heatmaps), and
`limma` or `DESeq2` if you use `de_model`. Plots are stored as R objects, so it
is worth testing that they print in the app's environment (see section 8).

## 2. Conventions

- All keys are `snake_case`.
- **Canonical keys** (section 3) are always present in the list. When a key does
  not apply, or the step that produces it did not run, its value is `NULL`.
  `is.null(payload$key)` is the test to use.
- **Extension keys** (section 5) are specific to one omics. Treat a missing
  extension key and an extension key that is `NULL` the same way: not applicable.
- Payloads written by older pipeline versions do not contain keys added later
  (see section 7). Read every optional key defensively.
- The pipeline validates payloads with `assert_shiny_payload_contract()`, but
  only as warnings, not errors. A payload can therefore be written even when it
  deviates from the contract.
- Feature IDs are row names of `expr_raw`, `expr_norm` and `feature_annot`.
  Sample IDs are column names of the matrices and row names of `sample_meta`.

## 3. Canonical keys (all omics)

`Req` = the pipeline treats a `NULL` value as a contract violation.

### Execution info and metadata

| Key | Type | Req | Notes |
|---|---|---|---|
| `payload_version` | character | yes | `"2.0"` |
| `payload_created_at` | POSIXct | yes | |
| `payload_source` | character | yes | omics identifier |
| `sample_meta` | data.frame | yes | row names = sample IDs, matching `colnames(expr_norm)` |
| `feature_annot` | data.frame | no | row names = feature IDs; the ID column is **not** in the body. Every annotation column of the feature table flows through. Index by `rownames(feature_annot)`. |
| `contrasts` | data.frame | no | one row per contrast, with a `Contrast_name` column. `NULL` if no contrasts were supplied; this includes proteomics runs without a contrasts file, see 4.3. |

### Expression

| Key | Type | Req | Notes |
|---|---|---|---|
| `expr_raw` | matrix | yes | filtered features x samples, **before** normalization; may contain `NA` |
| `expr_norm` | matrix | yes | features x samples, no `NA`. **What it is differs by omics**, see section 4. |
| `expr_long` | data.frame | no | long format of `expr_norm` joined with `sample_meta` (`feature_id`, `sample_id`, `value`, plus metadata columns). **In metabolomics it is built before the display fill (4.1), so it keeps `NA` where a value was missing while `expr_norm` has them filled.** |

### QC / PCA

| Key | Type | Notes |
|---|---|---|
| `pca_object` | prcomp | variance explained, loadings |
| `pca_scores` | data.frame | scores with sample metadata |
| `pca_3d` | plotly | 3-D PCA widget |
| `imp_hist_samp` | ggplot | imputation histogram (proteomics; not expected in metabolomics) |
| `samples_hm` | pheatmap | sample-distance heatmap. In metabolomics this is the version **without** QC samples. |
| `samples_hm_w_na` | pheatmap | sample-distance heatmap with NA (proteomics) |

### Differential analysis

| Key | Type | Notes |
|---|---|---|
| `de_model` | model | fitted model (DESeq2 `dds` for RNA-seq, limma fit for proteomics/metabolomics). Can be large. |
| `de_stats` | data.frame | full statistics, all features and contrasts. Contains `feature_id` and `pass_any_contrast`. Per-contrast column names differ by omics, see section 4. |
| `de_sig_stats` | data.frame | rows of `de_stats` with `pass_any_contrast == 1`. If nothing passes it is a zero-row data.frame in RNA-seq and metabolomics, and `NULL` in proteomics. |
| `de_expr_norm` | matrix | rows of `expr_norm` for the significant features (same scale as `expr_norm`) |
| `de_summary` | data.frame | per-contrast counts: `contrast`, `up`, `down`, `total` |
| `de_final_table` | data.frame | DE table for display, see section 4 |
| `all_final_xlsx`, `de_final_xlsx` | raw | bytes of `Final_results_ALL_P_*.xlsx` / `Final_results_DE_P_*.xlsx`. Write with `writeBin()` to round-trip. The workbook is a presentation layout (sample and annotation rows above the table), not a plain table. |

### Clustering

| Key | Type | Notes |
|---|---|---|
| `clust_partition` | integer (named) | cluster assignment per feature, as a named integer vector (names are feature IDs): from the partition clustering when it ran, otherwise the hierarchical tree cut at `k` |
| `clust_partition_order` | character | optional: feature IDs in the row order of the partition heatmap, top to bottom. `NULL` when partition clustering did not run. See below. |
| `clust_patterns` | list | binary clustering patterns |
| `clust_patterns_list` | character | labels of the binary patterns that have at least one feature (e.g. `"010"`) |
| `clust_heatmaps_by_pattern` | list | pheatmap objects per pattern |
| `clust_heatmap_hier` | list | hierarchical clustering: pheatmap result plus dendrogram data |
| `clust_heatmap_hier_fig` | gtable | drawable figure extracted from `clust_heatmap_hier` |
| `clust_heatmap_partition` | list | partition clustering heatmap |
| `clust_heatmap_partition_fig` | gtable | drawable figure extracted from `clust_heatmap_partition` |

#### `clust_partition_order`: the row order of the partition heatmap

The pipeline is the single source of this order (ADR 0015). The rows of
`clust_heatmap_partition_fig`, the per-cluster heatmap files and, where the
workbook has it, `Partition_Order` all follow it. Clusters come one after the
other by ascending number. Within a cluster, features follow a hierarchical
clustering of their values per sample (1 - Pearson correlation, Ward.D2).

`clust_partition` is not affected: it keeps its names, values and order, and
still lists every assigned feature.

| Case | In `clust_partition_order` |
|---|---|
| Zero or undefined variance (fewer than two observed values) | absent; the feature keeps its cluster in `clust_partition` |
| Missing values, correlations computable | present, at its place in the tree. Each correlation uses the samples both features were observed in, before any display fill |
| Cluster with one drawn feature | present once, at the cluster's place |
| Cluster with no drawn feature | the cluster is absent |
| Tree not computable (for example, two features with fewer than two samples in common) | the cluster's features are present in feature-ID order. Only the pipeline log says so |
| Partition clustering did not run | `NULL`, also when `clust_partition` holds the cut hierarchical tree |
| Older payload | the key is missing |

**Reading it.**

- Missing or `NULL`: keep the behaviour the app had before the key existed.
- Present: check it before use. It is valid when it is a non-empty character
  vector without `NA` or duplicates, every ID is in `names(clust_partition)`, and
  the clusters are contiguous and ascending. When it is not, show a warning and
  fall back to the earlier behaviour. The pipeline makes the same check
  (`find_partition_order_problems()`), but only warns, so an invalid value can
  reach the app.
- Valid: use it as is, and do not cluster the rows again. A feature of
  `clust_partition` that is absent from a valid order was left out on purpose;
  do not add it back.
- Subset it to the displayed matrix without reordering:

```r
ids <- payload[["clust_partition_order"]]
ids <- ids[ids %in% rownames(payload$de_expr_norm)]
mat <- payload$de_expr_norm[ids, , drop = FALSE]
```

  An ID can be absent from `de_expr_norm`: RNA-seq features listed in
  `de.manual_include` are clustered even when they are not significant.

Read both keys with `[[`. In a list without `clust_partition`,
`payload$clust_partition` would return `clust_partition_order` (partial
matching).

**The key guarantees the order of the features, not the values shown.** The
order is computed on the matrix the clustering ran on. `de_expr_norm` can differ
from it: in metabolomics and lipidomics, missing values are filled with the
feature's median for display, and in metabolomics the matrix can also hold
pooled-QC samples, which the clustering leaves out. Clustering `de_expr_norm`
again can therefore give another order.

### Configuration

| Key | Type | Notes |
|---|---|---|
| `padj_cutoff` | numeric | adjusted p-value threshold |
| `log_fc_cutoff` | numeric | log2 fold-change threshold (`log2` of the linear cutoff) |
| `norm_method` | character | RNA-seq/proteomics: the configured method. Metabolomics: `"<chosen_norm>/<transform>/<scaling>"`. |
| `group` | character | primary grouping variable (a column of `sample_meta`) |
| `color`, `shape` | character | aesthetic variables (columns of `sample_meta`); `color` can have several entries |

### Enrichment (RNA-seq only)

`enrichment` is a compact list (`available`, `gene_index`, `config`, `manifest`,
`ora`, `gsea`, `gsea_leading_edge`, `gsea_rankings`, `pathway_membership`) or
`NULL` when enrichment was not run. Genes are referenced by index into
`gene_index`; expression, `de_stats` and `feature_annot` are not duplicated in it.
The block is validated by `validate_enrichment_payload()`.

### Batch-correction QC (RNA-seq and proteomics)

`batch_qc` holds before/after batch-correction figures as R objects. It is
filled for **RNA-seq and proteomics**, when a correction actually ran; it is
`NULL` in runs without a correction, and `NULL` in metabolomics and lipidomics
whatever ran there. The two omics fill it from opposite sides, and
`qc_keys_corrected` says which: read it before using the block. RNA-seq is
described first; proteomics follows below.

**RNA-seq** (`modes.rna.batch_correction`): the figures of the HTML report's
"Batch Correction (exploratory)" section. `method`, `batch_cols` (character vector) and
`group_col` describe the correction that ran, from its runtime record.
`qc_keys_corrected` says whether this payload's canonical keys hold corrected
values. In RNA-seq it can be either (ADR 0013):

- `TRUE` when the correction ran and protects the clustering group (the
  clustering group is the group the correction kept, or determined by it), or
  ran with clustering disabled. Then, as in proteomics, `expr_norm`,
  `de_expr_norm`, `expr_long`, `pca_object`, `pca_scores`, `pca_3d`,
  `samples_hm` and every `clust_*` key hold **corrected** values, and so do the
  `order` and `<sample>.zscore` columns of `de_final_table` (present only when
  the hierarchical clustering ran, see 4.2). The uncorrected
  side is in `batch_qc$uncorrected` (`pca_object`, `pca_3d`, `expr_norm`), and
  the entries of `batch_qc$corrected` are `NULL`: no matrix is stored twice.
- `FALSE` when the correction ran but does not protect the clustering group.
  Every canonical key is uncorrected, as in a run without a correction, the
  corrected values were not clustered, and the corrected side is in
  `batch_qc$corrected` (below).

Whichever it is, `expr_raw` and the `<sample>.norm` and `Mean.*` columns of
`de_final_table` are uncorrected (filtered and DESeq2-normalized counts), and
the DE statistics never see corrected values. With `qc_keys_corrected` `TRUE`,
the `.zscore` columns therefore do not derive from the `.norm` columns next to
them; they are the z-scores of `expr_norm`. `de`
says how the differential analysis treated batch: `fitted` (`FALSE` for
pre-computed DE tables), `input` (`"uncorrected"`: the corrected values never
enter the RNA-seq DE) and `batch_covariate` (batch in the DE model, via
`batch_in_model`). `figures$pca` is a list with one entry per colour column of
the report panel (`column`, `label`, `uncorrected` and `corrected` ggplots).
Both sides of an entry are fitted on the same genes but separately, so their
axes are not comparable, and they are a different PCA from `pca_object` (other
genes, other variance percentages). `figures$samples_hm` (sample distances)
and `figures$top_de_hm` (top-DE z-scores) are pairs of pheatmap objects
(`uncorrected`, `corrected`); a pair is `NULL` unless both sides were drawn, as
in the report. The side the canonical keys hold is the same figure as the
canonical `samples_hm`. The ggplots do not carry the full `prcomp` object. Drawing the
objects needs ggplot2 4.x (the pipeline saves them with ggplot2 4.0) and
`grid`/`gtable` for the heatmaps.

`corrected` (with `qc_keys_corrected` `FALSE`) holds the batch-corrected
counterparts of three canonical keys, so the app can draw its views again from
corrected values with the same code: `pca_object` (prcomp, from the same call
as the canonical `pca_object`, on the corrected QC matrix), `pca_3d` (plotly;
built only when the canonical `pca_3d` was, so the sample-count limit applies
to both) and `expr_norm` (the corrected analysis matrix, counterpart of the
canonical `expr_norm`). With `qc_keys_corrected` `TRUE`, `uncorrected` holds the
same three entries for the uncorrected side and `corrected` has them `NULL`.
Each matrix is on the scale of the canonical `expr_norm` it stands for (the
corrected analysis matrix corrects `expr_norm`, the corrected PCA the QC
matrix of the canonical PCA). Each entry is `NULL` when it was not built, and
`corrected` is absent from blocks written before it existed: check each entry
on its own. The corrected PCA is fitted separately from the uncorrected one,
so their axes are not comparable.

**Proteomics** (`modes.proteomics.batch_correction`): here the correction
replaces the QC matrix, so the canonical `expr_norm`, `pca_object`,
`pca_scores`, `pca_3d` and `samples_hm` already hold **corrected** values (see
4.1) and `qc_keys_corrected` is `TRUE`. Those keys are unchanged, and the block
adds the uncorrected side:

- `figures$pca`: the four plots of the report's before/after panel
  (`PCA_batch_before_after.png`), as two entries: the condition column
  (`effects.color`), then the batch column. `label` is the column name. Both
  sides of an entry use the same samples and proteins, and are fitted
  separately.
- `figures$samples_hm`: `corrected` is the same object as the canonical
  `samples_hm`; `uncorrected` is drawn by the same code on the uncorrected
  matrix. `NULL` unless both exist.
- `figures$top_de_hm`: always `NULL`. Proteomics draws one top-DE heatmap per
  contrast and size, not a single figure to pair.
- `uncorrected`: `pca_object` (prcomp), `pca_3d` (plotly; only when the
  canonical `pca_3d` was built) and `expr_norm` (the single imputation draw the
  correction was fitted on, before it). `corrected` is present with its three entries `NULL`: the corrected side is
  the canonical keys, and is not stored twice.
- `method` is `"combat"` or `"probatch"`, from the runtime record; `batch_cols`
  is the batch column. `group_col` is always `NA`: the proteomics correction
  does not record a group it kept (proBatch keeps none).
- `de`: for a model the pipeline fitted, `fitted` is `TRUE`, `input` is
  `"uncorrected"` (or `"corrected"` under `de_mode: legacy_corrected`) and
  `batch_covariate` says whether limma had batch in its design. For
  pre-computed DE tables it is `fitted = FALSE`, `input = NA`,
  `batch_covariate = NA`, as in RNA-seq: the run's config does not describe
  how external statistics were computed.

The block is validated by `validate_batch_qc_payload()`.

```r
bq <- payload$batch_qc
if (!is.null(bq)) {
  for (e in bq$figures$pca) {                     # one row per colour column
    print(e$uncorrected + ggplot2::theme_bw())    # restyle freely
    print(e$corrected   + ggplot2::theme_bw())
  }
  hm <- bq$figures$samples_hm
  if (!is.null(hm)) {
    grid::grid.newpage(); grid::grid.draw(hm$corrected$gtable)
  }
  pr <- bq$corrected$pca_object                   # NULL in older blocks
  if (!is.null(pr)) summary(pr)

  # The side the canonical keys do not hold: `uncorrected` in proteomics and
  # in RNA-seq with qc_keys_corrected TRUE, `corrected` otherwise.
  other <- if (isTRUE(bq$qc_keys_corrected)) bq$uncorrected else bq$corrected
  if (!is.null(other$expr_norm)) dim(other$expr_norm)

  # Label each side by what it holds, not by its position.
  canonical_label <- if (isTRUE(bq$qc_keys_corrected)) "Batch-corrected" else "Uncorrected"
  other_label     <- if (isTRUE(bq$qc_keys_corrected)) "Uncorrected" else "Batch-corrected"
}
```

**What the app needs to change (RNA-seq).** Nothing in its clustering views:
cluster heatmaps and profiles are drawn from `de_expr_norm` and the `clust_*`
keys, which are always on the same matrix. Only the before/after views that
pair a canonical key with its `batch_qc` counterpart:

1. **Before/after PCA and Sample Distance Heatmap.** Take the other side from
   `bq$uncorrected` when `bq$qc_keys_corrected` is `TRUE`, else from
   `bq$corrected`, as in the snippet above (proteomics already needs this).
   Do not assume the canonical `pca_object` / `samples_hm` are uncorrected in
   RNA-seq.
2. **Titles.** Label the canonical views "Batch-corrected" when
   `qc_keys_corrected` is `TRUE` (and the other side "Uncorrected"), as the
   report does. Without `batch_qc`, keep the current titles.

Payloads without `batch_qc`, or with `qc_keys_corrected` `FALSE`, read as
before.

## 4. Where the omics differ

### 4.1 What `expr_norm` is

- **RNA-seq:** the normalized working matrix (`pre$expr_work`), or its
  batch-corrected copy when `batch_qc$qc_keys_corrected` is `TRUE` (section 3).
  `expr_raw` is uncorrected either way.
- **Proteomics:** a single imputation draw (`pre$expr_imp_single`), seeded so it
  is reproducible. The QC/PCA objects and the clustering objects in the payload
  are based on this matrix. The differential-abundance statistics are **not**
  computed on it: they come from separate multiple imputations that are pooled,
  so no single matrix in the payload is "the matrix the DE used". When
  clustering ran, the `<sample>.zscore` columns of `de_final_table` come from the
  clustering's z-scored matrix, which is derived from the same
  `pre$expr_imp_single`, so they are consistent with `expr_norm`. The
  `<sample>.norm` columns of `de_final_table` are different: they hold the
  imputation the DE model was fitted on (its first draw), and can differ from
  `expr_norm` for cells that were imputed.

  **With batch correction enabled** (`modes.proteomics.batch_correction.method`
  `combat` or `probatch`), `expr_norm` holds the **batch-corrected** single draw,
  for plotting. `expr_raw` holds the **measured, uncorrected** filtered values
  (with `NA`). This changed with `batch_correction.de_mode`: before it,
  `expr_raw` also carried the corrected values. The DE statistics come from
  limma on the uncorrected values with batch as a covariate (the default when a
  correction is enabled), so in an unbalanced design a fold change can differ
  from a difference of group means read off either matrix. Only the explicit
  `de_mode: legacy_corrected` fits on the corrected values.
- **Metabolomics:** the normalized working matrix (`pre$expr_work`) in which any
  `NA` left after preprocessing is filled with the median of that feature.
  **This fill is for display in the app only.** The differential analysis uses
  `pre$expr_work` with its missing values, not the filled matrix. The PCA in the
  payload uses the same row-median principle. The clustering handles `NA` in its
  own code path, so `expr_norm` should not be assumed to be the exact matrix the
  clustering ran on.
  The unfilled matrix is available as `metab_norm` (section 6), so
  `is.na(payload$metab_norm)` gives the positions of the original missing values.
  `expr_long` is built before the fill and therefore also keeps those `NA`.

### 4.2 `de_final_table`

A plain data.frame meant for use in the app, not a copy of the Excel layout.
It is built the same way in all three omics from the final-results data.frame
that also feeds the workbook: DE rows only (`pass_any_contrast == 1`), without
the `manual_cutoffs*` and `pass_any_contrast` columns. When the clustering order
is available it also contains `order` (rank of the feature in the clustering
order) and one `<sample>.zscore` column per sample. Rows are **not** sorted by
`order`. If no feature passes, it is a zero-row data.frame; if it could not be
built, or no final-results table was available, it is `NULL` (with a warning in
the first case). The workbook-only columns `Hierarchical_Order`, `Partition_*`
and `Binary_*`, and the sheet layout (sample and annotation rows above the
table), are not part of it.

- **RNA-seq:** the ID column is `Gene` or `FeatureID`.
- **Metabolomics:** the ID column is `feature_id`, followed by `original_id` (when
  available) and the other annotation columns; then one column per sample
  (values from the working matrix **before** the display fill, so `NA` where
  the measurement was missing); optional per-group `CV.<group>` columns
  (present only when enabled and valid for the chosen normalization); then the
  per-contrast statistics (`linearFC.`, `pvalue.`, `padj.`, `upDown.` plus the
  contrast name).
- **Proteomics:** the ID column is the one named by
  `modes$proteomics$de_table$id_col` in the config (default `FeatureID`). Besides
  annotation columns and the statistics per contrast, it holds one column per
  sample with the measured values (`NA` where not observed), the
  `<sample>.norm` block described in 4.1, and group mean, CV and pre-imputation
  summary columns.
- In all omics the ordering column is called `order` (in the workbook:
  `Hierarchical_Order`).

### 4.3 Per-contrast column names in `de_stats`

The column names that carry contrast statistics are not identical across omics.
As emitted by the builders:

| Omics | Pass column for a contrast | Fold-change column |
|---|---|---|
| RNA-seq | `<contrast>_pass` | `linearFC.<contrast>` |
| Proteomics | `pass.imputs.<contrast>` (contrast names have spaces removed) | one of `logFC_<c>`, `log2FoldChange_<c>`, `logFC.<c>`, `linearFC.imputs.<c>` |
| Metabolomics | `pass.<contrast>` | `linearFC.<contrast>`, plus the exact `log2FC.<contrast>` (section 5) |
| Lipidomics | `pass.<contrast>` | `linearFC.<contrast>`, plus the exact `log2FC.<contrast>` (section 9) |

All three also have `feature_id` and `pass_any_contrast`. To avoid hard-coding
these patterns, `de_summary` (contrast, up, down, total) and `contrasts` give the
contrast list and the counts.

**Exception (proteomics without a contrasts file):** when no contrasts file is
supplied, the proteomics DE step generates its contrasts itself, but these are not
passed on to the export. In that case `contrasts`, `de_summary`, `de_final_table`,
`all_final_xlsx` and `de_final_xlsx` are `NULL`, although `de_stats` is populated.
The contrast names then have to be read from the `pass.imputs.<contrast>` columns
of `de_stats`.

## 5. Metabolomics-specific extension keys

These are **not** canonical. They exist only in `payload_source == "metabolomics"`.

| Key | Content | Notes |
|---|---|---|
| `mummichog` | `mummichog[[contrast]] = list(title, subtitle, plot, table, slug, summary_table, ora_plot, ora_table, gsea_plot, gsea_table, overview_table, ora_detail_table, input_counts, evidence_pathway_table, evidence_ec_table, evidence_feature_table, evidence_note, evidence_log2fc_note, p_cutoff, gsea_evidence_pathway_table, gsea_evidence_ec_table, gsea_evidence_feature_table, gsea_evidence_note)` | see 5.1 |
| `mummichog_results_xlsx` | raw or `NULL` | bytes of the all-contrast mummichog workbook; see 5.2 |
| `chosen_norm` | selected sample normalization (`NULL` in QC-review mode) | also encoded in `norm_method` |
| `analysis_info` | `de_method`, `de_test` (name of the test), `fold_change_from`, `paired`, `pairing_column`, `pairing_per_contrast`, `ave_expr_is_log2`, `ave_expr_description` | field names as in lipidomics (9.2), a subset of them, plus `ave_expr_description`; see below |
| `de_rule` | `p_cutoff`, `log2fc_cutoff`, `linear_fc_cutoff`, `use_adjusted_p`, `label` (the rule as a sentence) | same structure as lipidomics (9.2); `NULL` when DE did not run; see below |
| `samples_hm_w_qc` | sample-distance heatmap **with** QC samples | `samples_hm` is the version without QC |
| `qc_views` | PCA, 3-D PCA, sample-distance heatmap and distance matrix of the normalized samples **without** and **with** pooled QC, each a separate fit | see 5.3 |
| `rf_importance`, `rf_method` | random-forest importance table and method | |
| `plsda_vip_df`, `plsda_explained_variance` | PLS-DA VIP table and explained variance | |
| `enrichment_qea`, `enrichment_ssgsea`, `enrichment_ssgsea_scores`, `enrichment_ora`, `enrichment_gsea` | metabolomics enrichment tables | pending migration to the canonical `enrichment` block; names may change |
| `missingness`, `sample_map` | missingness summary; sample-ID mapping from the raw file | |

`rf_*`, `plsda_*`, `enrichment_*`, `missingness`, `sample_map` and the keys in
section 6 are written when the pipeline runs with `include_legacy = TRUE` (its
current setting; the name is historical). `mummichog`,
`mummichog_results_xlsx`, `chosen_norm`, `analysis_info`, `de_rule` and
`qc_views` are always present (possibly `NULL`). `samples_hm_w_qc` does not depend on
`include_legacy`, but is present only when the corresponding QC heatmap is
available.

`analysis_info` describes the DE run as it was recorded, not as configured.
`fold_change_from` names the matrix the fold changes came from (`expr_unscaled`,
or `expr_filt` for the unpaired t-test and Wilcoxon). `paired` is `TRUE` for a
paired run (`de.paired`, ADR 0014), with `pairing_column` and
`pairing_per_contrast` (data.frame `contrast`, `subjects_in_both`,
`features_tested`); both are `NULL` otherwise, and every field but `paired` is
`NULL` when DE did not run. **A paired run has `de_model` `NULL`:** the paired
limma fit is one model per contrast, without coefficients named by contrast,
so none is handed on (open item 5 in section 8). Read the statistics from
`de_stats` as for t-test and Wilcoxon runs.

`de_rule` is the rule `pass.<contrast>` in `de_stats` was called with: a
feature passes when its p-value is below `p_cutoff` and its absolute
`log2FC.<contrast>` is at least `log2fc_cutoff`, where the p-value is
`padj.<contrast>` when `use_adjusted_p` is `TRUE` and `pvalue.<contrast>`
when it is `FALSE`. `linear_fc_cutoff` is the same fold-change cutoff, linear.
Every field is resolved as the DE step resolves it: `use_adjusted_p` from
`de.use_adjusted_pval` alone (`TRUE` when absent, `FALSE` for any other value
than `TRUE`, including `NA`; the other modes' spellings `use_adj` and
`use_adj_for_pass1` are not read), and `p_cutoff` from `de.p_cutoff`. The legacy
`padj_cutoff` key is unchanged and also accepts a `de.padj_cutoff` alias the DE
step ignores: **`de_rule$p_cutoff` is the cutoff the run applied**; read it,
not `padj_cutoff`. For pre-computed tables that brought their own adjusted
p-values, `label` does not call them Benjamini-Hochberg. Use `de_rule` to
caption a plot or draw threshold lines; read significance from `pass.`.

**`de_stats` is the authoritative source of the final DE statistics** in every
metabolomics run, and the only one in paired runs. In a paired limma run the
pipeline does two things after fitting that no exported fit could carry: a
feature whose own observed samples cannot estimate the contrast, or leave it no
residual degrees of freedom, is not tested (NA for `log2FC.`, `pvalue.` and
`padj.`), and `padj.` is then the Benjamini-Hochberg adjustment over the
features that were tested. `topTable()` on the raw per-contrast fit would give
numbers for those features and a different `adj.P.Val` for every feature. The
paired t-test and Wilcoxon likewise leave a feature untested with fewer than
two complete pairs. Read `de_stats`; do not refit.

**Per-contrast statistics in metabolomics `de_stats`.** For each contrast:
`log2FC.<contrast>` (the exact, unrounded log2 fold change of the DE table, the
value `pass.<contrast>` was tested against), `linearFC.<contrast>` (the same,
signed linear and rounded to 3 significant digits, as in Excel), `AveExpr.`,
`pvalue.`, `padj.` and `pass.` (1 = significant under the run's rule; read
significance from it, not from cutoffs). These are the columns a
pipeline-backed volcano or MA plot needs; `log2FC.` is the volcano's x. A
feature not tested in a contrast has NA there.

**What `AveExpr.<contrast>` is** depends on the test (`analysis_info`:
`de_method`, `paired`, `fold_change_from`):

| Run | `AveExpr` | Samples averaged | Scale |
|---|---|---|---|
| limma, unpaired or paired | mean of the tested values | **every** biological sample of the fit, all groups, not only the contrast's two, so it is the same in every contrast; missing values left out | the tested matrix: normalized, transformed, not feature-scaled |
| unpaired t-test / Wilcoxon, `fold_change_from = "expr_filt"` | `log2((mean_A + mean_B) / 2)`: each group's arithmetic mean, the two given equal weight | the contrast's two groups; missing values left out; a mean <= 0 is set to `1e-10` | **filtered intensities before this pipeline's normalization and transform**, no pseudocount |
| unpaired t-test / Wilcoxon, any other `fold_change_from` | mean of the tested values | the contrast's two groups, pooled | the tested matrix |
| paired t-test / Wilcoxon | mean of the tested values | the subjects with a value in both groups of the contrast | the tested matrix (log2, see ADR 0014) |
| pre-computed tables | NA | | |

When the tested matrix is log2, it holds `log2(x + pseudocount)`, where `x` is
the TSS-, PQN-, EigenMS- or biological-factor-normalized intensity
(`preprocessing.pseudocount`, default 1). Median normalization is the
exception: it shifts each sample's `log2(raw + pseudocount)` by that sample's
median, after the log. Either way, a mean of those values is **not** the log
of a mean intensity: `2^AveExpr` is a geometric mean, of
`x + pseudocount` (or, for median normalization, of the per-sample rescaled
`raw + pseudocount`), and it includes the pseudocount. Only the `expr_filt`
row is the log of arithmetic means, and of intensities that are not
normalized.

`ave_expr_is_log2` says whether `AveExpr` is on the log2 scale:
- `TRUE`: confirmed log2. A paired run (it requires `preprocessing.transform:
  "log2"`), `fold_change_from = "expr_filt"`, or AveExpr from the tested matrix
  with the configured transform `"log2"`, the default (every normalization is
  then log2).
- `NA`: unknown. AveExpr from the tested matrix with another configured
  transform. Some normalizations apply log2 whatever the setting, and the
  payload records the configured transform, not the applied one (issue #569),
  so the scale cannot be confirmed either way. Do not label the MA axis as an
  intensity.
- `FALSE`: confirmed not log2. Not produced until the applied transform is
  recorded (#569).
- `NULL`: not applicable (DE did not run, or pre-computed tables).

`ave_expr_description` is the same information as one sentence (what was
averaged, over which samples, on which scale), written by the pipeline for an
MA axis label or tooltip; `NULL` when `ave_expr_is_log2` is `NULL`. An
example, for limma on log2 data: "Mean over every biological sample in the
fit (all groups, so the same value in every contrast), missing values left
out, of log2(intensity + pseudocount) after sample normalization, not
feature-scaled; 2^AveExpr is a geometric mean and includes the pseudocount."

**Pipeline-based volcano and MA plots for metabolomics.** Everything is in the
payload; nothing needs refitting:
- contrasts: `contrasts$Contrast_name`, the suffix of the `de_stats` columns;
- volcano: x = `log2FC.<contrast>`, y = `-log10(pvalue.<contrast>)` (or
  `padj.` if labelled so), significance and colour from `pass.<contrast> == 1`
  (not from `padj_cutoff`, which may apply to the raw or the adjusted p-value;
  `de_rule` says which, for captions and threshold lines),
  direction from the sign of `linearFC.<contrast>` (the pipeline's convention:
  a log2 fold change of exactly 0 is stored as +1, "Up");
- MA: y = `log2FC.<contrast>`, x = `AveExpr.<contrast>` **only when
  `analysis_info$ave_expr_is_log2` is `TRUE`**; with `NA` or `NULL` there is no
  intensity axis to claim. Label the axis from `ave_expr_description`; do not
  assume `2^AveExpr` is an arithmetic mean of normalized intensities;
- this works for every method, paired or not, and for runs whose `de_model` is
  `NULL` (t-test, Wilcoxon, paired). Pre-computed tables have no `AveExpr`.

Unlike lipidomics (9.2), whose `ave_expr_is_log2` is `TRUE`/`FALSE` and whose
`fold_change_from` values name a method (`limma_model`, `expr_norm_lin`, ...),
metabolomics `fold_change_from` names a matrix, and its paired tests average
log2 values rather than linear intensities. A check written for the lipidomics
values does not apply to metabolomics as it stands.

### 5.1 `mummichog`

- One entry per mummichog run **that has a result**; contrasts without a result
  are absent, so iterate over `names(payload$mummichog)` rather than over
  `contrasts$Contrast_name`. The entry name is the original DE contrast label
  (the sanitised directory name is used only if the pipeline's mapping file is
  missing). Mixed ionization mode is one joint analysis per contrast, so it has
  one entry per contrast too.
- The whole key is `NULL` when mummichog was not run or no contrast has a result.
- Every entry has the same twenty-three fields, in this order: the ten below,
  then the nine report objects in the second table, then the four GSEA
  Evidence fields in the third. Read the explicitly named ones; `plot` and
  `table` are kept for existing readers and are the same objects as `ora_plot`
  and `ora_table`.

  | Field | Type | Content |
  |---|---|---|
  | `title`, `subtitle` | character | headings, as used in the report |
  | `plot` | `ggplot` | same object as `ora_plot` |
  | `table` | data.frame | same object as `ora_table` |
  | `slug` | character | filesystem-safe, de-duplicated token for the entry (for file names) |
  | `summary_table` | data.frame | the report's Summary: the top-ranked pathways across ORA and GSEA (at most 20 rows). The first seven columns are the ones the report displays; the remaining eight are the values behind them (`Pathway ID`, `Nominal Mummichog signal`, `ORA p.value`, `GSEA P.Value`, `GSEA padj`, `Supporting ECs`, `Supporting features`, `Identified methods tested`). |
  | `ora_plot` | `ggplot` | ORA bubble plot (enrichment ratio vs. -log10 p, bubble size = pathway size, dashed line at the p cutoff) |
  | `ora_table` | data.frame | **every** ORA pathway. Columns `Pathway`, `Overlap`, `Pathway size`, `Enrichment ratio`, `p.value` (Fisher's exact test, FET), then `p.value EASE`, `p.value Gamma`, `p.value empirical` and their Holm adjustments `adj.p Holm FET`, `adj.p Holm EASE`, `adj.p Holm Gamma`, in the engine's row order. |
  | `gsea_plot` | `ggplot` or `NULL` | GSEA scatter plot |
  | `gsea_table` | data.frame or `NULL` | **every** GSEA pathway tested, with `Pathway`, `ES`, `NES`, `P.Value`, `padj`, the leading-edge EmpiricalCompounds and the engine's size columns |

- The report objects (added after the ten fields above; same objects as the
  HTML report and the all-contrast workbook `mummichog_results_all_contrasts.xlsx`):

  | Field | Type | Content |
  |---|---|---|
  | `overview_table` | data.frame | the report's updated pathway summary, **every** pathway of the contrast, in the Summary's ranking (smaller raw p of ORA and GSEA first); its first 20 rows are the report's Summary. ORA status, raw p and Holm-adjusted p; GSEA status, raw p and BH FDR; `ORA overlap ECs (Sig.EC)`, `Features in overlap ECs` and `Annotation agreement (ECs)` (filled only for pathways nominal in ORA); `ORA evidence` and `GSEA evidence` (where the pathway's evidence is shown, or why there is none; text); identified-metabolite enrichment; `Interpretation` |
  | `ora_detail_table` | data.frame or `NULL` | the complete ORA results, every engine column named for what it holds (incl. `Hits.*` = putative compound matches) |
  | `input_counts` | data.frame (one row) | what entered the engine for this contrast, from its run record (a count the record does not hold is `NA`). Its last three columns name the feature populations: mummichog's identification levels, the main analysis's, and whether mummichog's statistics were computed on its own population (`NA` for input without identification levels) |
  | `evidence_pathway_table` | data.frame or `NULL` | one row per pathway with evidence: `Supporting ECs`, `Supporting features` (distinct), and agreement counts at EC and feature-EC-link grain |
  | `evidence_ec_table` | data.frame or `NULL` | one row per pathway × empirical compound (EC): its pathway-matching candidate(s), candidate names and KEGG IDs (listed separately, **not** paired one-to-one), original annotation, agreement |
  | `evidence_feature_table` | data.frame or `NULL` | one row per pathway × EC × measured feature: m/z, RT, adduct, raw DE p-value, the signed statistic the engine was given (`Feature statistic (MetaboAnalyst input)`) and the DE log2FC (`Feature log2FC (DE)`), original annotation, agreement; also `Pathway candidate(s) matched by feature` and, right after it, `Candidate metabolite name(s) (putative)` (the k-th name belongs to the k-th ID; same mapping as the workbook) |
  | `evidence_note`, `evidence_log2fc_note` | character or `NULL` | why evidence, or its log2FC column, is missing for this contrast |
  | `p_cutoff` | numeric | the nominal threshold (`mummichog.p_cutoff`) behind the statuses in `overview_table`; the feature cutoff the engine ran with is `input_counts$"Significance rule"` |

- The GSEA Evidence fields (added after the nineteen above; the same objects as
  the report's GSEA Evidence tab, the `mummichog_gsea_evidence_*` exports and
  the workbook's GSEA Evidence sheets). They are separate from the ORA evidence
  fields, which they do not change:

  | Field | Type | Content |
  |---|---|---|
  | `gsea_evidence_pathway_table` | data.frame or `NULL` | one row per pathway the default GSEA method tested, **including** pathways without a p-value (ordered by raw p, those last): `Pathway`, `ES`, `NES`, `GSEA raw p`, `GSEA BH FDR` (numeric, `NA` when unavailable), `GSEA p-value available` (logical), `Tested size`, `Leading edge tie-sensitive` (logical; `NA` when the run recorded no tie summary), counts at separate grains (`Ranked ECs`, `Ranked features` (distinct), `Ranked feature-EC links`, `Leading-edge ECs`, `Leading-edge features`, `Leading-edge feature-EC links`, `Score-determining leading-edge features`), and the annotation agreement of the ranked ECs (`Ranked ECs Match` … and `Ranked feature-EC links Match` …). No ORA column (overlap, enrichment ratio, `Supporting …`). |
  | `gsea_evidence_ec_table` | data.frame or `NULL` | one row per pathway × **ranked** EC: `In leading edge` (logical), `EC score` (numeric, the EC's GSEA ranking score), `# Features`, `Score-determining features`, and the same candidate and agreement columns as `evidence_ec_table` |
  | `gsea_evidence_feature_table` | data.frame or `NULL` | one row per pathway × ranked EC × feature: the columns of `evidence_feature_table` (including `Candidate metabolite name(s) (putative)`, same mapping), plus `In leading edge` (the EC's, logical), `EC score` (numeric) and `Determines EC score` (logical: the feature's statistic equals the EC score exactly; every tied feature is `TRUE`) |
  | `gsea_evidence_note` | character or `NULL` | why the GSEA Evidence was not built: the legacy GSEA method, results written before the EC score provenance existed (the mummichog stage must be re-run), or a refusal (inconsistent provenance, a model other than the one analysed). `NULL` when it was built, and when GSEA did not run |

  Semantics: three facts are kept apart and none is inferred from another —
  ranked membership (every EC row), leading-edge membership (`In leading edge`,
  per pathway) and score determination (`Determines EC score`, per EC and
  feature). A feature can determine the score of an EC outside the leading
  edge. The `EC score` and the flag are the values the engine recorded, checked
  exactly against its input statistics; nothing is recomputed for the payload.
  NULL behaviour: all four are `NULL`, with the names present, when GSEA did not
  run; the three tables are `NULL` and `gsea_evidence_note` says why when GSEA
  ran but the evidence was not built. Test with `is.null()`.
- **Scope of the (ORA) evidence tables.** They hold every row the evidence layer
  built, for every pathway that has evidence, **whatever its ORA or GSEA
  p-value**; they are not filtered by significance. For each pathway they list
  the ECs of its **ORA overlap** — the significant ECs the engine counted
  (`Sig.EC`), each holding at least one feature that passed the ORA feature
  cutoff — and every measured feature grouped into those ECs. So:
  - evidence rows for a pathway are **putative biochemical matches, not a
    statistical result**; for a pathway that is not nominal in ORA or GSEA
    they do not establish enrichment;
  - they are **not the GSEA leading edge**, and do not explain a GSEA signal
    (the `gsea_evidence_*` fields do);
  - a pathway not in the ORA table (no significant EC) has **no** evidence rows,
    and a pathway's non-significant ECs are never listed;
  - candidate metabolites are **putative** m/z matches, never identifications;
  - a feature with `Matched via pathway candidate = FALSE` sits in a supporting
    EC without matching a compound of that pathway itself (agreement
    `Not assessed`).
- **Joining.** The evidence tables carry the pathway name only (`Pathway`), the
  key the engine itself uses; join on the exact string. The engine refuses a
  model with duplicate pathway names;
  `Pathway ID` is in `overview_table`.
- When evidence could not be built for a contrast, the three evidence tables are
  `NULL` and `evidence_note` says why. The ORA and GSEA results are unaffected.
- `gsea_plot` and `gsea_table` are `NULL`, with the names still present, when
  GSEA did not run for that entry; test them with `is.null()`.
- The tables hold plain columns only (no list columns), so they can be
  written with `write.csv()` or to Excel as they are. Numeric statistics are
  numeric; a multi-valued cell is one `"; "`-separated string.
- The pipeline passes the payload the report's own sections
  (`metab_mummichog_sections`), so every field is the object the metabolomics
  HTML report renders. Nothing is recomputed for the payload.
- Each ggplot carries its plotting environment, which increases the size of the
  payload file. If size becomes a concern, a more compact representation
  (data only) is possible; this has not been needed so far.

### 5.2 `mummichog_results_xlsx`

- The exact bytes of `mummichog_pinned/mummichog_results_all_contrasts.xlsx`,
  the workbook this run's mummichog exports step wrote: every contrast in one
  file (sheets described in `docs/mummichog.md`). Embedded as written, like
  `all_final_xlsx`, so the download is the same file as the pipeline output.
- `NULL` when mummichog was disabled, no contrast had a result, or the workbook
  was not written. A workbook left on disk by an earlier run is never embedded.
- Payloads written before this key existed lack it. `payload[["mummichog_results_xlsx"]]`
  is `NULL` in both cases, so one `is.null()` check covers them.
- One download button serves all contrasts; show it only when the key is not
  `NULL`:

  ```r
  # UI
  uiOutput("mummichog_xlsx_ui")

  # server
  output$mummichog_xlsx_ui <- renderUI({
    req(!is.null(payload[["mummichog_results_xlsx"]]))
    downloadButton("dl_mummichog_xlsx", "Download mummichog results (all contrasts)")
  })
  output$dl_mummichog_xlsx <- downloadHandler(
    filename    = function() "mummichog_results_all_contrasts.xlsx",
    content     = function(file) writeBin(payload[["mummichog_results_xlsx"]], file),
    contentType = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
  )
  ```

### 5.3 `qc_views`: data structure with and without pooled QC

Two sample populations of the **same normalized working matrix** (the matrix
`expr_norm` is filled from), each with **its own PCA fit**: the without-QC
PCA is not the with-QC PCA with the QC points removed. Nothing is normalized
again for either view. The objects are those of the HTML report's QC section
wherever the report has them; the payload computes nothing statistical. Built
by `metab_qc_views()` (`R/modules/metabolomics/01b_mod_qc_views.R`).

**Pooled QC** means the samples whose `qc.qc_flag_column` value equals
`qc.qc_flag_value` (ADR 0008). Sample names are never read: a pooled sample
called `Ref1` is QC, a biological sample called `QC_bio` is not.

```r
payload$qc_views
#   NULL                      payload predates the key, or the QC module did
#                             not run, or the views could not be built (the
#                             run logged a warning)
#   list(
#     qc_flag_column = character(1) | NULL,   # as configured
#     qc_flag_value  = scalar | NULL,         # as configured
#     without_qc     = <view>,
#     with_qc        = <view>
#   )
#
# <view>: always these nine fields, in this order
#   status        character(1): "available" | "no_qc_samples" | "unavailable"
#   reason        character(1) when status is not "available", else NULL
#   sample_meta   data.frame; rownames = sample IDs; the metadata columns plus
#                   is_pooled_qc  logical, pooled QC by the definition above
#                   in_pre        logical, the sample is in the payload's
#                                 analysed matrices (sample_meta, expr_norm)
#   pca_object    prcomp, complete (sdev, rotation, center, scale, x)
#   pca_scores    data.frame: PC1, PC2, sample, then the metadata columns
#   pca_3d        plotly widget, or NULL
#   samples_hm    pheatmap (Euclidean, features complete across the view's
#                 samples; draw $gtable), or NULL
#   sample_dist   numeric matrix samples x samples, the distances samples_hm
#                 draws; or NULL
#   sample_dist_n_features  integer: features those distances use; NULL with
#                 sample_dist
```

**Populations.**

| View | Samples | Can be `no_qc_samples`? |
|---|---|---|
| `without_qc` | every normalized sample that is not pooled QC | no |
| `with_qc` | every normalized sample, pooled QC included | yes |

**Status describes the population; each figure field can still be NULL.**

- `available`: the population exists and every non-figure field is filled.
- `no_qc_samples` (`with_qc` only): a **valid** result. The config declares no
  pooled QC (both keys `null`), or no loaded sample carries the QC value. Then
  `without_qc` is the only view and holds every sample; there is no duplicate
  with-QC view.
- `unavailable`: the population should exist but its data are not here. All
  data fields are NULL, `reason` says why:
  - `with_qc`: the pooled QC samples were loaded but removed before
    normalization (`sample_filter.rules.exclude_qc` without
    `exclude_after_norm`). They are not reconstructed.
  - `without_qc`: every normalized sample is pooled QC; or `sample_filter`
    (which reads the `is_QC` column) and the QC definition disagree, in either
    direction: a sample the QC definition names as QC is still among the
    analysed samples, or a sample that is not QC was removed with the QC
    samples. The run logs a warning; nothing is refitted on other samples.
  - either view: the QC module drew no PCA (its colour column is missing).

Inside an `available` view:

| Field | NULL when |
|---|---|
| `pca_3d` | fewer than 10 samples in the view (the QC module's rule) |
| `samples_hm` | the report drew no heatmap: more than `qc.thresholds.max_samples_for_heatmaps` (default 120) samples among **all normalized samples**, the report's existing limit |
| `sample_dist`, `sample_dist_n_features` | more than 1000 samples in the view. The report's heatmap limit does not apply: it is about drawing. The cap bounds memory, which grows with the square of the sample count (1000 samples: 8 MB per view). Also NULL, with a warning, when no feature is observed in every sample of the view: distances use complete features only, so none would be defined. The PCA is kept |

So `sample_dist` is usually present when `samples_hm` is not, and the app can
draw its own interactive heatmap from it without recomputing distances.

**Alignment (by position and by name).** In an available view these are the
same samples in the same order: `rownames(sample_meta)`,
`sample_meta[[<sample column>]]`, `rownames(pca_object$x)`,
`pca_scores$sample`, `rownames(sample_dist)`, `colnames(sample_dist)`. Join by
these IDs, never with the payload's top-level `sample_meta`, whose samples can
differ.

**Relation to the canonical keys.** They are unchanged. `pca_object`,
`pca_scores` and `pca_3d` describe the samples of `sample_meta`, which is the
**with-QC** population when the QC samples stay in the analysed data and the
**without-QC** population when `exclude_after_norm` removed them. Do not infer
from the canonical PCA whether QC samples are in it; use `qc_views`. The view
that matches the canonical population holds the identical fit.

**Choosing views in the app.**

```r
qv <- payload[["qc_views"]]          # NULL in older payloads
views <- if (is.null(qv)) list() else
  Filter(function(v) identical(v$status, "available"), qv[c("without_qc", "with_qc")])
# Offer a "with pooled QC" toggle only when names(views) has both.
# qv$with_qc$status == "no_qc_samples": say the experiment has no pooled QC.
# status == "unavailable": show qv$<view>$reason.

draw_view <- function(v, color_col) {
  pv <- 100 * v$pca_object$sdev^2 / sum(v$pca_object$sdev^2)
  sc <- cbind(as.data.frame(v$pca_object$x[, 1:min(3, ncol(v$pca_object$x)), drop = FALSE]),
              v$sample_meta)                     # same rows, same order
  list(
    pc12 = ggplot2::ggplot(sc, ggplot2::aes(PC1, PC2, colour = .data[[color_col]])) +
      ggplot2::geom_point() +
      ggplot2::labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2])),
    pc13 = if ("PC3" %in% names(sc))
      ggplot2::ggplot(sc, ggplot2::aes(PC1, PC3, colour = .data[[color_col]])) +
        ggplot2::geom_point() +
        ggplot2::labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC3 (%.1f%%)", pv[3])),
    pca_3d     = v$pca_3d,                                   # may be NULL
    static_hm  = if (!is.null(v$samples_hm)) v$samples_hm$gtable,
    interactive_hm = if (!is.null(v$sample_dist))
      plotly::plot_ly(z = v$sample_dist, x = colnames(v$sample_dist),
                      y = rownames(v$sample_dist), type = "heatmap")
  )
}
```

To order the interactive heatmap like the static one, use
`v$samples_hm$tree_row$order` when `samples_hm` is present, or
`hclust(as.dist(v$sample_dist))$order` (complete linkage, pheatmap's default)
when it is not.

## 6. Compatibility and legacy keys (metabolomics)

Kept so existing consumers do not break. Not part of the contract; may be removed
after the app owner confirms they are unused.

| Key | Content | Note |
|---|---|---|
| `fc_cutoff` | the **linear** fold-change cutoff. Exists in all three omics. | derived: `log_fc_cutoff = log2(fc_cutoff)`. Retained, not canonical. |
| `metab_raw` | matrix before missingness filtering | **not** the same as `expr_raw` |
| `metab_filt` | filtered matrix | same content as `expr_raw` |
| `metab_norm` | working matrix **without** the display fill | the only place where the original `NA` positions of the working matrix are visible |
| `row_data` | feature annotation with the ID as a column | duplicate of `feature_annot` |

## 7. Changes compared with earlier payloads

If the app was written against an earlier payload, these are the differences.

1. **New canonical keys:** `contrasts`, `clust_patterns_list`,
   `clust_heatmap_partition_fig`. They were already emitted by the builders but
   were not part of the contract. Canonical keys now stay in the list as `NULL`
   when there is no value; previously some (for example `feature_annot`,
   `de_summary` or the QC plot keys) could be missing from the list entirely.
2. **Metabolomics `de_final_table`** was a copy of `de_sig_stats`. It is now the
   richer table described in 4.2. When no feature passes it is a zero-row
   data.frame instead of `NULL`.
3. **Proteomics `de_final_table`** was read from the `Results` sheet of the DE
   workbook, which is a presentation layout, so it was not a clean table. It is
   now built from the final-results data.frame like the other omics (4.2); the
   workbook-only columns `Hierarchical_Order`, `Partition_*` and `Binary_*` are
   no longer in it.
4. **Metabolomics `clust_patterns_list`** is now populated (it was missing).
5. **New metabolomics extension key `mummichog`.**
6. **Nine fields appended to each `mummichog` entry** (`overview_table` …
   `p_cutoff`, see 5.1). The first ten fields, and their contents, are
   unchanged; `summary_table` keeps its earlier wording, and `overview_table`
   carries the report's updated one.
7. **Mummichog has one engine.** The pinned python mummichog engine was removed
   from the pipeline. Every entry now comes from the MetaboAnalyst-compatible
   engine: its `ora_table` always has the FET, EASE, Gamma, empirical and Holm
   columns, and there are no more per-polarity entries named
   `"<contrast>, positive ions"` / `"<contrast>, negative ions"` (the python
   engine's mixed mode). Keys, field names and field order are unchanged.
   Payloads written earlier from python-engine runs keep their own shape.
8. **Four GSEA Evidence fields appended to each `mummichog` entry**
   (`gsea_evidence_pathway_table`, `gsea_evidence_ec_table`,
   `gsea_evidence_feature_table`, `gsea_evidence_note`, see 5.1), after the
   nineteen earlier fields, whose names, order, types and structure are
   unchanged. In `overview_table`, one column is added (`GSEA evidence`), and
   the `ORA evidence` text that pointed to the report's tab now reads
   "See ORA Evidence" / "(see ORA Evidence)" instead of "Pathway Evidence", as
   the tab was renamed. Payloads written earlier lack the four fields; read
   them defensively.
9. **New optional canonical key `batch_qc`** (section 3): before/after
   batch-correction figures as R objects, filled for RNA-seq at first
   (proteomics: item 12); `NULL` in metabolomics, and absent from older
   payloads (read it defensively).
10. **`batch_qc$corrected`** (section 3): corrected `pca_object`, `pca_3d` and
    `expr_norm` for the app's interactive views. Additive; absent from
    `batch_qc` blocks written earlier (read each entry defensively).
11. **New metabolomics extension key `mummichog_results_xlsx`** (5.2): the
    all-contrast mummichog workbook as raw bytes. Absent from older payloads;
    read it with `[[` and `is.null()`.
12. **`batch_qc` in proteomics** (section 3): filled when a proteomics batch
    correction ran, with `qc_keys_corrected = TRUE` and a new entry
    `batch_qc$uncorrected` (`pca_object`, `pca_3d`, `expr_norm`). Additive: the
    canonical proteomics keys are unchanged, RNA-seq blocks had no
    `uncorrected` entry (until item 14), and proteomics payloads written earlier have
    `batch_qc` `NULL`.
13. `payload_version` stays `"2.0"`: all changes are additive except items 2 and 3
    (the content of `de_final_table`) and the `ORA evidence` wording in item 8.
14. **RNA-seq `qc_keys_corrected` can be `TRUE`** (section 3): when the batch
    correction protects the clustering group, the canonical expression, PCA,
    sample-distance and clustering keys are batch-corrected, and
    `batch_qc$uncorrected` holds the uncorrected side, as in proteomics. No key
    or field was added; payloads without a correction are unchanged.
15. **New metabolomics extension key `analysis_info`** (section 5): the test
    that ran and, for a paired run, its pairing. Additive. In a paired run
    `de_model` is `NULL`, also for limma; unpaired runs are unchanged.
16. **Metabolomics `de_stats` gains `log2FC.<contrast>`** (the exact log2 fold
    change; section 5) **and `analysis_info` gains `ave_expr_is_log2`**
    (`TRUE` / `NA` / `NULL`) **and `ave_expr_description`**. Additive; no existing column or field changes,
    and the Excel, TSV and DE results are unchanged.
17. **New metabolomics extension key `qc_views`** (5.3): PCA, 3-D PCA,
    sample-distance heatmap and distance matrix of the normalized samples
    without and with pooled QC, each a separate fit. Additive: no canonical
    key, and not `samples_hm_w_qc`, changed. Absent from older payloads; read
    it with `[[` and `is.null()`.
18. **New metabolomics extension key `de_rule`** (section 5), with the
    lipidomics structure (9.2): the p-value cutoff, whether it applies to the
    raw or the adjusted p-value, and the fold-change cutoff `pass.<contrast>`
    was called with. Additive: `padj_cutoff`, `log_fc_cutoff`, `fc_cutoff` and
    `de_stats` are unchanged. Absent from older payloads; read it with `[[` and
    `is.null()`.
19. **New canonical key `clust_partition_order`** (section 3): the row order of
    the partition heatmap. Additive and optional: `clust_partition` is unchanged,
    and older payloads lack the key; read it with `[[` and `is.null()`. The rows
    of `clust_heatmap_partition` and its figure now follow a hierarchical
    clustering within each cluster; they were in feature-ID order.

## 8. Open items and questions for the app owner

Not verified against the app:

1. **Which keys does the app read?** A list would let unused extension and
   compatibility keys (section 6) be removed.
2. **Does the app hard-code contrast column patterns** such as `pass_<contrast>`
   or `logFC_<contrast>`? The three schemas in 4.3 differ, and the planned
   rename of internal differential-expression names to "differential abundance"
   for metabolomics (`docs/DE_to_DA_rename_map.md`) is blocked until this is known.
3. **Compatibility testing:** please check that `imp_hist_samp` and the
   `mummichog` plots print in the app's environment (they depend on the
   installed `ggplot2` and `ggrepel`).
4. **Empty results:** `de_sig_stats` is `NULL` for proteomics but a zero-row
   data.frame for RNA-seq and metabolomics when nothing passes. Which should the
   app expect? (To be aligned once known.)
5. **`de_model` of a paired metabolomics run** is `NULL` (section 5), and stays
   so: no single limma object reproduces the paired results exactly (one fit
   per contrast, and the untested features and the BH adjustment are applied
   after fitting). The proposal is that the app reads metabolomics volcano and
   MA plots from `de_stats` (section 5, "Pipeline-based volcano and MA plots"),
   as it does for lipidomics. The MA check written for lipidomics does not
   apply as it is: metabolomics `fold_change_from` names a matrix, and the
   AveExpr scale is in `ave_expr_is_log2` and `ave_expr_description`.

Open on the pipeline side (not blocking this handoff):

- Enrichment for metabolomics and proteomics in the canonical `enrichment` key.
- Renaming the `include_legacy` switch.
- Proteomics runs without a contrasts file: passing the generated contrasts to the export (4.3).

## 9. Lipidomics

`payload_source == "lipidomics"`, built by `build_shiny_payload_lipidomics()`
(`R/domain/lipidomics/15_shiny_export.R`) from objects the pipeline has
already computed; target `lipid_shiny_payload`. Nothing statistical is
computed for the payload.

### 9.1 Canonical keys: what is specific

- **Samples.** Matrices, `sample_meta`, the PCA keys and every DE key describe
  the **analysed (biological) samples** of `lipid_pre_bio`. QC, pool and blank
  samples are only in `qc_all_samples` (9.2). The app needs no QC rule of its
  own.
- **`expr_raw`** is `expr_filt` (filtered, before normalization; may hold NA and
  0). **`expr_norm`** is `expr_work`: normalized, transformed and scaled as
  `norm_method` (`"<sample_norm>/<transform>/<scaling>"`) states; with the
  template, autoscaled per lipid. Any NA of `expr_work` is filled with the
  lipid's median **for display only**; `analysis_info$display_fill` lists the
  filled cells. **`expr_long`** is built before the fill and keeps those NA.
- **`pca_object`, `pca_scores`, `pca_3d`, `samples_hm`** are fitted on the
  analysed samples. The rows of `pca_object$x` are the rows of `sample_meta`,
  in the same order. `pca_3d` is NULL below `qc.thresholds.min_samples_for_pca3d`
  samples (default 10); `samples_hm` (a pheatmap object, Euclidean distances
  over lipids without NA; draw `$gtable`) is NULL above
  `qc.thresholds.max_samples_for_heatmaps` (default 120).
- **`contrasts`**: `Contrast_name` (the label of the DE table and the suffix of
  the `de_stats` columns, e.g. `B_vs_A`), `Expression` (`"B - A"`), `Factor`
  (the tested condition column), `Numerator`, `Denominator`. NULL when DE did
  not run.
- **`de_stats`**: the DE summary plus annotations. Per contrast `linearFC.`
  (signed linear fold change, 3 significant digits, as in Excel), `log2FC.`
  (the same fold change unrounded, from the DE table), `AveExpr.`, `pvalue.`,
  `padj.` and `pass.` (1 = significant under the run's rule). A lipid not
  tested in a contrast has NA there.
- **`de_summary`**: `contrast`, `up`, `down`, `total` and `tested`, the counts
  of the HTML report (`lipid_de_counts()`).
- **`de_model`**: the limma fit of the **first contrast only**, its coefficient
  named by the expression (`"B - A"`), NULL for t-test and Wilcoxon. It is not
  the source of the DE statistics shown anywhere; use `de_stats`.
- **`padj_cutoff`** is the p-value cutoff of the run, applied to the adjusted
  **or raw** p-value as `de_rule$use_adjusted_p` says. `log_fc_cutoff` and
  `fc_cutoff` (linear, retained) come from the same resolver.
- **`de_final_table`, `all_final_xlsx`, `de_final_xlsx`, `clust_*`** as in
  sections 3 and 4.2; the ID column is `feature_id`.
- `imp_hist_samp`, `samples_hm_w_na`, `enrichment` and `batch_qc` are NULL.

### 9.2 Extension keys

| Key | Content | NULL when |
|---|---|---|
| `de_rule` | `p_cutoff`, `use_adjusted_p`, `log2fc_cutoff`, `linear_fc_cutoff`, `label` (the rule as a sentence) | DE did not run |
| `analysis_info` | `de_method`, `de_test` (name of the test), `fold_change_from`, `paired`, `pairing_column`, `pairing_per_contrast`, `ave_expr_is_log2`, `preprocessing` (`sample_norm`, `transform`, `scaling`, `pseudocount`, `na_policy`, `input_already_normalized`, `feature_filter`, `technical_samples`), `display_fill` (data.frame `feature_id`, `sample_id`) | never |
| `qc_all_samples` | `sample_meta` (every sample, with a logical `analysed`), `pca_object`, `pca_scores`, `pca_3d`, `samples_hm`: a separate fit on every sample, QC and pools included, rows in `sample_meta` order | every sample is biological |
| `lipid_class` | the class analysis (below) | the class analysis did not run |
| `lipid_nomenclature` | the Lipid Nomenclature Guide and the lipid class glossary (9.4) | never |

`lipid_class` is the result of the class analysis without its file paths:
`contrasts`, `class_summary`, `abundance`, `correlation`, `saturation`,
`length`, `per_class` (named by class), `ora`, `ora_figs`, `structure_map`
(named by contrast), `coverage` (counts, and `per_lipid`: parse outcome and
class source of every lipid) and, in a paired run, `pairing`. Each analysis
holds `stats` (`category`, `contrast`, `expression`, `num`, `den`, `log2FC` on
`log2(total + 1)`, `p_value`, `fdr`), per-sample `long` / `totals`, and
`figs`: named lists of `list(plot, width, height)` with ggplot objects (`all`,
plus one per contrast when there are more than two groups). Added for the
app: `fdr_cutoff` (a class statistic is significant when `fdr < fdr_cutoff`;
independent of the lipid-level rule), `test_phrase` (the test, for captions)
and `notes` (the HTML explanation of each section, from the report).

### 9.3 Reading the DE results in the app

- **Significance is the pipeline's.** Colour a volcano or MA point, or count a
  lipid, by `pass.<contrast> == 1`, its direction by the sign of
  `linearFC.<contrast>`. Do not recompute it from `padj_cutoff`: the run may
  gate on raw p, and the flags use `p < cutoff` and `|log2FC| >= cutoff`.
- **Volcano x** = `log2FC.<contrast>`; **y** = `-log10(pvalue.<contrast>)`
  (raw p), or `padj.` if labelled so. **MA x** = `2^AveExpr.<contrast>` (mean
  normalized intensity) only when `analysis_info$ave_expr_is_log2` is TRUE;
  otherwise `AveExpr` is on another scale and no MA x-axis should claim
  intensity.
- **Exploratory cutoffs** that a user moves are not the pipeline's calls. At the
  run's own rule (`de_rule`), a highlight should equal `pass.<contrast>`.

### 9.4 `lipid_nomenclature`: the Lipid Nomenclature Guide and class glossary

The guide and glossary of the HTML report, from the same functions
(`R/domain/lipidomics/13_nomenclature_guide.R`, `14_class_glossary.R`), so the
report and the app show one text. Built from the preprocessed data only: it
is present whether or not DE, clustering or the class analysis ran.

```r
payload$lipid_nomenclature
#   $guide          named character, HTML: intro, symbols, backbones, ether,
#                   sphingoid, head_groups, syntax (this order)
#   $guide_titles   named character: tab key -> title, for the six tabs after
#                   "intro" (e.g. syntax = "Annotation syntax")
#   $glossary       data.frame, one row per class: lipid_class, full_name,
#                   category, lipidsearch, standing, note, in_dictionary
#                   (logical), and n_lipids (integer) when counts are available;
#                   classes of the dataset first (n_lipids descending), then
#                   glossary order
#   $glossary_note  HTML: how to read the glossary table
#   $coverage       NULL without a lipid class annotation; otherwise
#                   list(n_features, n_matched, n_unmatched, n_classes_present,
#                        unmatched = data.frame(lipid_class, n_lipids))
```

- **Counted population:** the analysed lipid features, the rows of
  `expr_norm` (the working matrix), tallied on their canonical `lipid_class`
  and matched to a glossary row by the exact class token. Nothing is
  reassigned: `n_matched + n_unmatched == n_features`. A class the glossary
  has no row for (including `Unknown`) is listed in `coverage$unmatched` as
  annotated; a missing or empty class is counted as `"(no class)"`.
- `n_lipids` is 0 for a glossary class the dataset does not hold.
  `n_classes_present` is the number of glossary classes with at least one
  lipid.
- `in_dictionary` FALSE: the class is described by the glossary only; result
  tables give its full name as "Unknown". `standing` is "verified",
  "alias of <token>", "specific or legacy name", "unresolved", or "" (not
  reviewed); `note` says why.
- **Rendering.**
  - `guide` and `glossary_note` are static HTML written by the pipeline. The
    sketches are inline `<svg>`. They load nothing (no image file, link or
    external style) and use Bootstrap table classes and inline styles only.
    Render them with `shiny::HTML()`. Show `guide[["intro"]]` above the tabs
    and one tab per `guide_titles` entry, in order, followed by a
    "Lipid classes" tab.
  - Render `glossary` as a table, for example `DT::datatable(escape = TRUE)`,
    the default, as in the report. Its cells are plain text, and class tokens
    come from the data.
  - When `coverage` is not NULL, add the `n_lipids` column and a line such as
    "of `n_features` analysed lipid features, `n_matched` carry one of
    `n_classes_present` classes of this glossary and `n_unmatched` carry a
    class it has no entry for". Then list `coverage$unmatched` as
    "Classes of this dataset without a glossary entry".
- The text is worded for both the report and the app. "This pipeline" refers
  to how the analysis reads a lipid name.

