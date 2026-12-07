# Input data: prepare your first project

A practical orientation, not an exhaustive schema. The [config templates](../config/templates/) and mode validators are authoritative. Keep real data outside the public repository. The synthetic excerpts below illustrate table shapes, not complete runnable datasets.

## Shared concepts

Expression/intensity tables contain features in rows and samples in columns, with feature IDs and annotations. Metadata contains one row per sample with unique IDs. A sample map, when needed, maps original matrix column names to unified metadata IDs. Match column names and group labels exactly, including case and spaces. Do not silently replace missing values with zeros.

Example metadata (excerpt):

| SampleID | Condition |
|---|---|
| CTRL_01 | Control |
| CTRL_02 | Control |
| CTRL_03 | Control |
| TRT_01 | Treatment |
| TRT_02 | Treatment |
| TRT_03 | Treatment |

Example contrasts:

| Contrast_name | Factor | Numerator | Denominator |
|---|---|---|---|
| Treatment_vs_Control | Condition | Treatment | Control |

`Factor` names the actual metadata group column. Positive logFC in an ordinary contrast means higher in the numerator group. Include batch, pairing and covariate columns when needed by the selected model; choose contrasts that match the biological design.

## RNA-seq

[RNA template](../config/templates/rna_config.yaml).

Raw counts (excerpt):

| gene_id | CTRL_01 | CTRL_02 | TRT_01 | TRT_02 |
|---|---:|---:|---:|---:|
| gene_1 | 24 | 30 | 52 | 49 |
| gene_2 | 102 | 110 | 89 | 91 |

Use nonnegative integer raw counts for count-based DE, not TPM or log-transformed expression. Set `modes.rna.files.counts`, metadata, contrasts where needed and optional sample map. Match `id_columns.gene_id`, `sample_col` and mapping columns; review design, filtering, normalization and annotation settings. For preprocessed input use the template's separate settings.

Small table-shape examples: [counts](../data/example_counts.csv) and [metadata](../data/example_meta.csv), not a verified end-to-end example.

## Proteomics

[Proteomics template](../config/templates/proteins_config.yaml) · [Bundled example files](../data/example_proteomics/proteomics/).

Intensity table (excerpt):

| Protein.Group | Protein.Names | Genes | First.Protein.Description | CTRL_01 | CTRL_02 | TRT_01 | TRT_02 |
|---|---|---|---|---:|---:|---:|---:|
| P00001 | Protein A | GENE1 | Example A | 1200 | 1100 | 3000 | 2900 |

Sample map (excerpt):

| sample_orig_name | SampleID |
|---|---|
| CTRL_01 | CTRL_01 |
| TRT_01 | TRT_01 |

Set `modes.proteomics.files.protein`, metadata, sample map and contrasts; match `id_columns` to your source. Set `engine` and `scale_in` for the actual data. Review filtering, imputation, DE design, batch correction and enrichment.

## Metabolomics

[Metabolomics template](../config/templates/metabolomics_template.yaml) · [Bundled example tables](../data/example_metabolomics/metabolomics/) (the wizard that loaded them is discontinued; no ready-made config ships for them).

Processed-wide intensity table (excerpt):

| feature_id | Name | m/z | RT [min] | CTRL_01 | CTRL_02 | TRT_01 | TRT_02 |
|---|---|---|---|---:|---:|---:|---:|
| METAB_001 | Example compound | 332.2859 | 10.79 | 680000 | 710000 | 350000 | 300000 |

The example metadata uses `sample_id` and `condition`. Set `effects.samples`, `effects.color`, `de.condition_column`, `clustering.group_col` and other metadata-dependent keys as appropriate. The contrast Factor must match the actual group column.

Set `input.format` (`processed_wide`, `cd_raw` or `multi_level`), `files.data` (or `data_dir` for multi-level), metadata, contrasts and `id_columns` to match the data. The pipeline generates internal feature IDs; check that original IDs are preserved. Use explicit QC/blank flags where appropriate, not biological group labels as a substitute. Review unmatched sample warnings, particularly for Compound Discoverer input.

The template defaults to normalization review (`preprocessing.chosen_norm: null`). Inspect QC, choose a justified normalization method and set `chosen_norm` before rerunning for DE and downstream analysis. See the [metabolomics domain guide](../R/domain/metabolomics/README.md).

## Before running

1. Check files exist relative to `project.dir/paths.raw`.
2. Match matrix sample columns to unique metadata IDs (after mapping where used).
3. Check groups, replicates, batch/pairing, contrast direction, input scale and mode-specific keys.
4. Review annotation/model resources if enabling enrichment and keep the exact config with the results.
5. Follow [onboarding](onboarding.md#4-running-the-pipeline); inspect warnings, QC and results before interpreting.
