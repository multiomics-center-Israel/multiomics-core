# Multi-Omics Integration Domain

> **Reference, not a new-user quickstart.** Integration is under active development. Most of this page describes the **legacy route**; some of its method descriptions, configuration examples and output filenames are historical and not revalidated. The **bundle route** is summarised in [Two input routes](#two-input-routes). Read [onboarding](../../../docs/onboarding.md#4-running-the-pipeline) for current limitations.

This directory contains the multi-omics integration functionality for the `multiomics-core` pipeline. It enables joint analysis of 2+ omics layers (RNA-seq, proteomics, metabolomics; lipidomics on the bundle route only) to identify coordinated molecular changes across biological scales.

## Two input routes

Which route runs depends on the config. The two are never mixed: a bundle-mode config that also defines `rna`, `proteomics`, `metabolomics` or `lipidomics` modes stops at planning time.

| | Legacy route | Bundle route |
|---|---|---|
| Config | `modes.multiomics` **plus** at least two single-omics modes in the same file | `modes.multiomics.bundles` (one bundle directory per omics, given by path), **no** single-omics modes |
| Input | This run's single-omics targets (`rna_pre`, `prot_de_res`, …); RNA-seq, proteomics, metabolomics | Finished, checksummed bundles from earlier single-omics runs; RNA-seq, proteomics, metabolomics and lipidomics |
| Samples | Harmonised MAE, samples common to all omics | Union-sample MAE linked by canonical IDs; each engine applies its own sample rule |
| Engines | One `multiomics_integration` target (DIABLO, SNF; MOFA2 if listed) plus concordance, enrichment, consensus, report | One target per engine (`multiomics_mofa`, `multiomics_diablo`, `multiomics_snf`), each writing `integration/<engine>/engine_status.csv`; then `multiomics_report` (see [Bundle-mode report](#bundle-mode-report)) |
| Feature selection | `variance`, `de` or `combined` | `variance` only, so labels are never used |
| MOFA2 | Missing values set to 0 (issue #477); may fall back to basilisk | Missing values kept as NA; needs `RETICULATE_PYTHON` ([MOFA2 setup](../../../docs/mofa2_setup.md)); never basilisk |
| Defined in | `pipe_multiomics()`, `mod_multiomics_integration()` | `pipe_multiomics_bundle_inputs()`, `00b_bundle_inputs.R`, `04c_engine_inputs.R`, `mod_multiomics_engine()` |

A minimal bundle-mode config (the paths are placeholders):

```yaml
project: { dir: "/abs/path/to/integration_project", name: "Integ", analysis_round: "R1" }
paths:   { raw: "data", out: "outputs" }
modes:
  multiomics:
    bundles:
      proteomics:   "/abs/path/outputs/bundles/proteomics/<bundle_id>"
      metabolomics: "/abs/path/outputs/bundles/metabolomics/<bundle_id>"
    # optional: samples (file, biological), contrasts, organism, integration (methods, mofa2, diablo, snf)
```

A lipidomics bundle (`lipidomics: "<path>"`) is selected like the others. Three things differ from the other omics, all decided by the bundle rather than guessed:

- **Samples:** its analysis samples are all of its samples. The bundle holds the biological-samples view the run's DE tested ([ADR 0007](../../../docs/adr/0007-lipidomics-biological-samples-and-fold-changes.md)), so pooled QC, QC and blank samples never enter.
- **Organism:** a lipidomics run records none. With a lipidomics bundle selected, set `organism`; it must agree with any organism the other bundles recorded. `modes.lipidomics.pathway.organism` configures the optional pathway module and is never read as the organism of the data.
- **Contrasts and DE:** its recorded contrasts (`label`, `expression`, `condition_column`) give the direction, as for metabolomics. Its native DE tables are read as stored (`feature_id`, `logFC`, `P.Value`, `adj.P.Val`; `statistic` only for limma and the t-tests). Lipids its run did not test are left out. Each lipid keeps its annotation (name, class) in the MAE.

Why the bundle route is designed this way: [ADR 0002](../../../docs/adr/0002-bundle-mode-explicit-input-route.md), [ADR 0003](../../../docs/adr/0003-canonical-samples-and-contrast-correspondence.md) and [ADR 0004](../../../docs/adr/0004-per-engine-integration-targets.md).

## Architecture

The multi-omics domain follows the same layered architecture as single-omics modes:

```
R/domain/multiomics/   → Domain logic (integration algorithms)
R/modules/multiomics/  → Target-ready wrappers
R/pipeline/multiomics/ → {targets} orchestration
```

## Domain Files (R/domain/multiomics/)

| File | Purpose |
|------|---------|
| `00_inputs.R` | Load preprocessed data from single-omics pipelines (legacy route) |
| `00b_bundle_inputs.R` | Bundle route: load and validate bundles, link samples, pair contrasts, build the union MAE |
| `01_id_mapping.R` | Gene-protein ID mapping via symbols or custom file |
| `02_mae.R` | MultiAssayExperiment construction & feature harmonization |
| `03_feature_selection.R` | Select informative features for integration (DE/variance-based) |
| `04_integration_diablo.R` | DIABLO (mixOmics) supervised integration |
| `04b_integration_mofa.R` | MOFA2 (factor analysis; Python backend) |
| `04c_engine_inputs.R` | Bundle route: per-engine sample alignment, input checks, MOFA2 backend check |
| `05_integration_snf.R` | SNF (Similarity Network Fusion) unsupervised clustering |
| `06_concordance.R` | RNA-protein concordance analysis |
| `07_enrichment.R` | Cross-omics pathway enrichment (Fisher's method) |
| `08_report.R` | Multi-omics HTML report generation |
| `08b_bundle_report.R` | Bundle route: facts for the report from the bundles, samples and contrasts |
| `08c_engine_records.R` | Bundle route: what the engines recorded (status, features, settings, files) |
| `08d_engine_results.R` | Bundle route: the completed engines' result tables, read for the report |
| `08e_lipid_class_summary.R` | Bundle route: lipid class of the MOFA2 and DIABLO lipid features, counted for the report |
| `report_template_multiomics_bundles.Rmd` | Bundle route: report template; displays the facts, computes nothing |
| `90_config_validate.R` | Config validation for multi-omics mode |

## Module Files (R/modules/multiomics/)

| File | Purpose |
|------|---------|
| `01_mod_harmonization.R` | Harmonize data → build MAE → gene-protein mapping |
| `02_mod_integration.R` | Run DIABLO/SNF integration with feature selection |
| `03_mod_concordance.R` | Concordance analysis across omics |
| `04_mod_enrichment.R` | Cross-omics pathway meta-analysis |
| `05_mod_report.R` | Generate the integration report, legacy and bundle route |

## Pipeline Orchestration (R/pipeline/multiomics/)

`00_pipe_multiomics.R` defines the {targets} pipeline:

```
harmonization → de_results → enrichment_results
    ↓               ↓              ↓
    └──> integration ──────────────┘
         (DIABLO/SNF)
              ↓
         concordance + cross_enrichment
              ↓
           report
```

This is the legacy route: the plan adds it when a multiomics block and at least two eligible single-omics modes are configured, building dependencies in the same plan. Metabolomics in normalization-review mode supplies no integration layer. The bundle route uses `pipe_multiomics_bundle_inputs()` instead (see [Two input routes](#two-input-routes)).

## Data Flow

### 1. Harmonization
- Loads preprocessed data from `rna_pre`, `prot_pre`, `metab_pre` targets
- Validates sample overlap (requires ≥3 common samples)
- Builds gene-protein mapping (symbol-based or custom file)
- Constructs `MultiAssayExperiment` (MAE) with aligned samples

### 2. Feature Selection
- **DE-based**: Select top differentially expressed features per omics
- **Variance-based**: Select high-variance features (default)
- **Combined**: Union or intersection of DE + variance

### 3. Integration Methods

#### DIABLO (mixOmics)
- **Type**: Supervised (requires condition labels)
- **Method**: Partial Least Squares Discriminant Analysis (PLS-DA) for multi-block data
- **Output**:
  - Sample scores (latent components)
  - Feature loadings (contribution to each component)
  - Circos plot (cross-omics correlations)
  - Cross-validation performance

#### SNF (Similarity Network Fusion)
- **Type**: Unsupervised
- **Method**: Fuses patient similarity networks from each omics
- **Output**:
  - Fused similarity network
  - Spectral clustering assignments
  - Silhouette scores (cluster quality)

### 4. Concordance Analysis
- Compares logFC patterns between RNA and protein
- Classifies features as: concordant, discordant, RNA-only, protein-only
- Computes Pearson correlation of logFC values

### 5. Cross-Omics Enrichment
- Identifies pathways consistently dysregulated across omics
- Combines p-values using Fisher's method
- Generates heatmap of pathway significance across layers

## Configuration

Legacy route: add a `multiomics` mode to your config YAML, alongside the single-omics modes. For the bundle route, see [Two input routes](#two-input-routes).


```yaml
modes:
  # ... rna, proteomics, metabolomics configs ...

  multiomics:
    # Gene-protein mapping
    gene_protein_mapping_file: null  # or "path/to/mapping.csv"
    require_one_to_one_mapping: false

    # Feature selection
    feature_selection:
      method: "variance"  # "de", "variance", "combined"
      top_n: 500

    # Integration methods
    integration:
      methods: ["DIABLO", "SNF"]

      diablo:
        ncomp: 2
        design_matrix: "full"
        cv_folds: 5

      snf:
        K: 20
        alpha: 0.5
        n_clusters: 2

    # Condition for supervised methods
    condition_column: "condition"

    # Cross-omics enrichment
    enrichment:
      run_enrichment: true
```

See `config/templates/multiomics_config.yaml` as a reference only; it is not runnable as shipped (see onboarding for the known missing proteomics imputation settings).

## Requirements

### R Packages
- **Core**: `MultiAssayExperiment`, `SummarizedExperiment`
- **Integration**: `mixOmics` (DIABLO), `SNFtool` (SNF), `MOFA2` (MOFA2; also needs Python, see below)
- **Utilities**: `dplyr`, `ggplot2`, `pheatmap`, `cluster`

### MOFA2 (bundle route)
- R package `MOFA2` (from `renv.lock`) and a Python 3.12 virtual environment with `mofapy2==0.7.5`, named in `RETICULATE_PYTHON`. Step-by-step for Windows and macOS: [MOFA2 setup](../../../docs/mofa2_setup.md).
- The pipeline never installs Python and never falls back to basilisk in the bundle route. Without the setup, MOFA2 is skipped with the reason in its `engine_status.csv`, and DIABLO and SNF still run.

### Prerequisites (legacy route)
- At least 2 single-omics modes configured (`rna`, `proteomics`, `metabolomics`)
- Configure the individual omics in the same plan; targets builds their required dependencies.
- ≥3 common samples across omics layers

## Running the Pipeline

```r
# Set config with multi-omics mode enabled
Sys.setenv(MULTIOMICS_CONFIG = "config/multiomics_example.yaml")

# Run pipeline
library(targets)
tar_make()

# Visualize DAG
tar_visnetwork()

# Read results
mae <- tar_read(multiomics_harmonization)$mae
diablo_res <- tar_read(multiomics_integration)$diablo_results
snf_res <- tar_read(multiomics_integration)$snf_results
```

## Outputs

The current results root is `<project.dir>/<paths.out>/Results_<project.name>_<analysis_round>/multiomics/`. The historical layout below is illustrative, not a current output contract:

```
multiomics/
├── gene_protein_mapping.csv
├── integration/
│   ├── diablo/
│   │   ├── diablo_sample_plot.png
│   │   ├── diablo_circos_plot.png
│   │   ├── diablo_scores_*.csv
│   │   └── diablo_top_features_*.csv
│   └── snf/
│       ├── snf_network_heatmap.png
│       ├── snf_clusters.csv
│       └── snf_silhouette_scores.csv
├── concordance/
│   ├── concordance_rna_protein.png
│   └── concordance_transcriptomics_vs_proteomics.csv
├── cross_enrichment/
│   ├── cross_omics_pathway_heatmap.png
│   └── cross_omics_pathways_meta_analysis.csv
└── report_multiomics.html
```

### Bundle-mode report

`multiomics_report` writes `multiomics/report_multiomics.html`: inputs, sample availability, engine status, selected features, a results tab per engine (its own plots and tables), a descriptive cross-method summary, output files, methods and provenance.

- `integration/engine_status.csv` alone decides which engines have results. Files left in the folder of an engine that did not complete are counted, not listed.
- The status is re-read on every run, so the report is written again after an engine fails and never keeps showing its earlier success.
- No engine target depends on the report, so changing the report or its template reruns no engine.
- An output of a completed engine is written, missing, or not applicable (a plot of a factor the model does not have). Only written ones are linked, relative to the report's folder; the report itself stays self-contained.
- Results are shown as the engines wrote them. The cross-method summary places the methods side by side; it computes no consensus, agreement score or test.
- Contrasts are shown by their levels (`Trt_vs_Ctl`), not by the internal canonical key.
- A layer's paired or blocked DE is reported as its own. The engines do not model pairing, and pairing across layers counts as compared only when its variable is declared in `samples.biological`.
- Settings are shown as requested, and as used only where the run recorded it. Anything without a record is shown as "Not recorded".
- Rendering needs pandoc, which RStudio includes. In a plain terminal, `rmarkdown::pandoc_available()` must return `TRUE`.

## Future Enhancements

- **MOFA2 on the legacy route**: still zero-fills missing values (issue #477) and may fall back to basilisk; bundle mode does neither (see [Two input routes](#two-input-routes))
- **Advanced report template**: R Markdown with detailed method descriptions
- **Stability analysis**: Bootstrap validation of integration results
- **Network analysis**: Cross-omics regulatory networks
- **Executive summary**: AI-powered interpretation of integration results

## Troubleshooting

### "No common samples found"
- Check sample ID column names match across omics metadata
- Verify sample naming is consistent (e.g., underscores vs hyphens)

### "Cannot find logFC columns"
- Ensure single-omics DE analysis completed successfully
- Check that DE results have `logFC` or `log2FoldChange` columns

### "mixOmics package not installed"
- Install with: `BiocManager::install("mixOmics")`

### "SNFtool package not installed"
- Install with: `install.packages("SNFtool")`

## References

1. **DIABLO**: Singh et al. (2019). DIABLO: an integrative approach for identifying key molecular drivers from multi-omics assays. *Bioinformatics*.
2. **SNF**: Wang et al. (2014). Similarity network fusion for aggregating data types on a genomic scale. *Nature Methods*.
3. **MultiAssayExperiment**: Ramos et al. (2017). Software for the integration of multi-omics experiments in Bioconductor. *Cancer Research*.
