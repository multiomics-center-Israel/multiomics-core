# Multi-Omics Integration Domain

> **Reference for existing integration, not a new-user quickstart.** Integration is under active development. Some method descriptions, configuration examples and individual output filenames below are historical and not revalidated. Read [onboarding](../../../docs/onboarding.md#4-running-the-pipeline) for current limitations. Bundle exports are available; do not assume this integration implementation consumes bundles.

This directory contains the multi-omics integration functionality for the `multiomics-core` pipeline. It enables joint analysis of 2+ omics layers (RNA-seq, proteomics, metabolomics) to identify coordinated molecular changes across biological scales.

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
| `00_inputs.R` | Load preprocessed data from single-omics pipelines |
| `01_id_mapping.R` | Gene-protein ID mapping via symbols or custom file |
| `02_mae.R` | MultiAssayExperiment construction & feature harmonization |
| `03_feature_selection.R` | Select informative features for integration (DE/variance-based) |
| `04_integration_diablo.R` | DIABLO (mixOmics) supervised integration |
| `05_integration_snf.R` | SNF (Similarity Network Fusion) unsupervised clustering |
| `06_concordance.R` | RNA-protein concordance analysis |
| `07_enrichment.R` | Cross-omics pathway enrichment (Fisher's method) |
| `08_report.R` | Multi-omics HTML report generation |
| `90_config_validate.R` | Config validation for multi-omics mode |

## Module Files (R/modules/multiomics/)

| File | Purpose |
|------|---------|
| `01_mod_harmonization.R` | Harmonize data → build MAE → gene-protein mapping |
| `02_mod_integration.R` | Run DIABLO/SNF integration with feature selection |
| `03_mod_concordance.R` | Concordance analysis across omics |
| `04_mod_enrichment.R` | Cross-omics pathway meta-analysis |
| `05_mod_report.R` | Generate final integration report |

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

The current plan adds integration when a multiomics block and at least two eligible single-omics modes are configured, building dependencies in the same plan. Metabolomics in normalization-review mode supplies no integration layer.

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

Add a `multiomics` mode to your config YAML:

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
- **Integration**: `mixOmics` (DIABLO), `SNFtool` (SNF)
- **Utilities**: `dplyr`, `ggplot2`, `pheatmap`, `cluster`

### MOFA2 Python environment (bundle mode)

In bundle mode, MOFA2 trains through **reticulate only**, using a Python you have configured explicitly. The pipeline never installs or provisions Python, and never falls back to basilisk. Without a configured Python, MOFA2 is recorded as `skipped`, or as `failed` when `integration.methods` names it, with the reason in `integration/mofa/engine_status.csv`. Python is not started at all unless MOFA2 is requested.

Requirements: the R package `MOFA2` (from `renv.lock`), and a Python 3.12 environment with **mofapy2 >= 0.7.5** (0.7.3 fails to save the HDF5 model). Set up once per machine; neither `uv` nor conda is needed.

1. Install Python 3.12 (python.org installer, or your package manager), then create a dedicated environment.

   macOS / Linux (Terminal):
   ```sh
   python3.12 -m venv ~/.venvs/mofa
   ~/.venvs/mofa/bin/python -m pip install "mofapy2==0.7.5"
   ```
   Windows (PowerShell; `py` is the launcher the python.org installer adds):
   ```powershell
   py -3.12 -m venv $env:USERPROFILE\.venvs\mofa
   & "$env:USERPROFILE\.venvs\mofa\Scripts\python.exe" -m pip install "mofapy2==0.7.5"
   ```
2. Point R at it by adding one line to your user `~/.Renviron`, then restart R. The pipeline never edits this file.
   ```
   RETICULATE_PYTHON=/Users/<you>/.venvs/mofa/bin/python              # macOS
   RETICULATE_PYTHON=C:/Users/<you>/.venvs/mofa/Scripts/python.exe     # Windows
   ```
   `RETICULATE_PYTHON_ENV` (the environment directory) works too.
3. Check it from R, in the project directory (this starts the configured Python):
   ```r
   source("tests/testthat/helper.R")        # loads R/
   mofa_backend(function(p) requireNamespace(p, quietly = TRUE))
   # $problem NULL and $description "Python 3.12.x, mofapy2 0.7.5 via reticulate" = ready
   ```

**Interactive smoke tests only:** `reticulate::py_require("mofapy2==0.7.5")` builds a temporary, reticulate-managed Python environment (it downloads uv, Python and packages into reticulate's cache when needed). It is handy for a quick check in a console session, but bundle-mode pipeline runs do not use it. It provisions on demand, depends on a cache path that can change, and needs the network when the cache is empty. Calling it does not enable bundle-mode MOFA2: without `RETICULATE_PYTHON` (or `RETICULATE_PYTHON_ENV`), MOFA2 is still skipped.

### Prerequisites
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

## Future Enhancements

- **MOFA2 on the legacy route**: still zero-fills missing values (issue #477) and may fall back to basilisk; bundle mode does neither (see "MOFA2 Python environment")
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
