# multiomics-core

A modular, configuration-driven R pipeline for RNA-seq, proteomics, metabolomics and multi-omics integration. [`{targets}`](https://books.ropensci.org/targets/) orchestrates the analysis; `renv` locks package versions.

## Start here

- **Run analyses:** [Onboarding](docs/onboarding.md) takes you from installation to a first synthetic example and your own project. No R code changes are needed. See [input data requirements](docs/input_data.md) before preparing your files.
- **Develop the pipeline:** run the example, then read [Project structure](PROJECT_STRUCTURE.md), [Contributing (Git cookbook)](CONTRIBUTING.md) and the [developer quickstart](docs/developer_quickstart.md). AI coding agents must follow [CLAUDE.md](CLAUDE.md).

**This repository is public.** Keep real data, per-project configs, credentials and results outside Git; never include them in public issues or PRs.

## Installation

Recommended native environment: **R 4.5.1** (recorded in [renv.lock](renv.lock)), **Bioconductor 3.22**, and matching **Rtools 4.5** on Windows. Docker uses R 4.5.2. Other R versions are not guaranteed to restore the same environment.

| Platform | Guide |
|---|---|
| Windows native installer | [INSTALL_GUIDE.html](INSTALL_GUIDE.html) (download/open locally in a browser) |
| macOS/Linux or manual RStudio setup | [Onboarding: installation](docs/onboarding.md#1-get-the-code-and-the-r-environment) |
| Docker | [Docker guide](DOCKER.md) |

> **The configuration wizards are discontinued.** `Rscript run.R --wizard`, `Rscript run.R --new`, `wizard.html` and the Windows wizard launchers now stop with a notice. Configure every run from a YAML template in [`config/templates/`](config/templates/), as described under [Run your own project](#run-your-own-project). Configs already written by a wizard still run with `--config`.

## Supported analyses

| Mode | Capabilities | Status |
|---|---|---|
| RNA-seq | Filtering, normalization, DESeq2, QC, clustering, pathway enrichment | Available |
| Proteomics | Filtering, normalization, multiple imputation, limma, QC, clustering, enrichment, PPI | Available |
| Metabolomics | Missingness filtering (no pipeline-level imputation), normalization review, optional drift correction, differential abundance, QC, feature selection, enrichment | Available |
| Multi-omics | Integration with DIABLO, MOFA2 and SNF. Two routes: **legacy** (single-omics modes in the same config) and **bundle mode** (`modes.multiomics.bundles`, reads finished single-omics bundles); see [the two routes](R/domain/multiomics/README.md#two-input-routes) | Under active development; bundle mode runs the engines, pathway steps, RNA-protein comparison and report |
| DE-table integration | Integration of previously computed DE tables | Available |
| Lipidomics | Filtering, normalization, QC (incl. pooled-QC CV), differential analysis, clustering, feature selection, lipid class analysis, HTML report, Excel results | Available; biomarker and pathway modules are opt-in and exploratory |

## Run your own project

1. Prepare [input data](docs/input_data.md) and copy the appropriate [config template](config/templates/) to your project folder outside the repository.
2. Set paths, metadata columns, contrasts and analysis parameters. Metabolomics defaults to normalization review (`chosen_norm: null`); choose a method for full analysis.
3. From the repository root, run the saved config:

   ```bash
   Rscript run.R --config "/absolute/path/to/config.yaml"
   ```

   The CLI selects a per-project/round targets store and checks some inputs. Use unique project/round identities. See [onboarding](docs/onboarding.md#4-running-the-pipeline) for interactive RStudio runs, cache details and limitations.

4. Review the log, QC, HTML report and exported tables. Results are under:

   ```text
   <project.dir>/<paths.out>/Results_<project.name>_<analysis_round>/<mode>/
   ```

   Full single-omics runs also define immutable bundle export targets for later integration. Bundles are under `<project.dir>/<paths.out>/bundles/<omics>/<bundle_id>/`; their completion is independent of reports. See [onboarding results](docs/onboarding.md#5-where-the-results-are).

## Optional features

- **MOFA2 (multi-omics, bundle mode):** needs a one-time Python 3.12 + `mofapy2==0.7.5` setup and `RETICULATE_PYTHON`; DIABLO and SNF need no Python. [MOFA2 setup](docs/mofa2_setup.md).
- **Mummichog:** disabled by default. When enabled, it runs in R (a reimplementation of MetaboAnalyst's MS Peaks-to-Pathways) with a metabolic model (`model_ref` or `model_json`); no Python is needed. The earlier python engine was removed (last in git tag `mummichog-python-engine-last`). [Mummichog guide](docs/mummichog.md).
- **Shiny:** the separate app consumes the exported RDS payload. [Payload contract](docs/SHINY_PAYLOAD_HANDOFF.md).

## Documentation and code

[Documentation index](docs/README.md) · [Project structure](PROJECT_STRUCTURE.md) · [Contributing](CONTRIBUTING.md)

The repository contains `R/` (analysis code), `config/templates/`, `data/example_*/` (synthetic examples), `docs/`, `tests/`, `_targets.R`, `run.R` and `renv.lock`. The code and lockfile are authoritative if documentation disagrees.
