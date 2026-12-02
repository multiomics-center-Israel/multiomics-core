# Documentation index

## Start here

- **Analysts:** [README](../README.md) → [Onboarding](onboarding.md) → [Input data](input_data.md).
- **Developers:** run an example first, then [Project structure](../PROJECT_STRUCTURE.md) → [Contributing](../CONTRIBUTING.md) → [Developer quickstart](developer_quickstart.md). Read [CLAUDE.md](../CLAUDE.md) before using AI coding agents.
- **Installation:** [Windows HTML installer](../INSTALL_GUIDE.html) (download/open locally), [manual setup](onboarding.md#1-get-the-code-and-the-r-environment), or [Docker](../DOCKER.md).

## Reference

Open these when you need them; you don't have to read them up front.

| Document | What it covers |
|---|---|
| [DOCKER.md](../DOCKER.md) | Running the pipeline in Docker (the config wizard is discontinued) |
| [mofa2_setup.md](mofa2_setup.md) | One-time Python setup for MOFA2 in multi-omics bundle mode (Windows and macOS), checks, and what happens when it is missing |
| [mummichog.md](mummichog.md) | Optional mummichog pathway analysis for metabolomics: models, outputs, and migrating from the removed python engine |
| [R/domain/multiomics/README.md](../R/domain/multiomics/README.md) | Multi-omics integration: the legacy and bundle routes, config, data flow, troubleshooting (some legacy output paths and file names are out of date) |
| [R/domain/metabolomics/README.md](../R/domain/metabolomics/README.md) | Metabolomics mode: preprocessing flow, `chosen_norm`, main targets, where the code lives |
| [CONTRACT_rnaseq_final_results.md](CONTRACT_rnaseq_final_results.md) | Columns of the RNA-seq final results and the run artefacts |
| [CONTRACT_metabolomics_de_and_final_results.md](CONTRACT_metabolomics_de_and_final_results.md) | Metabolomics DE column naming and the final results schema |
| [SHINY_PAYLOAD_HANDOFF.md](SHINY_PAYLOAD_HANDOFF.md) | What the pipeline emits for the Shiny app |
| [adr/](adr/README.md) | Architecture decision records: why the bundle hand-off, bundle mode, sample/contrast correspondence and per-engine integration are designed as they are |
| [DE_to_DA_rename_map.md](DE_to_DA_rename_map.md) | Impact survey for a possible DE → DA rename in metabolomics (nothing renamed yet) |

## Archive

Plans, handovers, audits and prompt logs that no longer describe the current
code live in [archive/](archive/README.md).
