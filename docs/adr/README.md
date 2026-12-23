# Architecture Decision Records

Short records of significant architectural decisions: what was decided, why,
and what it costs. They explain reasoning; the code and the READMEs explain how
things work. Guidance on when to write one is in [CLAUDE.md](../../CLAUDE.md#architecture-decision-records).

| ADR | Decision | Status |
|---|---|---|
| [0001](0001-omics-bundles-as-integration-handoff.md) | Single-omics runs hand off to integration through immutable, checksummed omics bundles | Accepted |
| [0002](0002-bundle-mode-explicit-input-route.md) | Multi-omics bundle mode is an explicit input route, separate from the legacy route | Accepted |
| [0003](0003-canonical-samples-and-contrast-correspondence.md) | Samples link by canonical ID into a union MAE; contrasts pair by key in a recorded direction | Accepted |
| [0004](0004-per-engine-integration-targets.md) | Each integration engine is its own target, with its own sample rule, no imputation and an explicit status | Accepted (implemented in PR #478, not yet merged) |
| [0005](0005-diablo-exploratory-integration-not-da-evidence.md) | DIABLO is exploratory supervised integration; its loadings, top features and cross-omics links are not differential-abundance evidence | Accepted |
| [0006](0006-remove-commentary-ai-and-services-layer.md) | Reports are deterministic: no AI commentary, AI summaries, PowerPoint decks or `R/services/` layer | Accepted |
| [0007](0007-lipidomics-biological-samples-and-fold-changes.md) | Lipidomics group analyses read one biological-samples view; fold changes and class totals describe normalized data | Accepted |
| [0008](0008-metabolomics-qc-samples-named-explicitly.md) | Metabolomics QC samples are named explicitly by two required config keys, read by one function | Accepted |
| [0009](0009-proteomics-local-kegg-through-shared-annotation-loader.md) | Proteomics reads KEGG from local annotation tables through the loader RNA uses; its statistical engine, GO and Reactome sources are unchanged | Accepted (implementation tracked in #543) |
| [0010](0010-lipidomics-paired-differential-analysis.md) | Lipidomics paired differential analysis is an explicit opt-in with fixed subject effects; fold changes are within-subject and PERMANOVA is not run | Accepted (decision 9 amended by 0011) |
| [0011](0011-lipidomics-paired-class-analysis.md) | The lipid class analysis of a paired study tests its totals with the paired engine of `de.method`, under the same pairing keys | Accepted |
| [0012](0012-metabolomics-feature-populations.md) | The main metabolomics analysis and mummichog can run on different identification levels; a mummichog population of its own is normalized and tested on its own | Accepted |
| [0013](0013-rnaseq-canonical-clustering-follows-batch-correction.md) | RNA-seq display values and clustering are batch-corrected when the correction protects the clustering group, signalled by `qc_keys_corrected` as in proteomics | Accepted |
| [0014](0014-metabolomics-paired-differential-analysis.md) | Metabolomics paired differential analysis follows ADR 0010; every paired method needs log2, fold changes come from the tested matrix, and a paired run has no `de_model` | Accepted (decision 6 awaits the Shiny owner) |
| [0015](0015-partition-row-order-decided-in-the-pipeline.md) | The row order of the partition heatmap is decided once, in the pipeline, and carried in the payload as `clust_partition_order` | Accepted (not yet read by the app) |

## Format

One file per decision, `NNNN-short-title.md`, numbered in order. Sections:
**Status**, **Context**, **Decision**, **Rationale**, **Alternatives considered**
(only those actually discussed), **Consequences**, **References** (PRs, code).

An accepted ADR is not rewritten to describe a new decision. Write a new ADR,
set the old one's status to `Superseded by NNNN`, and link both ways.
