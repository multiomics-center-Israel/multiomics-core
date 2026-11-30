# Developer quickstart

A guided exercise for a contributor with basic R and Git skills, with or without Claude Code.

1. Run the synthetic proteomics example using [onboarding](onboarding.md).
2. Read [Project structure](../PROJECT_STRUCTURE.md), [Contributing](../CONTRIBUTING.md) and [CLAUDE.md](../CLAUDE.md). Start a branch from an up-to-date main.
3. Trace objects through `_targets.R` → pipeline factory → modules → domain functions → core helpers. A target defines when; a function defines what.

## Example: adding a batch-correction plot

Expose an existing before/after batch-correction visualization in Shiny; do not change the correction algorithm or DE model.

### Inspect before editing

Trace `prot_pre_raw`, `prot_pre`, QC and Shiny export targets in [the proteomics factory](../R/pipeline/proteomics/00_pipe_proteomics.R). Use the actual store path printed by the run:

```r
store <- "_targets_..."  # substitute actual store
pre_raw <- targets::tar_read(prot_pre_raw, store = store)
pre <- targets::tar_read(prot_pre, store = store)
names(pre_raw)
names(pre)
```

The basic example may have batch correction disabled, so it cannot validate a real before/after correction. Locate existing plot objects and the per-omics Shiny export builder. Read the [canonical contract](../R/core/07_shiny_contract.R) and [payload handoff](SHINY_PAYLOAD_HANDOFF.md).

### Plan the change

Example prompt for Claude Code:

> Read CLAUDE.md, PROJECT_STRUCTURE.md and docs/SHINY_PAYLOAD_HANDOFF.md. Trace the existing proteomics before/after batch-correction QC plots and Shiny export. Propose the smallest additive payload change that reuses existing plot objects, preserves the scientific analysis and respects the contract. Identify files, dependencies, no-batch behavior and tests. Show the plan before editing.

Review the plan: confirm the source matrices and plot meaning; agree key names and types with the app owner. Avoid duplicate computation and preserve existing keys' meaning. New optional canonical keys must be handled consistently across builders, including NULL where not applicable.

### Validate

Review the diff and extend existing tests under `tests/testthat/`. Use the exact saved example config and store from your earlier run (the CLI sets its config environment variable only for its own process). From the repository root, run:

```r
cfg_path <- "path/to/saved_example_config.yaml" # substitute the actual path
stopifnot(file.exists(cfg_path))
Sys.setenv(MULTIOMICS_CONFIG = normalizePath(cfg_path))
targets::tar_validate()
targets::tar_outdated(store = store)
```

The default store is not the CLI's separate store; `store` must be the actual path set in the inspection step above (usually `_targets` for a plain interactive run). Run the relevant testthat tests. Test both enabled and disabled batch correction; check object type, meaning, and that plots display in the app environment.

Inspect an actual exported payload:

```r
payload <- readRDS("path/to/shiny_payload.rds") # substitute actual path
payload$payload_version
payload$payload_source
names(payload)
```

Check compatibility with the separately maintained app; pipeline tests alone do not prove the app works.

### Pull request

Follow the Git cookbook. Keep the diff small, describe what changed and what did not, list tests actually run and disclose what was not verified. Never commit real data.
