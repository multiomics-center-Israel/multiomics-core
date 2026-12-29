# ADR 0004: Per-engine integration targets with engine-specific sample rules, no imputation and explicit status

**Status:** Accepted. Implemented in PR #478 (WP4a), **not yet merged**.

## Context

On the legacy route, one `multiomics_integration` target runs feature
selection, DIABLO, SNF and MOFA2 in sequence. Editing any engine's settings
reruns all three, an engine failure becomes a warning and `NULL`, and MOFA2 uses
only the samples common to all omics and zero-fills missing values. Bundle mode
supplies a union-sample MAE ([ADR 0003](0003-canonical-samples-and-contrast-correspondence.md)),
which needs per-engine sample handling.

## Decision

Bundle mode only; **the legacy `multiomics_integration` path is unchanged**.

- **One target per engine** (MOFA2, DIABLO, SNF). Each reads only its own config
  slice: no other engine's block, no `methods`, no loader metadata. A software
  check per engine is re-run every time. Each engine target is a file target
  over what it wrote. The engines' own `run_*` and `write_*` functions are
  reused unchanged.
- **Sample rule per engine**, aligned on canonical IDs through `sampleMap`:
  - **MOFA2:** the union of samples, an unmeasured sample kept as **NA** (never
    0). It drops features with fewer than 3 observations or zero variance, and
    views that are unusable or not connected through at least 3 shared samples.
  - **DIABLO, SNF:** complete cases. Features with any missing value, then
    constant features, are dropped and counted. **Nothing is imputed.**
- **Feature selection** is label-free variance ranking, done per engine on the
  samples it analyses, after unusable features are dropped.
- **Seeds** are resolved once per engine slice. MOFA2 uses `mofa2.seed`, else
  `params.seed`.
- **Status contract:**
  - Every engine writes `engine_status.csv` (`ok`, `skipped` or `failed`,
    with the reason, counts and versions).
  - A failed engine records why, then its target errors, so it is retried and
    the other engines go on.
  - Per-engine records are primary. The combined CSV is optional after a failed
    or interrupted run.
  - A run with errored targets is never a completed integration, and a missing
    record is never success.
- **MOFA2 Python:**
  - Training goes through reticulate only, with an explicitly configured
    interpreter (`RETICULATE_PYTHON` or `RETICULATE_PYTHON_ENV`) and mofapy2 ≥
    0.7.5.
  - There is no basilisk fallback.
  - Python is never started when MOFA2 is not requested.

## Rationale

From the WP4a decisions recorded in PR #478 and its review threads: preserve legacy numerical results; never zero-fill or
impute measurements; keep selection label-free; let one engine's settings or
failure not affect the others; make a failure or a run with nothing integrated
impossible to mistake for success. Unattended runs must not provision Python:
mofapy2 0.7.5 trained, saved and reloaded on macOS, while 0.7.3 failed to save
the HDF5, and basilisk triggered a source build.

## Alternatives considered

- **Removing MOFA2's zero-fill on the legacy route too:** deferred to keep
  legacy numbers unchanged (issue #477).
- **Splitting the legacy target and seeding it explicitly, or leaving it
  unseeded:** neither adopted; legacy stays as it was.
- **Recording a failure with only a warning:** first approved, then changed so
  that the failed target errors and retries automatically. A retry token in the
  software target was rejected because it reran the engine once more after
  recovery.
- **`error = "null"`, so the combined status always exists:** not adopted. The
  per-engine records carry the contract.
- **Skipping DIABLO/SNF on any missing value and relying on MOFA2 for real
  data:** replaced by dropping incomplete features.
- **A `reticulate::py_require()`-managed Python for pipeline runs:** limited to
  interactive smoke tests, because it provisions on demand and depends on
  reticulate's cache.

## Consequences

- DIABLO and SNF analyse only fully observed features. Missingness that carries
  biology (for example below detection in one condition) is excluded from them;
  MOFA2 keeps it.
- The engines analyse different sample and feature sets.
- MOFA2 needs a one-time Python setup per machine
  (`R/domain/multiomics/README.md`).
- Editing any engine's code reruns all three engines, because they share one
  module function. Editing an engine's configuration reruns only that engine.

## References

- PR #478 (WP4a); issue #477.
- `R/domain/multiomics/04c_engine_inputs.R`,
  `R/modules/multiomics/02_mod_integration.R` (bundle-mode section),
  `R/pipeline/multiomics/00_pipe_multiomics.R` (`pipe_multiomics_bundle_engines()`),
  `R/domain/multiomics/04b_integration_mofa.R` (`keep_missing`, `hdf5_path`,
  `allow_basilisk`).
