# ADR 0002: Bundle mode is an explicit input route, separate from the legacy route

**Status:** Accepted (WP3, merged; extended in WP4a)

## Context

With bundles available ([ADR 0001](0001-omics-bundles-as-integration-handoff.md)),
multi-omics integration needs a way to read them without breaking existing
configs, which integrate the single-omics targets of the same plan.

## Decision

- A multi-omics config that sets `modes.multiomics.bundles` uses **bundle
  mode**. It maps each omics to **one bundle directory, selected explicitly by
  path**. The latest bundle is never picked automatically.
- Bundle mode **cannot be combined with single-omics modes**: `_targets.R` stops
  when both are configured. Without `bundles`, the legacy route is planned
  exactly as before.
- Every bundle file (manifest, checksums, each part) and the sample-mapping
  file form one `format = "file"` target, so any change reruns the loader. The
  loader then validates every part, and a changed part fails its checksum.
- Bundle mode has its own configuration rules
  (`validate_multiomics_bundle_config()`). Since WP4a the validator returns
  before the legacy checks and writes no legacy defaults into the config.

## Rationale

Selecting by path keeps an integration run reproducible: it names exactly what
it integrates. Keeping the two routes apart means legacy configs are unaffected
and no run can silently mix live single-omics targets with bundles.

## Consequences

- Two input routes coexist until the legacy route is retired (a later work
  package, after a parallel run).
- A bundle-mode config is valid without single-omics modes.

## References

- PR #474 (WP3), PR #478 (WP4a, validator early return).
- `_targets.R` (bundle-mode block), `R/domain/multiomics/00b_bundle_inputs.R`,
  `R/domain/multiomics/90_config_validate.R`,
  `R/pipeline/multiomics/00_pipe_multiomics.R` (`pipe_multiomics_bundle_inputs()`).
