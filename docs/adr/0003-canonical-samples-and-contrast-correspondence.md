# ADR 0003: Canonical samples, a union MAE, and contrasts paired by key

**Status:** Accepted (WP3, merged)

## Context

Bundles come from separate runs, so the same biological sample can carry
different IDs, the omics can cover different samples, and their DE contrasts can
be named or oriented differently. Integration needs one rule for which samples
and contrasts correspond.

## Decision

**Samples**
- A **canonical ID** is one biological sample at one sampling time. Without
  `samples.file`, each bundle's own IDs are the canonical IDs. With a mapping
  file, it must be **one-to-one** over each omics' analysis samples.
- For metabolomics, the analysis samples are the ones DE tested
  (`de_input$samples`), else the recorded `filter_to_biological()` rule. QC,
  blank and pool samples never enter.
- Declared **biological variables** (`samples.biological`; by default only
  `condition`) must agree for a canonical ID measured by more than one omics. A
  value missing in one omics is counted, not treated as a conflict. Technical
  variables stay per omics as `<assay>_<column>` and are never compared.
- The result is a **union-sample MultiAssayExperiment without feature
  harmonisation**. Each assay keeps its bundle's own column names, `sampleMap`
  links them to canonical IDs, nothing is padded, and the overlap is recorded,
  with no minimum.

**Contrasts**
- Contrasts pair **by key, never by position**. Without a `contrasts:` map,
  every bundle must hold the same set or the run stops. A map may declare a
  contrast for only some omics. Left-out and absent contrasts are recorded, and
  a single-layer contrast is marked `cross_omics = FALSE`.
- **Direction** comes from what each bundle recorded, or an explicit
  declaration. A reversed direction stops the run. **Nothing is flipped.**

**Also checked:** organisms must agree, and an unknown organism must be
declared. Proteomics DE is read from the unrounded `log2FC.imputs`, with no limma
recomputation. Numeric protein IDs are mapped only when annotations confirm the
mapping.

## Rationale

These rules make every correspondence either recorded in the bundles or
declared in the config, never guessed, and they stop rather than silently drop
or flip.

## Alternatives considered

- *Require every `contrasts:` entry to cover all selected omics* (raised in
  review of #474). Not adopted: the approved plan allows contrasts present in
  only some omics when the map declares it. Such contrasts are recorded and
  flagged instead.

## Consequences

- Assays are not column-aligned, so each consumer must align samples through
  `sampleMap` (see [ADR 0004](0004-per-engine-integration-targets.md)).
- Configs with renamed samples or partial contrast sets need an explicit
  mapping.

## References

- PR #474 (WP3). WP3-Lipidomics applies these rules to lipidomics bundles:
  their analysis samples are the bundle's biological-samples view, their
  organism is always declared, and their direction comes from the recorded
  `expression`, as for metabolomics.
- `R/domain/multiomics/00b_bundle_inputs.R` (`link_bundle_samples()`,
  `build_mae_from_bundles()`, `resolve_bundle_contrasts()`,
  `standardize_bundle_de()`).
