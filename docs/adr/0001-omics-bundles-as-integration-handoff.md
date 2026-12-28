# ADR 0001: Omics bundles as the hand-off from single-omics runs to integration

**Status:** Accepted (WP1–WP2, merged)

## Context

On the legacy route, multi-omics integration reads the single-omics targets of
the same `{targets}` plan (`rna_pre`, `prot_de_res`, …), so integration and all
single-omics analyses must run together, in one project and one round. The
multi-omics MVP plan instead needs three single-omics runs, possibly from
different rounds, to each leave something an integration run can select and
trust later.

## Decision

Each single-omics run writes an **omics bundle**: a directory
`<root>/bundles/<omics>/<bundle_id>/` holding `manifest.json` (identity,
provenance, a sha256 per part), `checksums.sha256` (the manifest's sha256) and
`parts/<name>.rds`. Contract version 1.0.0.

- Bundles are **immutable**: a new run or any changed part gets a new ID, and an
  existing ID is never written over.
- Writes are **staged** in a hidden `.partial_*` folder, claimed atomically,
  with `checksums.sha256` moved in last; readers ignore a folder without it.
- Readers **verify** the manifest and every part they load.
- The core writer knows nothing about any omics; one assembler per omics builds
  the parts.
- In each single-omics pipeline the bundle is a `format = "file"` target with
  `error = "continue"`. It depends on the scientific inputs (preprocessing, DE,
  pathways), not on the reporting targets.

## Rationale

As recorded in the code: a half-written or edited bundle must never be read as
complete, and a bundle is valid to integrate as soon as its scientific inputs
exist, whether or not the HTML report rendered. A failed bundle write must not
stop the reporting targets either. It is recorded as an errored target, retried
on the next run, and reported by `run.R`.

## Consequences

- Integration reads explicit, versioned artefacts with provenance instead of
  live targets.
- Every run adds a bundle directory on disk.
- The checks guard integrity (accidental edits, damaged files, interrupted
  writes), **not deliberate tampering**: bundles are trusted team artefacts, and
  symbolic links under `parts/` are not resolved or checked.

## References

- PR #452 (core bundle contract), #459 (RNA-seq), #464 (proteomics),
  #469 (metabolomics); #578 (WP2d, lipidomics), selectable in bundle mode
  since WP3-Lipidomics.
- `R/core/20_omics_bundle.R`; assemblers `R/domain/rnaseq/13_bundle.R`,
  `R/domain/proteomics/12_bundle.R`, `R/domain/metabolomics/12_bundle.R`,
  `R/domain/lipidomics/16_bundle.R`; targets `rna_bundle`, `prot_bundle`,
  `metab_bundle`, `lipid_bundle` in `R/pipeline/*/`.
