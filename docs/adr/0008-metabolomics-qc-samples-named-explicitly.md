# ADR 0008: Metabolomics QC samples are named explicitly by the config

**Status:** Accepted.

## Context

Which metabolomics samples are pooled QC was decided by more than one rule.
The QC plots read `qc.qc_flag_column` as a flag or an exact value. Differential
abundance and QEA applied a name-based rule to the same column, and also to
the condition column and the sample IDs. The two could disagree, so a sample
could be dropped from the plots and kept in the test, or the reverse. The
name-based rule also removed any biological group whose name carried a token
such as `pool`, with only a count in the log.

## Decision

1. **One explicit definition.** A metabolomics sample is QC when its value in
   `qc.qc_flag_column` equals `qc.qc_flag_value`, ignoring case and surrounding
   spaces. Sample names, group names and unconfigured columns are not read.
2. **One reader.** `metab_qc_flag_mask()` is the only function that reads the
   two keys. Differential abundance, QEA/ssGSEA, clustering, the QC suite and
   the QC diagnostics take their QC samples from it.
3. **No silent default.** Both keys are required. Two explicit `null`s declare
   an experiment without QC samples. A missing key, or only one of the two, is
   rejected at config validation. A configured column absent from the metadata
   stops the run; a value no loaded sample carries gives one warning, when the
   data is loaded.
4. **Scope is metabolomics, and pooled QC only.** Blanks are expected to be
   removed before the table reaches the pipeline, or by `sample_filter`.

## Rationale

A missing key cannot be told apart from "no QC" unless "no QC" has to be
written, and reading it as "no QC" would put QC samples into the test of a
config that predates the keys. An error is visible; an extra design level is
not.

## Alternatives considered

- **Keep the name-based rule for the test and document it.** Rejected: it
  leaves two readers of one key, and a biological group can still be dropped
  by its name.
- **Defaults (`is_QC`, `"qc"`) when the keys are absent.** Rejected for the
  reason above.

## Consequences

- Existing metabolomics configs must add both keys before they run.
- Samples that used to leave the test only because of their name now stay.
  Projects that relied on that must name their QC samples in the config.
- Lipidomics is unchanged. It keeps `is_biological_sample()`, the name-based
  rule ADR 0007 adopted; that rule is no longer the one metabolomics applies.
  `filter_to_biological()` and `build_qc_subsets()` serve both: with an
  explicit mask they apply it, without one they apply the lipidomics rule.
- **Blank and other flag columns no longer exclude a sample from the test.**
  The name-based rule also dropped samples flagged in an `is_blank` column, and
  in `is_QC` whatever the config named. Now a flagged blank is analysed unless
  `sample_filter` removes it (`exclude_blanks`, off in the template) or it is
  removed before the table reaches the pipeline.
- A metabolomics bundle records the IDs of its QC samples
  (`pre$info$qc_samples`). The bundle input, when a bundle has no DE-tested
  samples to go by (pre-computed DE), excludes exactly those. A bundle without
  the record predates this decision and keeps the name-based rule, whatever QC
  keys its config carries: both keys existed before, with another meaning.
- **Runs without a metadata file are a known exception.** `build_minimal_meta()`
  still writes an `is_QC` column from sample names starting with "QC". That
  column counts as QC only if the config names it (`qc_flag_column: "is_QC"`),
  so the choice is explicit, but the values behind it are inferred from names.
  Such a run has no experimental groups and serves QC review. This predates
  the decision and was left as it is.
- Drift correction, the PQN pooled-QC reference and `sample_filter` keep their
  own keys.

## References

- `R/domain/metabolomics/00_inputs.R`: `metab_qc_flag_mask()`,
  `validate_metabolomics_config()`.
- `R/domain/metabolomics/03_differential.R`: `filter_to_biological()`.
- `R/domain/metabolomics/12_bundle.R`, `R/domain/multiomics/00b_bundle_inputs.R`:
  the recorded QC samples and their reader.
- `tests/testthat/test-metab-qc-samples.R`.
- ADR 0007 for the lipidomics rule.
