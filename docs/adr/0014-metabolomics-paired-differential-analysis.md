# ADR 0014: Metabolomics paired differential analysis follows ADR 0010, with log2 required for every paired method

**Status:** Accepted. Decision 6 (no `de_model` for a paired run) awaits
confirmation from the Shiny app's owner.

## Context

Metabolomics studies, like lipidomics ones, can measure the same subjects in
more than one group. ADR 0010 set the rules for a paired lipidomics analysis
and the engines it uses, which already live in `R/domain/metabolomics/`. PR
#567 moved the lipidomics pairing rules and dispatch next to those engines
(`03d_de_pairing.R`) so metabolomics could reuse them unchanged.

Two things differ in metabolomics. First, there is no normalized linear-scale
matrix: unpaired t-test and Wilcoxon fold changes come from `expr_filt`, which
is filtered but not sample-normalized (the MetaboAnalyst convention).
ADR 0010 takes paired-test fold changes from normalized linear intensities,
and metabolomics has none. Second, metabolomics DE runs twice when mummichog
selects other identification levels (ADR 0012), and both runs have to test the
same design. Its `de_model` is also a contract: one limma fit with one
coefficient per contrast, which the Shiny app queries by contrast name.

## Decision

1. **Same opt-in, same engines and rules as ADR 0010.** `de.paired: true` with
   `de.pairing_col`; nothing is inferred and nothing falls back to unpaired.
   limma fits the subject as a fixed effect, `t_test` runs the paired t-test,
   `wilcoxon` the signed-rank test, and `t_test_equal` stops.
   `metab_de_pairing()` is the one reading of the metabolomics config, used by
   config validation, `mod_metabolomics_de()` and `run_metabolomics_de()`.
2. **Every paired method needs `preprocessing.transform: "log2"`.** This is
   checked on the configured transform with the preprocessing's default
   (`log2`), which guarantees a log2 tested matrix: the normalizations that
   ignore the setting always apply log2 themselves.
3. **Fold changes are within-subject and come from the tested matrix.**
   - limma: the model coefficient, the estimate its p-value tests (as in
     ADR 0010).
   - paired t-test and signed-rank test: the mean within-pair difference of the
     tested values (normalized, `log2(x + pseudocount)`), over the subjects with
     a value in both groups. These are the pairs the test uses; a feature with
     a single such subject has a fold change and no p-value.

   `expr_filt` is never used in a paired run. `de_input$fold_change_from`
   records the matrix (`expr_unscaled`).
4. **Pairing is applied in `run_metabolomics_de()`,** after the configured QC
   samples are removed, so QC samples need no subject ID. Mummichog's own
   population goes through the same function and is paired in the same way.
5. **Pre-computed DE tables cannot be paired.** `de.paired: true` with
   `files.de_table` stops: this run did not compute the tables and cannot say
   how they were tested.
6. **A paired run records no `de_model`.** The blocked fit is one model per
   contrast, with unnamed coefficients, so it does not meet the `de_model`
   contract. No single fit is substituted for them.
7. **Reports describe the run from `de_res`.** The report, run summary and
   Shiny payload (`analysis_info`, with the lipidomics field names) read
   `de_res$paired` and `de_res$pairing`, not the config. Only DE is paired:
   analyses that read its results (ORA, GSEA, mummichog) inherit the paired
   statistics, while PCA, clustering, Random Forest, PLS-DA, QEA and ssGSEA
   treat the samples as independent. The report says so.

## Rationale

The tested matrix is already normalized and log2, so its within-pair
difference is the within-subject log2 fold change of normalized intensities,
the effect a paired test is about. Taking it from `expr_filt` would describe
unnormalized data next to a p-value from normalized data. Requiring log2 for
every paired method keeps the unit a log2 fold change without converting from
log10 or glog10.

## Alternatives considered

- **Paired fold changes from `expr_filt`,** as a within-subject ratio of the
  filtered intensities. This matches the unpaired metabolomics convention, but
  the data are not normalized. Rejected.
- **Hand on the first contrast's blocked fit as `de_model`,** as lipidomics
  does. It breaks the metabolomics contract that coefficients are named by
  contrast. Rejected.

## Consequences

- Paired runs on log10, glog10 or untransformed data are not available.
- A paired run has no `de_model` in the Shiny payload until the app's owner
  settles what it should receive. Any Explorer change is coordinated
  separately.
- An unpaired run is unchanged. The payload gains an `analysis_info` key on
  every run (`paired: false` when unpaired).

## Amendment: subject as a random block (`de.pairing_model`)

Paired limma can also treat the subject as a random block:
`de.pairing_model: "duplicate_correlation"` fits `~ condition` with one
within-subject correlation estimated by `limma::duplicateCorrelation()`
(`fit_dupcor_limma_contrasts()`, `03e_differential_dupcor.R`). The default,
`"fixed_effect"`, is the model of decision 1 and is unchanged.

- Only limma has the choice; the paired tests and an unpaired run stop on
  `"duplicate_correlation"`.
- Each contrast is read as a coefficient, as for the fixed effect, so features
  with missing values are tested exactly.
- A pairing the conditions already separate (each subject in one condition
  only, or the pairing column being the condition) stops before fitting,
  through the core `block_encoded_in_design()`: limma would set the
  correlation to zero and fit as if unpaired.
- The run records the consensus correlation and the spread of the
  per-feature estimates (`de_res$pairing$correlation`), and the report states
  both with the assumption they rest on: one correlation for every feature,
  treated as known.
- Lipidomics keeps the fixed effect, the default of `run_paired_de()`;
  `lipid_de_pairing()` stops on any other `pairing_model`.

Why an option and not a replacement: with complete pairs the two models give
the same fold change and differ only in the variance. The random block gains
residual degrees of freedom (no parameter per subject) and uses subjects seen
in one group only; the fixed effect makes no assumption about how similar
features are. Which fits a study depends on its design and on how uniform the
within-subject correlation is, so the analyst chooses, and the report says
which ran.

## References

- ADR 0010 (lipidomics paired DE), ADR 0012 (feature populations).
- PRs #535, #545 (engines, lipidomics), #560 (mummichog populations), #567
  (shared pairing helpers).
- `R/domain/metabolomics/03d_de_pairing.R`, `R/domain/metabolomics/03_differential.R`,
  `R/domain/metabolomics/03e_differential_dupcor.R`.
