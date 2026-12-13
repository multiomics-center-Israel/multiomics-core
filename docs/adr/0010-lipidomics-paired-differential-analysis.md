# ADR 0010: Lipidomics paired differential analysis is an explicit opt-in with fixed subject effects

**Status:** Accepted. Decision 9 is amended by [ADR 0011](0011-lipidomics-paired-class-analysis.md): the class analysis of a paired study is paired too.

## Context

Some lipidomics studies measure the same subjects in more than one group
(before and after, two tissues of one animal). An unpaired test then counts the
difference between subjects as noise. PR #496 proposed paired designs inside a
lipidomics copy of the engines; ADR 0007 left them out, and issue #505 listed
what had to be right first: no silently dropped samples, no merged subject IDs,
no rank-deficient design passing, one variance estimate for the contrasts of a
run, and a report that names the test that ran.

Several stages have to agree on whether a run is paired and what its numbers
mean, so the answers are fixed here.

## Decision

1. **Explicit opt-in.** A run is paired only when `de.paired: true`, with
   `de.pairing_col` naming the metadata column that holds the subject. Nothing
   is inferred from a column name. `lipid_de_is_paired()` is the one reading of
   the flag and `lipid_de_pairing()` the one statement of the rules.
2. **No fallback.** A paired run that cannot be carried out stops: a missing
   pairing column, a sample without a subject ID, a subject repeated within a
   group (paired tests), a contrast the design cannot estimate (limma). It
   never continues unpaired.
3. **Separate engines.** `limma` fits the subject as a fixed effect
   (`fit_blocked_limma_contrasts()`); `t_test` runs the paired t-test and
   `wilcoxon` the signed-rank test (`de_paired_t_test()`,
   `de_paired_wilcoxon()`). The unpaired engines are not modes of these and are
   not changed. `t_test_equal` has no paired form and stops.
4. **Strict full-rank design for limma.** A design in which a group is
   confounded with the subjects is refused, even when a requested contrast
   happens to be estimable.
5. **Fold changes are within-subject, in log2 units.**
   - limma: the model coefficient, the estimate its p-value tests. Paired limma
     therefore requires a log2 transform; no fold change is computed apart from
     the model.
   - paired tests: the mean over the tested pairs of log2 of the ratio of a
     subject's normalized intensities (`expr_norm_lin`) in the two groups.

   This differs from the unpaired definition of ADR 0007 (ratio of group
   means). `de_res$fold_change_from` records which was used
   (`limma_blocked_model`, `paired_expr_norm_lin`).
6. **The fold change and the test of a lipid use the same observations.** The
   engines guarantee it; the pipeline and the report recompute neither a fold
   change nor a pair count. In a paired test, a pair with a missing or
   non-positive normalized intensity on either side has no log ratio and
   leaves both the test and the fold change of that lipid.
7. **A lipid that cannot be tested has no p-value** and is left out of the
   Benjamini-Hochberg adjustment: fewer than two complete pairs (paired tests);
   a contrast its observed values cannot estimate, or no residual degrees of
   freedom (limma).
8. **PERMANOVA is not run for a paired study,** and the reports say why. Its
   free permutation of group labels assumes independent samples.
9. **Only differential analysis uses the pairing.** Clustering, Random Forest,
   PLS-DA, class analysis, biomarker and pathway analysis treat samples as
   independent, and the report states this for a paired run.

## Rationale

A fixed subject effect needs no new dependency, handles incomplete and
replicated subjects, and with complete pairs and two groups reduces to the
paired t-test, which makes it checkable against `stats::t.test()`. Reporting
the coefficient keeps the fold change and the p-value about the same estimate.
Restricting limma to log2 is what lipidomics uses by default and removes the
unit conversion that glog10 does not have exactly. A within-subject fold change
is the effect a paired test is about; a ratio of group means can point the
other way when subjects differ in level.

## Alternatives considered

- **Subject as a random effect** (`limma::duplicateCorrelation`). Uses
  between-subject information, but assumes one correlation for all lipids and
  is not exact with missing values. Not needed for the designs at hand.
- **A separately computed fold change next to the limma p-value.** Implemented
  first in PR #535 and removed: it disagreed with the model for unbalanced or
  incomplete subjects and was missing for a contrast estimated through a third
  group.
- **Accept rank-deficient designs when the requested contrasts are estimable.**
  More permissive, harder to explain and to validate. Deferred.
- **Run the paired t-test for `t_test_equal`.** It would report a test under
  the name of another.
- **Extend PERMANOVA with restricted permutations.** Out of scope.

## Consequences

- A paired study with a subject measured in only one group keeps that sample
  in the limma model (it informs nothing about the contrast) and leaves it out
  of a paired test; the report gives the subjects per contrast.
- Paired limma on log10, glog10 or untransformed data is not available; the
  paired t-test and signed-rank test are.
- Paired class analysis is not part of this decision (issue #505, PR 3); until
  then class statistics of a paired study are unpaired, and the report says so.
- An unpaired run is unchanged, including its output fields.

## References

- Issue #505; PR #535 (engines); PR #496 (Ifat Gavish-Abramovich), where
  paired lipidomics designs were first proposed.
- ADR 0007 (unpaired fold changes, biological samples).
- `R/domain/metabolomics/03b_differential_blocked.R`,
  `R/domain/metabolomics/03c_differential_paired.R`,
  `R/domain/lipidomics/03b_de_pairing.R`, `R/domain/lipidomics/03_differential.R`.
