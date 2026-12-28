# ADR 0011: The lipid class analysis of a paired study is paired

**Status:** Accepted. Amends decision 9 of [ADR 0010](0010-lipidomics-paired-differential-analysis.md).

## Context

ADR 0010 made lipidomics differential analysis paired on request and left the
class analysis unpaired, stating so in the report. The class analysis compares
per-sample totals (class abundance, chain saturation, chain length, per-class
chain profiles) between the same groups. In a paired study an unpaired test of
those totals counts the difference between subjects as noise, and its result
can disagree with the paired lipid-level analysis shown beside it.

## Decision

1. **One pairing configuration.** The class analysis reads `de.paired` and
   `de.pairing_col` through `lipid_de_pairing()`, the resolver differential
   analysis uses. There is no class-analysis pairing key.
2. **Totals are unchanged.** They are sums of normalized linear intensities per
   sample (ADR 0007), summed before any transformation, and tested on
   `log2(total + 1)`, as in an unpaired run.
3. **The paired engine of `de.method`.** `limma`: the subject as a fixed
   effect; `t_test`: paired t-test; `wilcoxon`: signed-rank test. The engines
   are those of ADR 0010; the class analysis adds no statistic of its own.
   An unpaired class analysis stays limma whatever `de.method` is.
4. **The reported effect is on the tested scale.** Every paired method tests
   `log2(total + 1)` and reports `log2FC` as a within-subject difference on
   that scale: the model coefficient for limma; for the paired tests the mean
   over the pairs of `log2(total_num + 1) - log2(total_den + 1)`. It is not
   log2 of a ratio of totals: when totals are small against the pseudocount of
   1 the two differ, and can differ in sign. No fold change is taken from a
   second matrix. An unpaired run already reports the limma coefficient on
   this scale.
5. **A paired class analysis needs intensities without missing values.**
   `category_totals()` leaves a missing intensity out of a total, so with
   missing values the two totals of a subject can be sums over different
   lipids, and a category missing altogether becomes a total of zero. When the
   normalized matrix of a paired run holds a missing value
   (`na_policy: keep`), the class analysis stops and says which settings
   remove them; it does not test totals that are not comparable. In a matrix
   without missing values a zero total is a measured zero (or, with
   `na_policy: zero`, a zero the configuration declared) and is the value 0 on
   the tested scale. Unpaired aggregation is not changed.
6. **Multiple testing is unchanged:** Benjamini-Hochberg within a contrast,
   across the categories of one analysis; untested categories are left out.
7. **The result says what ran.** A paired class result carries
   `pairing = list(column, method)`, and the report takes the name of the test
   from it. An unpaired result has no such element.

## Rationale

`category_contrast_stats()` is the single place every class-level statistic is
computed, so pairing it there covers all four analyses with one change.
Following `de.method` keeps the lipid-level and class-level tests of a paired
run the same kind of test. The class analysis applies its own log2 to the
totals, so paired limma's need for log2 data is met whatever
`normalization.transform` is.

## Alternatives considered

- **Fold change of a paired class test as the mean log2 ratio of the totals,**
  as for lipids in ADR 0010. Implemented first and replaced: the test runs on
  `log2(total + 1)`, so the two could disagree in sign for small totals.
- **Drop the pairs of a category that has a missing member,** or impute within
  the class analysis. A missing-data scheme of its own; a stop is simpler and
  cannot be overlooked.
- **Always blocked limma for paired class statistics,** mirroring the unpaired
  case. Simpler, but a run configured for a paired signed-rank test would
  report a moderated t-test at class level.
- **A separate class-analysis pairing key.** A second source of truth for the
  same design.

## Consequences

- A paired study with `na_policy: keep` and missing values left cannot run
  the class analysis; its differential analysis, which handles missing values
  per lipid, is not affected by this rule. The default `min_half` leaves no
  missing value.
- The class-level effect of a paired test (difference in `log2(total + 1)`)
  and the lipid-level one of ADR 0010 (log2 ratio of normalized intensities)
  are different definitions, each the effect its own test is about.
- The class over-representation test uses the lipids flagged by differential
  analysis, so it follows the paired analysis without a change of its own.
- Clustering, Random Forest, PLS-DA, biomarker and pathway analysis still
  treat samples as independent; PERMANOVA is still not run.

## References

- Issue #505; PR #535 (engines); PR #545 (paired differential analysis).
- `R/domain/lipidomics/05c_lipid_class_paired.R`,
  `R/domain/lipidomics/05_lipid_class_analysis.R`.
