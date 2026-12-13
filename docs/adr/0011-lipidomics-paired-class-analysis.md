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
4. **Fold changes.** limma: the model coefficient on `log2(total + 1)`, as in
   an unpaired run. Paired tests: the mean within-subject log2 ratio of the
   totals over the tested pairs.
5. **Same pairs for the test and the fold change.** In a paired test, a pair
   with a zero total on either side has no log ratio and leaves both. A
   category left with fewer than two pairs is not tested. limma tests
   `log2(total + 1)`, where a zero total is the value 0, as it is unpaired.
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

- **Always blocked limma for paired class statistics,** mirroring the unpaired
  case. Simpler, but a run configured for a paired signed-rank test would
  report a moderated t-test at class level.
- **A separate class-analysis pairing key.** A second source of truth for the
  same design.

## Consequences

- With `na_policy: keep`, a lipid missing in a sample is left out of that
  sample's total, as before; a paired ratio then compares totals of different
  membership for that subject. This is the existing aggregation rule, now more
  visible. The default `min_half` leaves no missing value.
- The class over-representation test uses the lipids flagged by differential
  analysis, so it follows the paired analysis without a change of its own.
- Clustering, Random Forest, PLS-DA, biomarker and pathway analysis still
  treat samples as independent; PERMANOVA is still not run.

## References

- Issue #505; PR #535 (engines); PR #545 (paired differential analysis).
- `R/domain/lipidomics/05c_lipid_class_paired.R`,
  `R/domain/lipidomics/05_lipid_class_analysis.R`.
