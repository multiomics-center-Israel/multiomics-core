# ADR 0015: The row order of the partition heatmap is decided in the pipeline and carried in the payload

**Status:** Accepted. The Shiny app does not read the new key yet; that is a
separate change in its own repository.

## Context

Partition clustering assigns features to clusters on group means. Within a
cluster the rows should follow the similarity of the features across samples.
Until now each place that shows these rows decided the order itself:

- the combined heatmap (reports, payload figure) used feature-ID order;
- the per-cluster heatmap files used pheatmap's clustering (Euclidean distance,
  complete linkage);
- `Partition_Order` in the DE workbook ranked by the hierarchical clustering of
  all DE features together;
- the app's interactive per-cluster heatmap clusters the rows again, with
  1 - Pearson correlation and Ward.D2.

The same cluster therefore appeared in up to four orders.

## Decision

1. **One function decides the order.** `build_partition_row_layout()` clusters
   the features of each cluster on their values per sample, with 1 - Pearson
   correlation as the distance and Ward.D2 linkage. Each correlation uses the
   samples both features were observed in. Every view reads the result.
2. **What cannot be drawn is not ordered.** Rows with zero or undefined
   variance are left out before the trees and gaps are computed. They keep their
   cluster assignment.
3. **Feature-ID order is a fallback only** for a cluster whose tree cannot be
   computed, and the log says so.
4. **The payload carries the order** as the optional key
   `clust_partition_order`. It does not depend on the hierarchical step.
   `clust_partition` is unchanged.
5. **Consumers use a valid order as it is.** They subset it to the features they
   show, without reordering, clustering again or adding features back. Missing
   or `NULL` means the earlier behaviour; an invalid value means a warning and
   that same fallback.

## Rationale

- 1 - Pearson correlation with Ward.D2 is the method of the original analysis
  code and of the app. Euclidean distance with complete linkage was not a
  choice: it is what pheatmap does when it is not told otherwise.
- It is also the distance and linkage that `hclust` partition clustering uses to
  assign the clusters, there on group means.
- With the same method a consumer gets the same order only on the same matrix.
  The displayed one can hold filled values and samples the clustering did not
  use.
- A separate key keeps `clust_partition` as it is for existing readers, and
  shows which features were left out.

## Alternatives considered

- **Reorder `clust_partition` itself.** Rejected: it changes an existing key,
  and it cannot leave out a feature without losing its assignment.
- **Leave the order to the app, which has the same method.** Rejected: two
  implementations of one decision, on matrices that can differ.
- **Keep pheatmap's defaults.** Rejected: see the rationale.

## Consequences

- The combined heatmap, the per-cluster heatmap files and `Partition_Order`
  change for existing projects when they are rerun. Assignments, their number,
  profiles and ORA do not.
- Until the app reads the key, its interactive heatmap can still show another
  order than the static figure where the matrices differ.
- The DE workbook has partition columns only when the hierarchical step also
  ran, as before. The payload key has no such condition.

## References

- `R/core/09_clustering.R`, `R/core/07_shiny_contract.R`
- `docs/SHINY_PAYLOAD_HANDOFF.md`, section 3
