# tests/testthat/helper-mummichog.R
#
# Shared helpers for the mummichog test files; testthat sources helper*.R
# before the tests. The R engine's result-file fixtures are in
# helper-mummichog-ma.R.

# Evaluate code that uses the legacy GSEA method (gsea_method =
# "metaboanalyst_legacy"), muffling ONLY the known-defects warning that method
# always gives. That warning is asserted once, in test-mummichog-gsea.R; here
# it would otherwise repeat in every historical-compatibility test. Any other
# warning still surfaces.
with_legacy_gsea <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("metaboanalyst_legacy", conditionMessage(w), fixed = TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}
