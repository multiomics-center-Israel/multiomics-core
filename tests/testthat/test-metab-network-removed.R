# tests/testthat/test-metab-network-removed.R
#
# The DE metabolite network step was removed. A config that still asks for it
# is told so at validation, and one that does not is left alone.

.network_cfg <- function(enrichment) {
  list(input = list(format = "processed_wide"),
       files = list(data = "data.csv"),
       qc = list(qc_flag_column = NULL, qc_flag_value = NULL),
       enrichment = enrichment)
}

test_that("run_network: true warns that the step was removed", {
  expect_warning(
    validate_metabolomics_config(.network_cfg(list(run_network = TRUE))),
    "run_network.*has been removed"
  )
})

test_that("an absent or false run_network key is silent", {
  expect_silent(validate_metabolomics_config(.network_cfg(NULL)))
  expect_silent(validate_metabolomics_config(.network_cfg(list(run_enrichment = TRUE))))
  expect_silent(validate_metabolomics_config(.network_cfg(list(run_network = FALSE))))
})
