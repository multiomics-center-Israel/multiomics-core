# R/domain/metabolomics/06i_mummichog_polarity.R
#
# Polarity of each feature for mixed-polarity mummichog runs
# (modes.metabolomics.enrichment.mummichog.ionization_mode: mixed).
#
# In mixed mode the engine runs ONE joint analysis of both polarities, and
# matches each feature against the ion forms of its own polarity (06k). That
# polarity is read here from a configured annotation column. Nothing here
# computes a statistic.


#' Read each feature's ion polarity from a configured annotation column
#'
#' Accepts ion labels that end in their charge sign, as Compound Discoverer
#' writes its `Reference Ion` (`[M+H]+1`, `[M-H]-1`, `[M-2H]2-`, `[M]+`), and
#' the plain words positive / negative / pos / neg in any case. Anything else
#' -- missing, blank, or a label without a sign -- stops the run: a feature
#' submitted under the wrong mode is matched against the wrong ion forms, so no
#' polarity is ever assumed.
#'
#' @param row_data Feature annotation table (`pre$row_data`).
#' @param column   Name of the column holding each feature's ion label or polarity.
#' @return Character vector, `"positive"` or `"negative"`, one per row of `row_data`.
#' @examples
#' rd <- data.frame(id = c("F1", "F2", "F3"),
#'                  ion = c("[M+H]+1", "[M-2H]2-", "negative"))
#' mmc_feature_polarity(rd, "ion")
mmc_feature_polarity <- function(row_data, column) {
  if (!is.character(column) || length(column) != 1L || is.na(column) ||
      !nzchar(column)) {
    .mmc_stop("ionization_mode 'mixed' needs polarity_column: the name of the ",
              "annotation column that gives each feature's ion polarity ",
              "(e.g. \"Reference Ion\").")
  }
  if (!column %in% names(row_data)) {
    .mmc_stop("polarity_column '", column, "' is not a column of the feature ",
              "annotations. Available columns: ",
              paste(names(row_data), collapse = ", "))
  }

  x <- trimws(as.character(row_data[[column]]))
  out <- rep(NA_character_, length(x))

  # "[...]" then an optional charge, the sign, an optional charge.
  ion_rx <- "^\\[.+\\]\\s*[0-9]*([+-])[0-9]*$"
  is_ion <- !is.na(x) & grepl(ion_rx, x)
  out[is_ion] <- ifelse(sub(ion_rx, "\\1", x[is_ion]) == "+",
                        "positive", "negative")
  word <- tolower(x)
  out[!is_ion & word %in% c("positive", "pos")] <- "positive"
  out[!is_ion & word %in% c("negative", "neg")] <- "negative"

  bad <- is.na(out)
  if (any(bad)) {
    seen <- x[bad]
    seen[is.na(seen) | !nzchar(seen)] <- "<empty>"
    .mmc_stop(sum(bad), " of ", length(x), " feature(s) have no readable ",
              "polarity in '", column, "' (e.g. ",
              paste(utils::head(unique(seen), 5), collapse = " | "), "). ",
              "Expected an ion label ending in its charge sign, such as [M+H]+1 ",
              "or [M-H]-1, or the word positive/negative. No polarity is ",
              "assumed: fix the column, or point polarity_column at one that ",
              "gives every feature's polarity.")
  }
  out
}
