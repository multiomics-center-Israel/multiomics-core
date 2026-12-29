# R/modules/metabolomics/05b_mod_mummichog_population.R
#
# The feature population mummichog runs on.
#
# Mummichog matches features by m/z, so it can use features the main analysis
# leaves out (lower identification levels). When
# enrichment.mummichog.analysis_levels selects other level files than
# input.analysis_levels, these two wrappers preprocess and test that set on its
# own, with the same engines and the same settings as the main analysis.
# Otherwise they hand the main analysis's objects on unchanged, so nothing is
# computed twice. "Other files" is decided on the loaded files
# (metab_mummichog_selects_other_files()), once, in the first wrapper; the
# second reads the answer from the object the first returned.
#
# Wired into 00_pipe_metabolomics.R as metab_mummichog_pre and
# metab_mummichog_de_res, the only pre / DE objects the mummichog stage, its
# report sections and its exports read. See docs/adr/0012.


#' Preprocess mummichog's feature population
#'
#' With a population of its own, the level files are parsed again for the
#' mummichog levels and taken through the same steps as the main analysis:
#' missingness filter, transform, the chosen normalization, scaling and drift
#' correction, each by the function the main chain calls. Normalization is
#' therefore estimated on mummichog's features alone, and the main analysis
#' does not change with the levels mummichog adds.
#'
#' @param pre     The main analysis's preprocessing object (\code{metab_pre}).
#' @param inputs  Loaded inputs (\code{metab_inputs}).
#' @param config  Full pipeline config.
#' @param out_dir Metabolomics output directory.
#' @return \code{pre} itself when mummichog's selection keeps the same level
#'   files as the main one; otherwise a preprocessing object for mummichog's
#'   levels (\code{build_metab_pre()}), with \code{info$population} describing
#'   them and \code{info$main_population} the main analysis's. That second
#'   field is what marks the object as a population of its own.
mod_mummichog_population_pre <- function(pre, inputs, config, out_dir) {
  if (!metab_mummichog_selects_other_files(config$modes$metabolomics, inputs$data)) {
    return(pre)
  }
  raw      <- mod_met_raw(inputs, config, population = "mummichog")
  filtered <- mod_met_filtered(raw, config)
  logged   <- mod_met_log(filtered, config)
  # Every normalization is passed as the main chain passes it, and
  # mod_met_corrected() picks the chosen one. Arguments are evaluated only when
  # used, so the methods that were not chosen never run here.
  corrected <- mod_met_corrected(
    norm_tss            = mod_met_normalize_linear(filtered, method = "tss", config = config),
    norm_median         = mod_met_normalize_log(logged, config = config),
    norm_pqn            = mod_met_normalize_linear(filtered, method = "pqn", config = config),
    logged              = logged,
    meta                = logged$meta,
    # The drift diagnostic of this population goes beside the mummichog
    # results, not over the main analysis's plot of the same name.
    out_dir             = file.path(out_dir, "mummichog_pinned"),
    config              = config,
    norm_eigenms        = mod_met_normalize_eigenms(filtered, config = config),
    norm_eigenms_forced = mod_met_normalize_eigenms_forced(filtered, config = config),
    norm_bio_factor     = mod_met_normalize_bio_factor(filtered, config = config)
  )
  out <- build_metab_pre(raw, filtered, logged, corrected)
  # Always a list, never NULL: its presence is the mark of an own population.
  out$info$main_population <- pre$info$population %||%
    list(levels = NULL, source_files = NULL, unlevelled_files = NULL)
  out
}


#' Differential abundance for mummichog's feature population
#'
#' Runs the DE engine of the main analysis (\code{run_metabolomics_de()}, same
#' method, contrasts and cutoffs) on mummichog's own preprocessing object.
#' Nothing is written: the main analysis's DE tables and plots stay the only
#' ones on disk, and the statistics mummichog used are in each contrast's
#' \code{ma_input.tsv}.
#'
#' @param pre    Mummichog's preprocessing object (\code{metab_mummichog_pre}).
#' @param de_res The main analysis's DE results (\code{metab_de_res}).
#' @param config Full pipeline config.
#' @param inputs Loaded inputs (\code{metab_inputs}); supplies the contrasts.
#' @return \code{de_res} itself when \code{pre} is the main analysis's object
#'   (no \code{info$main_population}); otherwise the DE results for
#'   mummichog's features.
mod_mummichog_population_de <- function(pre, de_res, config, inputs) {
  # The answer mod_mummichog_population_pre() gave, read from its result, so
  # the two targets cannot disagree about whose statistics these are.
  if (is.null(pre$info$main_population)) return(de_res)
  run_metabolomics_de(pre, config, inputs$contrasts)
}
