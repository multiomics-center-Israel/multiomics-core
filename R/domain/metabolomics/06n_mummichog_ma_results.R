# R/domain/metabolomics/06n_mummichog_ma_results.R
#
# MetaboAnalyst-compatible mummichog, component 5 (domain side): the config
# check, the per-contrast driver that chains the validated components
# (06j library -> 06k peaks -> 06l ECs -> 06m statistics), and the writer and
# reader of the engine's result files.
#
# The stage module (05d) runs one contrast at a time through
# mmc_ma_run_contrast() and writes its results with write_mummichog_ma_results()
# under mummichog_pinned/<contrast>/metaboanalyst/, beside the contrast map
# that group_mummichog_files_by_contrast() reads. The report reads the results
# back with read_mummichog_ma_pathways(), which adds the columns the existing
# plot / table builders key on, keeping their contract.
#
# Nothing here changes a statistic: every number comes from the 06j-06m ports
# validated against MetaboAnalystR @ 398476ae.


#' Check the mummichog engine a config asks for
#'
#' This pipeline has one mummichog engine, the MetaboAnalyst-compatible R
#' engine. `modes.metabolomics.enrichment.mummichog.engine` may be left out or
#' set to `"metaboanalyst"`. `"python"` names the pinned python mummichog
#' engine, which was removed: such a config stops with a migration message
#' rather than being run by a different algorithm. Any other value stops too.
#'
#' Only an enabled config is checked: a disabled one runs no engine, so its
#' `engine` key changes nothing. Called when the plan is built (`_targets.R`)
#' and again by the stage, so a direct call of the stage is checked as well.
#'
#' @param config Full pipeline config.
#' @return `invisible(NULL)`; stops on an engine this pipeline cannot run.
#' @examples
#' mmc_check_engine(list(modes = list(metabolomics = list(enrichment = list(
#'   mummichog = list(enabled = TRUE, engine = "metaboanalyst"))))))
mmc_check_engine <- function(config) {
  mm <- config$modes$metabolomics$enrichment$mummichog %||% list()
  if (!isTRUE(mm$enabled) || is.null(mm$engine)) return(invisible(NULL))
  eng <- tolower(trimws(as.character(mm$engine)))
  if (length(eng) == 1L && !is.na(eng) && identical(eng, "metaboanalyst")) {
    return(invisible(NULL))
  }
  if (length(eng) == 1L && !is.na(eng) && identical(eng, "python")) {
    .mmc_stop(
      "mummichog.engine: python is no longer supported. ",
      .mmc_python_removed_note(), " The remaining engine is the ",
      "MetaboAnalyst-compatible R engine. It is a different implementation, ",
      "so its results are not comparable pathway for pathway with the python ",
      "engine's. To run it: remove 'engine' (or set engine: metaboanalyst); ",
      "set ionization_mode to positive, negative or mixed (mixed also needs ",
      "polarity_column); remove positive_mode; and give a metabolic model with ",
      "model_ref or model_json (the python engine's built-in human model is ",
      "gone). Run it under a new project.analysis_round so that its outputs go ",
      "to a new directory and the python results stay where they are.")
  }
  .mmc_stop("mummichog.engine must be \"metaboanalyst\" (or left out); got '",
            paste(mm$engine, collapse = ", "), "'.")
}

#' Refuse to write R-engine results beside results of the removed python engine
#'
#' The stage writes under `mummichog_pinned/`, which an earlier run may have
#' filled with the python engine's outputs: result trees
#' (`<contrast>/v2/`), the engine record `mummichog_engine.json` naming it, or
#' presentation exports of its per-polarity runs (`*_positive_ions.*`,
#' `*_negative_ions.*`). New results written there would sit beside those, and
#' an export or table could be read as belonging to the current analysis. So
#' the stage stops, deleting nothing, and says how to proceed.
#'
#' A per-polarity name is not refused when it is exactly one of this engine's
#' exports for one of its contrast slugs (a contrast whose slug itself ends in
#' `_positive_ions`, say), i.e. a contrast dir holding `metaboanalyst/`
#' results. `contrasts.tsv` does not count: the python engine wrote one too.
#' So if such a contrast's `metaboanalyst/` dir is deleted while its exports
#' are kept, the stage refuses them: a deliberate limitation, documented in
#' docs/mummichog.md ("Known limitation").
#'
#' An engine record that names the R engine is the pipeline's own bookkeeping,
#' which is no longer written; it is removed so that it cannot describe a later
#' run. A record naming any other engine, or one that cannot be read, is kept
#' and stops the stage like the python outputs.
#'
#' @param mummi_dir The `mummichog_pinned/` directory.
#' @return `invisible(NULL)`; stops when python engine outputs are present.
#' @noRd
.mmc_refuse_python_results <- function(mummi_dir) {
  if (!dir.exists(mummi_dir)) return(invisible(NULL))
  found <- Sys.glob(file.path(mummi_dir, "*", "v2"))
  record <- file.path(mummi_dir, "mummichog_engine.json")
  if (file.exists(record)) {
    eng <- tryCatch(jsonlite::fromJSON(record)$engine, error = function(e) NULL)
    if (identical(eng, "metaboanalyst")) unlink(record) else found <- c(found, record)
  }
  exports <- list.files(mummi_dir,
                        pattern = "^mummichog_.*_(positive|negative)_ions\\.[A-Za-z]+$")
  # A contrast whose own slug ends in "_positive_ions" or "_negative_ions" has
  # R-engine exports of that shape. Its slug is a contrast dir holding
  # metaboanalyst/ results, which only this engine writes. Not contrasts.tsv:
  # the python stage wrote one too, listing its per-polarity runs
  # ("<contrast>_positive_ions"), so a map is no evidence of this engine.
  own_slugs <- basename(dirname(Sys.glob(file.path(mummi_dir, "*", .MMC_MA_SUBDIR))))
  # as.character(): with no slug, unlist() gives NULL, which basename() refuses.
  own <- basename(as.character(unlist(lapply(own_slugs, function(s)
    .mmc_contrast_export_paths(mummi_dir, s, all = TRUE)), use.names = FALSE)))
  found <- c(found, file.path(mummi_dir, setdiff(exports, own)))
  if (length(found) == 0L) return(invisible(NULL))
  .mmc_stop(
    "'", mummi_dir, "' holds outputs of the removed python mummichog engine (",
    length(found), " found, e.g. '", basename(found[[1]]), "'). The ",
    "MetaboAnalyst-compatible engine does not write beside them, so that ",
    "nothing of the earlier analysis can be read as part of this one, and the ",
    "pipeline does not delete them. Run this analysis under a new ",
    "project.analysis_round (a new output directory), or move '", mummi_dir,
    "' elsewhere. ", .mmc_python_removed_note())
}

# The engine's own result files, per contrast.
.MMC_MA_SUBDIR        <- "metaboanalyst"
.MMC_MA_RESULTS_FILE  <- "ma_pathway_results.tsv"
.MMC_MA_UPSTREAM_CSV  <- "mummichog_pathway_enrichment_mummichog.csv"
.MMC_MA_FEATURES_FILE <- "ma_matched_features.tsv"
.MMC_MA_INPUT_FILE    <- "ma_input.tsv"
.MMC_MA_INFO_FILE     <- "ma_run_info.json"
.MMC_MA_GSEA_FILE     <- "ma_gsea_results.tsv"
.MMC_MA_FAILED_FILE   <- "ma_failed.json"
.MMC_MA_ALL_FILES     <- c(.MMC_MA_RESULTS_FILE, .MMC_MA_UPSTREAM_CSV,
                           .MMC_MA_FEATURES_FILE, .MMC_MA_INPUT_FILE,
                           .MMC_MA_INFO_FILE, .MMC_MA_GSEA_FILE,
                           .MMC_MA_FAILED_FILE)

#' Remove one contrast's MetaboAnalyst-compatible result files
#'
#' Removes exactly the engine's own file names (`.MMC_MA_ALL_FILES`) from
#' `dir`, never a pattern, so nothing else there is touched. Every write of a
#' contrast — a result or a failure record — starts here, so a rerun cannot
#' leave the previous run's files reading as current.
#'
#' @param dir The contrast's `metaboanalyst/` directory.
#' @return Character vector of the files removed (may be empty).
#' @noRd
.mmc_ma_clear_results <- function(dir) {
  old <- file.path(dir, .MMC_MA_ALL_FILES)
  old <- old[file.exists(old)]
  unlink(old)
  old
}

#' Record that one contrast failed in the MetaboAnalyst-compatible engine
#'
#' Clears the contrast's previous result files and writes `ma_failed.json`
#' (contrast label and error message) in their place. The record keeps the
#' contrast in the stage's tracked files, so the report layer still sees it:
#' it gets no section (there is no result table), and
#' `clear_orphan_mummichog_gsea_exports()` removes its earlier presentation
#' exports instead of leaving them on disk looking current.
#'
#' @param dir      The contrast's `metaboanalyst/` directory (created if absent).
#' @param contrast The DE contrast label.
#' @param error    The error message.
#' @return The path of the failure record.
#' @examples
#' \dontrun{
#' write_mummichog_ma_failure(tempfile(), "A_vs_B", "no usable statistic")
#' }
write_mummichog_ma_failure <- function(dir, contrast, error) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  .mmc_ma_clear_results(dir)
  path <- file.path(dir, .MMC_MA_FAILED_FILE)
  jsonlite::write_json(list(engine = "metaboanalyst", contrast = contrast,
                            failed = TRUE, error = error),
                       path, auto_unbox = TRUE, pretty = TRUE)
  path
}

#' Does a contrast's file list carry a failure record?
#'
#' @param files One contrast's files.
#' @return TRUE when `ma_failed.json` is among them.
#' @noRd
.mmc_ma_contrast_failed <- function(files) {
  any(basename(files) == .MMC_MA_FAILED_FILE)
}

#' Run the MetaboAnalyst-compatible mummichog analysis for one peak list
#'
#' Chains the validated components in MetaboAnalystR's order: prepare the peak
#' list, select the significant m/z, match against the library by polarity,
#' build empirical compounds, map pathways to ECs, permute, and compute the
#' pathway statistics. In `"mixed"` mode both polarities form ONE analysis.
#'
#' @param peaks Data frame: `feature_id`, `mz`, `rt`, `p_value`, `statistic`,
#'   and `polarity` in mixed mode (see `mmc_ma_prepare_peaks()`).
#' @param lib Library from `mmc_ma_library_from_model()`.
#' @param mode `"mixed"`, `"positive"` or `"negative"`.
#' @param ppm Mass tolerance in ppm.
#' @param cutoff Significance cutoff (inclusive, `p <= cutoff`).
#' @param n_perm Permutations (MetaboAnalyst default 100).
#' @param force_primary_ion Apply the primary-ion rule (default TRUE).
#' @param rt_frac Retention-time tolerance fraction (default 0.02).
#' @param min_lib Smallest pathway kept, in compounds (default 3).
#' @param gsea NULL to skip GSEA, or a list of `mmc_ma_gsea()` settings
#'   (`min_size`, `max_size`, `seed`, `method`, `metric_label`, and `n_perm`
#'   for the legacy method only). It runs on the
#'   same ECs and pathway sets as the ORA, after it, and changes nothing in it.
#'   GSEA is optional: an error in it is caught and returned as `gsea_error`,
#'   so the ORA result is kept.
#' @return A list: `prep`, `input_mzlist`, `matched`, `ecs`, `pathways`,
#'   `perms`, `stats`, `gsea` (NULL when skipped, failed, or nothing passed its
#'   size filter) and `gsea_error` (the error message when GSEA failed, else
#'   NULL).
#' @examples
#' \dontrun{
#' run <- mmc_ma_run_contrast(peaks, lib, "mixed", ppm = 10, cutoff = 0.05)
#' run$stats$table
#' }
mmc_ma_run_contrast <- function(peaks, lib, mode, ppm, cutoff, n_perm = 100,
                                force_primary_ion = TRUE, rt_frac = 0.02,
                                min_lib = 3, gsea = NULL) {
  prep <- mmc_ma_prepare_peaks(peaks, mode, rt_frac = rt_frac)
  sig <- mmc_ma_input_mzlist(prep, cutoff)
  matched <- mmc_ma_match_peaks(prep, lib, ppm = ppm)
  ecs <- mmc_ma_build_ecs(matched, prep, sig,
                          force_primary_ion = force_primary_ion)
  pw <- mmc_ma_pathway_ecs(lib, ecs, min_lib = min_lib)
  perms <- mmc_ma_permutations(prep, ecs, pw, sig, n_perm = n_perm)
  stats <- mmc_ma_pathway_stats(ecs, pw, perms)
  # GSEA is the optional half (as when fgsea is missing): its failure must not
  # take the already-computed ORA down with it.
  gsea_error <- NULL
  g <- if (is.null(gsea)) NULL else tryCatch(
    do.call(mmc_ma_gsea, c(list(ecs, pw), gsea)),
    error = function(e) {
      gsea_error <<- conditionMessage(e)
      NULL
    })
  list(prep = prep, input_mzlist = sig, matched = matched, ecs = ecs,
       pathways = pw, perms = perms, stats = stats, gsea = g,
       gsea_error = gsea_error)
}

#' Write one contrast's MetaboAnalyst-compatible results
#'
#' Writes, into `dir`:
#' \describe{
#'   \item{ma_pathway_results.tsv}{The pathway table in MetaboAnalyst's order
#'     (`ma_rank`), with the model's pathway id, every statistic, the Holm
#'     columns named `Holm_adj_FET` / `Holm_adj_EASE` / `Holm_adj_Gamma`, and
#'     the significant ECs.}
#'   \item{mummichog_pathway_enrichment_mummichog.csv}{The table MetaboAnalystR
#'     writes under that name, verbatim (`stats$restable`).}
#'   \item{ma_matched_features.tsv}{Every kept (feature, compound, ion form)
#'     match with its EC, feature id and polarity, then `ec_score` (its EC's
#'     score, the one GSEA ranks) and `determines_ec_score` (whether this
#'     feature's statistic equals that finite score exactly; every tied
#'     maximum is TRUE). Results written before these two columns existed lack
#'     them: a reader must treat that as provenance unavailable, never
#'     reconstruct it from exported statistics.}
#'   \item{ma_input.tsv}{The peak list the analysis was given.}
#'   \item{ma_run_info.json}{Engine, reference, parameters, model, Gamma fit
#'     and counts; when the default GSEA ran, also fgsea's `log2err` for every
#'     tested pathway (`gsea$log2err_by_pathway`) and its summary.}
#' }
#' and, when GSEA ran, `ma_gsea_results.tsv` (the GSEA table in
#' MetaboAnalyst's order; its settings and provenance go into the run record;
#' when GSEA failed, the record says so with its error). Only the engine's own
#' file names, including a previous failure record, are removed before writing,
#' so nothing else in `dir` is touched.
#'
#' @param run  Output of `mmc_ma_run_contrast()`.
#' @param peaks The peak list given to it.
#' @param dir  Destination directory (created if absent).
#' @param info Named list of run information to record (parameters, model).
#' @param pathway_ids Named character vector, pathway name -> model pathway id.
#' @return Character vector of the written paths.
#' @examples
#' \dontrun{
#' write_mummichog_ma_results(run, peaks, "out/mummichog_pinned/A_vs_B/metaboanalyst",
#'                            info = list(), pathway_ids = c())
#' }
write_mummichog_ma_results <- function(run, peaks, dir, info, pathway_ids) {
  # Before anything is cleared or written: inconsistent EC score provenance
  # stops here, so it is never written and no result set is left half-written.
  .mmc_ma_check_ec_score_provenance(run$ecs, run$prep)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- file.path(dir, c(.MMC_MA_RESULTS_FILE, .MMC_MA_UPSTREAM_CSV,
                            .MMC_MA_FEATURES_FILE, .MMC_MA_INPUT_FILE,
                            .MMC_MA_INFO_FILE))
  gsea_path <- file.path(dir, .MMC_MA_GSEA_FILE)
  .mmc_ma_clear_results(dir)

  st <- run$stats
  tbl <- st$table
  names(tbl)[names(tbl) == "adj_fet"]   <- "Holm_adj_FET"
  names(tbl)[names(tbl) == "adj_ease"]  <- "Holm_adj_EASE"
  names(tbl)[names(tbl) == "adj_gamma"] <- "Holm_adj_Gamma"
  pid <- if (is.null(pathway_ids)) rep(NA_character_, nrow(tbl)) else
    unname(pathway_ids[tbl$pathway])
  tbl <- data.frame(ma_rank = seq_len(nrow(tbl)), pathway_id = pid, tbl,
                    check.names = FALSE, stringsAsFactors = FALSE)
  readr::write_tsv(tbl, paths[1], na = "NA")
  utils::write.csv(st$restable, paths[2], row.names = TRUE)

  key <- run$prep$table
  m <- run$ecs$matched_res
  hit <- match(m$Query.Mass, key$mz)
  feats <- data.frame(feature_id = key$feature_id[hit],
                      polarity = ifelse(key$positive[hit], "positive", "negative"),
                      m, stringsAsFactors = FALSE, check.names = FALSE)
  # EC score provenance, appended after the original columns (checked above).
  feats$ec_score            <- run$ecs$ec_score_by_match$ec_score
  feats$determines_ec_score <- run$ecs$ec_score_by_match$determines_ec_score
  readr::write_tsv(feats, paths[3], na = "NA")
  readr::write_tsv(peaks, paths[4], na = "NA")

  g <- st$gamma
  info <- c(info, list(
    engine = "metaboanalyst",
    reference = list(repo = "xia-lab/MetaboAnalystR",
                     commit = "398476ae2a0c996e390925fa62adc46b5ecde334"),
    fitdistrplus_version = as.character(utils::packageVersion("fitdistrplus")),
    rt_tol = run$prep$rt_tol,
    gamma = list(fitted = isTRUE(g$fitted),
                 shape = if (isTRUE(g$fitted)) unname(g$estimate["shape"]) else NULL,
                 scale = if (isTRUE(g$fitted)) unname(g$estimate["scale"]) else NULL,
                 error = g$error),
    counts = list(features_given = nrow(peaks),
                  features_kept = length(run$prep$ref_mzlist),
                  removed_out_of_range = unname(run$prep$removed[["out_of_range"]]),
                  removed_duplicate_mz = unname(run$prep$removed[["duplicate_mz"]]),
                  significant_features = length(run$input_mzlist),
                  empirical_compounds = length(run$ecs$total_matched_ecpds),
                  significant_ecs = length(run$ecs$input_ecpdlist),
                  pathways_tested = length(run$pathways$name),
                  pathways_reported = nrow(st$resmat))))
  gs <- run$gsea
  if (!is.null(gs)) {
    readr::write_tsv(gs$table, gsea_path, na = "NA")
    # The method is recorded with the result it produced: a reader of this
    # directory must describe the run that wrote it, not the current default.
    info$gsea <- list(ran = TRUE, method = gs$method,
                      method_label = gs$method_label,
                      metric_label = gs$metric_label,
                      ties = gs$ties, n_p_unavailable = gs$n_p_unavailable,
                      log2err = gs$log2err_summary,
                      log2err_by_pathway = .mmc_ma_log2err_entries(
                        gs$log2err, pathway_ids),
                      params = gs$params, deviations = gs$deviations,
                      reference = gs$reference, adjustment = "BH (p.adjust 'fdr')",
                      n_ec = gs$n_ec, n_positions = gs$n_positions,
                      n_pathways = gs$n_pathways)
    paths <- c(paths, gsea_path)
  } else {
    info$gsea <- list(ran = FALSE, error = run$gsea_error)
  }
  jsonlite::write_json(info, file.path(dir, .MMC_MA_INFO_FILE), auto_unbox = TRUE,
                       pretty = TRUE, digits = NA, null = "null")
  paths
}

#' Per-pathway `log2err` values as run-record entries
#'
#' One entry per tested pathway, so each value stays with its pathway's name
#' and model id. A missing value is written as JSON `null` (an entry whose
#' `log2err` is NULL), not as the string a numeric vector's NA would become.
#'
#' @param log2err Numeric vector named by pathway, or NULL (legacy method).
#' @param pathway_ids Named character vector, pathway name -> model pathway
#'   id, or NULL.
#' @return A list of `list(pathway, pathway_id, log2err)`, or NULL when
#'   `log2err` is NULL.
#' @noRd
.mmc_ma_log2err_entries <- function(log2err, pathway_ids = NULL) {
  if (is.null(log2err)) return(NULL)
  lapply(seq_along(log2err), function(i) {
    pw <- names(log2err)[[i]]
    id <- if (is.null(pathway_ids)) NA_character_ else unname(pathway_ids[pw])
    list(pathway = pw,
         pathway_id = if (is.na(id)) NULL else id,
         log2err = if (is.na(log2err[[i]])) NULL else log2err[[i]])
  })
}

#' Restore per-pathway `log2err` values from a run record
#'
#' The inverse of `.mmc_ma_log2err_entries()`. A record without the entries
#' (the legacy method, or any record written before they were stored) gives
#' NULL: absent, which is not the same as present with missing values.
#'
#' @param entries `gsea$log2err_by_pathway` as read from `ma_run_info.json`: a
#'   data frame when jsonlite simplified the entries, else a list of them.
#' @return Numeric vector named by pathway (NA where fgsea gave no estimate),
#'   with the model pathway ids as `attr(, "pathway_id")`; or NULL.
#' @noRd
.mmc_ma_log2err_restore <- function(entries) {
  if (is.null(entries)) return(NULL)
  if (!is.data.frame(entries)) {
    field <- function(e, key, as) {
      v <- if (is.list(e)) e[[key]] else NULL
      if (is.null(v) || length(v) != 1L) as(NA) else as(v)
    }
    entries <- data.frame(
      pathway    = vapply(entries, field, character(1), "pathway", as.character),
      pathway_id = vapply(entries, field, character(1), "pathway_id", as.character),
      log2err    = vapply(entries, field, numeric(1), "log2err", as.numeric),
      stringsAsFactors = FALSE)
  }
  n <- nrow(entries)
  col <- function(key, as) if (is.null(entries[[key]])) as(rep(NA, n)) else
    as(entries[[key]])
  out <- stats::setNames(col("log2err", as.numeric), col("pathway", as.character))
  attr(out, "pathway_id") <- col("pathway_id", as.character)
  out
}

#' Read one contrast's MetaboAnalyst-compatible pathway table for the report
#'
#' Reads `ma_pathway_results.tsv` and adds the three columns the existing plot
#' and table builders key on — `overlap_size` (significant ECs in the pathway),
#' `pathway_size` (ECs in the pathway) and `p-value` (FET, MetaboAnalyst's own
#' plotted p-value) — without changing any value. The run information is
#' attached as `attr(, "ma_info")`.
#'
#' @param files The contrast's files (the result table is found by name).
#' @return A data frame in MetaboAnalyst's row order, or NULL when the contrast
#'   has no result table.
#' @examples
#' \dontrun{
#' read_mummichog_ma_pathways(list.files("out/mummichog_pinned/A_vs_B",
#'                                       recursive = TRUE, full.names = TRUE))
#' }
read_mummichog_ma_pathways <- function(files) {
  res <- files[basename(files) == .MMC_MA_RESULTS_FILE]
  if (length(res) == 0L) return(NULL)
  tbl <- as.data.frame(readr::read_tsv(res[[1]], show_col_types = FALSE,
                                       na = "NA"), check.names = FALSE)
  # A statistic that is NA throughout (e.g. Gamma when the fit failed) would be
  # read back as logical; every statistic column is numeric.
  num_cols <- c("ma_rank", "Pathway total", "Hits.total", "Hits.sig", "Expected",
                "FET", "EASE", "Total.EC", "Sig.EC", "Gamma", "Emp.Hits",
                "Empirical", "Holm_adj_FET", "Holm_adj_EASE", "Holm_adj_Gamma")
  for (col in intersect(num_cols, names(tbl))) {
    tbl[[col]] <- as.numeric(tbl[[col]])
  }
  tbl$pathway_id <- as.character(tbl$pathway_id)
  tbl$overlap_size <- tbl[["Sig.EC"]]
  tbl$pathway_size <- tbl[["Total.EC"]]
  tbl[["p-value"]] <- tbl[["FET"]]
  info_file <- files[basename(files) == .MMC_MA_INFO_FILE]
  info <- NULL
  if (length(info_file) > 0L) {
    info <- jsonlite::fromJSON(info_file[[1]], simplifyVector = TRUE)
    attr(tbl, "ma_info") <- info
  }
  gsea_file <- files[basename(files) == .MMC_MA_GSEA_FILE]
  if (length(gsea_file) > 0L) {
    g <- as.data.frame(readr::read_tsv(
      gsea_file[[1]], show_col_types = FALSE, na = "NA",
      col_types = readr::cols(
        "Pathway" = "c", "Leading-edge EmpiricalCompounds" = "c",
        "EmpiricalCompounds" = "c", "ES fallback reason" = "c",
        "ES defaulted by reference implementation" = "l", .default = "d")),
      check.names = FALSE)
    gi <- info$gsea %||% list()
    # The method comes from the run record, never from the current default. A
    # record written before the method was recorded can only be the legacy
    # one: it was the only GSEA this engine had.
    g_method <- gi$method %||% "metaboanalyst_legacy"
    if (!is.character(g_method) || length(g_method) != 1L ||
        !g_method %in% .MMC_GSEA_METHODS) {
      .mmc_stop("the run record (", .MMC_MA_INFO_FILE, ") names an unknown ",
                "GSEA method '", paste(format(g_method), collapse = ", "),
                "'; expected one of: ",
                paste(.MMC_GSEA_METHODS, collapse = ", "), ".")
    }
    g_ties <- gi$ties
    if (is.list(g_ties)) {
      g_ties$tie_sensitive_pathways <-
        as.character(unlist(g_ties$tie_sensitive_pathways))
    }
    # The shape the report's GSEA tab and Summary read.
    attr(tbl, "ma_gsea") <- list(
      table = g, method = g_method,
      # A stored label is the record's own account of what ran and is never
      # recomputed: "fgsea" has meant fgseaSimple (briefly) and then
      # multilevel. Without one, today's label is used only where the record
      # still shows which of the two it was.
      method_label = gi$method_label %||%
        if (identical(g_method, "fgsea") && is.null(gi$params[["nperm_simple"]])) {
          paste0("standard preranked GSEA (",
                 gi$reference$method %||% "fgsea; p-value algorithm not recorded",
                 ")")
        } else {
          mmc_gsea_method_label(g_method, gi$params$fgsea_version)
        },
      metric_label = gi$metric_label, params = gi$params,
      deviations = as.character(unlist(gi$deviations)),
      reference = gi$reference, nes_note = mmc_gsea_nes_note(g_method),
      ties = g_ties, n_p_unavailable = gi$n_p_unavailable %||% 0L,
      # `[[`: `$` would match `log2err_by_pathway` for a record that has no
      # `log2err`, and hand the entries over as the summary.
      log2err = .mmc_ma_log2err_restore(gi[["log2err_by_pathway"]]),
      log2err_summary = gi[["log2err"]],
      n_ec = gi$n_ec, n_positions = gi$n_positions, n_pathways = nrow(g),
      adjustment = gi$adjustment, engine = "metaboanalyst")
  }
  tbl
}

#' Is a pathway table the MetaboAnalyst-compatible engine's?
#'
#' @param pathways A pathway data frame.
#' @return TRUE when it carries the engine's Holm and rank columns.
#' @noRd
.mmc_is_ma_table <- function(pathways) {
  is.data.frame(pathways) &&
    all(c("ma_rank", "Holm_adj_FET", "FET", "EASE", "Gamma") %in% names(pathways))
}
