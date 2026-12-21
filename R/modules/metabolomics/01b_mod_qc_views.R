# R/modules/metabolomics/01b_mod_qc_views.R
#
# The QC views of the metabolomics Shiny payload (`qc_views`): PCA, 3-D PCA,
# sample-distance heatmap and distance matrix of two sample populations, the
# normalized samples without pooled QC and with them. Each view is a separate
# fit, and is the one the QC module (01_mod_qc_pre.R) already made for the
# report wherever it exists; nothing is normalized again.
#
# Which samples are pooled QC is read from metab_qc_flag_mask() only (ADR 0008).
# A population that does not match its pooled-QC meaning (because
# sample_filter, which reads is_QC, and the QC definition disagree) is marked
# unavailable rather than refitted on other samples.


# Above this many samples a view carries no distance matrix. The matrix grows
# with the square of the sample count (1000 samples: 8 MB per view), and the
# report's heatmap limit (qc.thresholds.max_samples_for_heatmaps) is about
# drawing, not memory, so it does not apply to the numbers.
.METAB_QC_VIEW_MAX_DIST_SAMPLES <- 1000L

# The fields of every view, in order; a view that is not available has them
# all, NULL apart from status and reason.
.METAB_QC_VIEW_FIELDS <- c("status", "reason", "sample_meta", "pca_object",
                           "pca_scores", "pca_3d", "samples_hm", "sample_dist",
                           "sample_dist_n_features")


#' A QC view with no data
#'
#' @param status \code{"no_qc_samples"} or \code{"unavailable"}.
#' @param reason One sentence: why the population has no view.
#' @return A list with every field of \code{.METAB_QC_VIEW_FIELDS}, all NULL
#'   except \code{status} and \code{reason}.
metab_qc_view_empty <- function(status, reason) {
  view <- stats::setNames(vector("list", length(.METAB_QC_VIEW_FIELDS)),
                          .METAB_QC_VIEW_FIELDS)
  view["status"] <- list(status)
  view["reason"] <- list(reason)
  view
}


#' One available QC view, from the QC module's own fit
#'
#' @param s          A subset descriptor of \code{build_qc_subsets()}
#'   (\code{expr_work}, \code{meta}): the population.
#' @param pca_plot   The module's PC1 vs PC2 plot of that population; its
#'   \code{pca_result} and \code{scores} attributes are the fit.
#' @param samples_hm The module's sample-distance heatmap of that population,
#'   or NULL when the report drew none.
#' @param pca_3d     The module's 3-D PCA when it shows this population, else
#'   NULL (it is then drawn here, without a file).
#' @param is_qc      Function(meta) -> logical, the pooled-QC mask.
#' @param pre_ids    Sample IDs of \code{pre}.
#' @param cfg_view   Mode config with \code{effects$samples} and a single
#'   \code{effects$color}, as the module draws its PCA.
#' @return A list with the fields of \code{.METAB_QC_VIEW_FIELDS},
#'   \code{status = "available"}. Rows of \code{sample_meta},
#'   \code{pca_object$x}, \code{pca_scores} and both dimensions of
#'   \code{sample_dist} are the same samples in the same order.
metab_qc_view_available <- function(s, pca_plot, samples_hm, pca_3d, is_qc,
                                    pre_ids, cfg_view) {
  sample_col <- cfg_view$effects$samples
  pca    <- attr(pca_plot, "pca_result")
  scores <- attr(pca_plot, "scores")
  ids    <- rownames(pca$x)

  meta <- as.data.frame(s$meta)
  meta <- meta[match(ids, as.character(meta[[sample_col]])), , drop = FALSE]
  if (anyNA(meta[[sample_col]]) || !setequal(ids, colnames(s$expr_work)) ||
      !identical(as.character(scores$sample), ids)) {
    stop("metabolomics QC views: the PCA of a view was fitted on other samples than ",
         "its metadata describes. This is a bug in the QC module, not in the data.",
         call. = FALSE)
  }
  rownames(meta) <- ids
  for (col in c("is_pooled_qc", "in_pre")) {
    if (col %in% colnames(meta)) {
      warning("metabolomics Shiny payload: the sample metadata already has a column '",
              col, "'; in qc_views it is replaced by the pipeline's own flag.",
              call. = FALSE)
    }
  }
  meta$is_pooled_qc <- is_qc(meta)
  meta$in_pre       <- ids %in% pre_ids

  n <- length(ids)
  if (is.null(pca_3d) && n >= 10L) {
    # Same core function and matrix as the module's 3-D PCA, without a file.
    pca_3d <- tryCatch(qc_pca_3d(s$expr_work, s$meta, cfg_view, out_file = NULL),
                       error = function(e) {
                         warning("metabolomics QC views: 3-D PCA not drawn: ",
                                 conditionMessage(e), call. = FALSE)
                         NULL
                       })
  }

  dist <- NULL
  n_feat <- NULL
  if (n <= .METAB_QC_VIEW_MAX_DIST_SAMPLES) {
    dist <- qc_sample_distance_matrix(s$expr_work[, ids, drop = FALSE])
    n_feat <- attr(dist, "n_features")
    attr(dist, "n_features") <- NULL
    # Distances use complete features only; with none, every off-diagonal
    # distance is NA, which the app cannot draw or cluster. PCA stays usable.
    if (n_feat == 0L) {
      warning("metabolomics QC views: no sample distances for a view of ", n,
              " samples: every feature has a missing value in at least one ",
              "of them, and distances use only features observed in all ",
              "samples. The PCA of the view is kept.", call. = FALSE)
      dist <- NULL
      n_feat <- NULL
    }
  }

  list(status = "available", reason = NULL, sample_meta = meta,
       pca_object = pca, pca_scores = scores, pca_3d = pca_3d,
       samples_hm = samples_hm, sample_dist = dist,
       sample_dist_n_features = n_feat)
}


#' The QC views of the metabolomics Shiny payload
#'
#' Two sample populations, each with its own PCA fit on the normalized working
#' matrix: \code{without_qc}, every normalized sample that is not pooled QC,
#' and \code{with_qc}, every normalized sample, pooled QC included. The fits,
#' the 3-D PCA and the heatmaps are those of the QC module wherever it made
#' them. Pooled QC means \code{metab_qc_flag_mask()}.
#'
#' A view's \code{status} describes its population: \code{"available"}, or
#' \code{"no_qc_samples"} (\code{with_qc} only: the experiment has no pooled
#' QC samples, a valid result), or \code{"unavailable"} (the population exists
#' in principle but its data are not there, or the samples the run kept do not
#' match their pooled-QC meaning). An available view can still have NULL
#' figure fields: \code{pca_3d} below 10 samples, \code{samples_hm} when the
#' report drew no heatmap, \code{sample_dist} above
#' \code{.METAB_QC_VIEW_MAX_DIST_SAMPLES} samples or when no feature is
#' observed in every sample of the view.
#'
#' @param subsets  The module's subset descriptors: from
#'   \code{build_qc_subsets()}, or the \code{qc_view} pair.
#' @param plots    The module's plot list.
#' @param pre      The preprocessed object; its samples are \code{in_pre}.
#' @param cfg      \code{config$modes$metabolomics}.
#' @param color_var The colour column the module drew its PCA with.
#' @param pca_3d_ids Sample IDs of the module's own 3-D PCA.
#' @param qc_samples_loaded IDs of the pooled-QC samples among the loaded
#'   samples, before any sample filter (\code{mod_met_raw()}); NULL when not
#'   known, which makes a missing QC population "unavailable", never "absent".
#' @return list(qc_flag_column, qc_flag_value, without_qc, with_qc).
metab_qc_views <- function(subsets, plots, pre, cfg, color_var, pca_3d_ids,
                           qc_samples_loaded = NULL) {
  sample_col <- cfg$effects$samples %||% "sample_id"
  is_qc <- function(meta) metab_qc_flag_mask(meta, cfg[["qc"]])
  qc_column <- cfg[["qc"]][["qc_flag_column"]]
  pre_ids <- as.character(pre$meta[[sample_col]])

  cfg_view <- cfg
  cfg_view$effects$samples <- sample_col
  cfg_view$effects$color   <- color_var

  s_all  <- subsets[[1]]
  s_noqc <- if (length(subsets) >= 2) subsets[[2]] else s_all
  ids_of <- function(s) as.character(s$meta[[sample_col]])
  view_of <- function(s, pca_key, hm_key) {
    metab_qc_view_available(
      s, plots[[pca_key]], plots[[hm_key]],
      pca_3d = if (setequal(ids_of(s), pca_3d_ids)) plots$pca_3d,
      is_qc = is_qc, pre_ids = pre_ids, cfg_view = cfg_view)
  }
  noqc_key <- if (length(subsets) >= 2) "pca_1_2_noQC" else "pca_1_2_w_qc"
  if (is.null(plots$pca_1_2_w_qc) || is.null(plots[[noqc_key]])) {
    reason <- "the QC module drew no PCA (its colour column is not in the metadata)."
    return(list(qc_flag_column = qc_column,
                qc_flag_value  = cfg[["qc"]][["qc_flag_value"]],
                without_qc = metab_qc_view_empty("unavailable", reason),
                with_qc    = metab_qc_view_empty("unavailable", reason)))
  }

  qc_all <- is_qc(s_all$meta)
  conflict <- function(what) {
    warning("metabolomics Shiny payload: the 'without QC' view is unavailable: ", what,
            " sample_filter (which reads the is_QC column) and qc.qc_flag_column / ",
            "qc.qc_flag_value disagree; make them name the same samples.", call. = FALSE)
    metab_qc_view_empty("unavailable", paste(what, "sample_filter and the QC definition disagree."))
  }

  # ---- without pooled QC: every normalized sample that is not QC ----
  noqc_ids <- ids_of(s_noqc)
  intended <- ids_of(s_all)[!qc_all]
  without_qc <- if (length(intended) == 0L) {
    metab_qc_view_empty("unavailable", "every normalized sample is pooled QC.")
  } else if (any(is_qc(s_noqc$meta))) {
    conflict(sprintf("%d sample(s) the QC definition names as pooled QC remain among the analysed samples.",
                     sum(is_qc(s_noqc$meta))))
  } else if (!setequal(noqc_ids, intended)) {
    conflict(sprintf("%d sample(s) that are not pooled QC were removed with the QC samples.",
                     length(setdiff(intended, noqc_ids))))
  } else {
    view_of(s_noqc, noqc_key,
            if (length(subsets) >= 2) "dist_heatmap_noQC" else "dist_heatmap")
  }

  # ---- with pooled QC: every normalized sample ----
  with_qc <- if (is.null(qc_column)) {
    metab_qc_view_empty("no_qc_samples",
                        "the config declares no pooled QC samples (both qc keys are null).")
  } else if (any(qc_all)) {
    view_of(s_all, "pca_1_2_w_qc", "dist_heatmap")
  } else if (is.null(qc_samples_loaded)) {
    metab_qc_view_empty("unavailable",
                        "no pooled QC sample was normalized, and the loaded samples were not recorded.")
  } else if (length(qc_samples_loaded) > 0L) {
    message("metabolomics QC views: the pooled QC samples were removed before ",
            "normalization (sample_filter), so there is no 'with QC' view.")
    metab_qc_view_empty("unavailable", paste0(
      "the pooled QC samples were removed before normalization (sample_filter without ",
      "exclude_after_norm); they are not reconstructed."))
  } else {
    metab_qc_view_empty("no_qc_samples",
                        "no loaded sample carries the configured QC value.")
  }

  list(qc_flag_column = qc_column,
       qc_flag_value  = cfg[["qc"]][["qc_flag_value"]],
       without_qc = without_qc,
       with_qc    = with_qc)
}
