# R/domain/metabolomics/06e_mummichog_plots.R
#
# Presentation layer for the mummichog stage (05d): a MetaboAnalyst-style
# pathway bubble plot and a clean results table for the metabolomics HTML
# report, and the per-contrast report sections and their exports. These consume
# the pathway table the stage already produces (ma_pathway_results.tsv, read via
# read_mummichog_ma_pathways(), which adds `overlap_size`, `pathway_size` and the
# plotted `p-value`); they run NO analysis of their own.
#
# The plot and table builders are PURE — they return objects (a ggplot / a
# data.frame / a list) and never touch disk; save_mummichog_exports() writes
# the standalone exports. The p-value column is located tolerantly via
# .mmc_find_col() (06c).
#
# Dependencies (R): ggplot2, RColorBrewer (YlOrRd), optionally ggrepel (guarded).
# All already in renv.lock.


#' Build the mummichog pathway bubble plot
#'
#' MetaboAnalyst-style bubble plot of single-run mummichog pathway results:
#' enrichment ratio (x) vs significance (y), bubbles sized by pathway size and
#' coloured by -log10(p). A dashed line marks the significance cutoff and the
#' most significant pathways are labelled.
#'
#' @param pathways  A data.frame of mummichog pathway results (from
#'   `read_mummichog_ma_pathways()`): columns `pathway`, `overlap_size`,
#'   `pathway_size`, and a p-value column (literal `p-value`).
#' @param title     Plot title.
#' @param subtitle  Plot subtitle (e.g. the contrast). Optional.
#' @param p_cutoff  Significance cutoff for the dashed reference line.
#' @param label_top Number of most-significant pathways to label (needs
#'   `ggrepel`; silently unlabelled if it is unavailable).
#' @return A ggplot object, or `NULL` when there is nothing to plot (so the
#'   report section hides gracefully).
plot_mummichog_bubble <- function(pathways, title, subtitle = NULL,
                                  p_cutoff = 0.05, label_top = 8) {
  if (is.null(pathways) || !is.data.frame(pathways) || nrow(pathways) == 0) {
    return(NULL)
  }
  p_col <- .mmc_find_col(pathways,
                         c("p-value", "p.value", "pvalue", "p_value", "P.Value"),
                         "^p[._-]?value$")
  needed <- c("pathway", "overlap_size", "pathway_size")
  if (is.null(p_col) || !all(needed %in% names(pathways))) return(NULL)

  df <- data.frame(
    pathway      = as.character(pathways$pathway),
    overlap_size = suppressWarnings(as.numeric(pathways$overlap_size)),
    pathway_size = suppressWarnings(as.numeric(pathways$pathway_size)),
    p            = suppressWarnings(as.numeric(pathways[[p_col]])),
    stringsAsFactors = FALSE
  )
  df <- df[is.finite(df$p) & is.finite(df$pathway_size) & df$pathway_size > 0, ,
           drop = FALSE]
  if (nrow(df) == 0) return(NULL)

  df$enrichment_ratio <- df$overlap_size / df$pathway_size
  # -log10 with a floor so an exact-zero p (never expected here) can't blow up.
  df$neg_log10_p <- -log10(pmax(df$p, .Machine$double.eps))

  p <- ggplot2::ggplot(
    df, ggplot2::aes(x = .data$enrichment_ratio, y = .data$neg_log10_p)) +
    ggplot2::geom_hline(yintercept = -log10(p_cutoff),
                        linetype = "dashed", colour = "grey50") +
    ggplot2::annotate("text", x = Inf, y = -log10(p_cutoff),
                      label = sprintf("p = %g", p_cutoff),
                      hjust = 1.05, vjust = -0.5, size = 3, colour = "grey40") +
    ggplot2::geom_point(
      ggplot2::aes(size = .data$pathway_size, fill = .data$neg_log10_p),
      shape = 21, colour = "grey20", stroke = 0.3, alpha = 0.9) +
    ggplot2::scale_fill_distiller(palette = "YlOrRd", direction = 1,
                                  name = "-log10(p)") +
    ggplot2::scale_size_continuous(range = c(2, 10), name = "pathway size") +
    ggplot2::labs(
      title    = title,
      subtitle = subtitle,
      x        = "Enrichment ratio  (overlap / pathway size)",
      y        = "-log10(p-value)") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title    = ggplot2::element_text(face = "bold", hjust = 0.5),
      plot.subtitle = ggplot2::element_text(hjust = 0.5))

  # Label the most significant pathways (smallest p). ggrepel is optional across
  # the repo, so guard it and simply skip labels when it is not installed.
  if (label_top > 0 && requireNamespace("ggrepel", quietly = TRUE)) {
    lab_df <- df[order(df$p), , drop = FALSE]
    lab_df <- lab_df[seq_len(min(label_top, nrow(lab_df))), , drop = FALSE]
    p <- p + ggrepel::geom_text_repel(
      data = lab_df,
      ggplot2::aes(label = .data$pathway),
      size = 3, max.overlaps = Inf, box.padding = 0.5,
      min.segment.length = 0, seed = 42)
  }
  p
}

#' Build a clean, sorted mummichog pathway results table
#'
#' Reshapes the engine's pathway table into a compact, report-ready frame:
#' friendly column names and an added enrichment ratio, in MetaboAnalyst's own
#' row order (`ma_rank`). Intended for the report's `make_dt()`.
#'
#' `p.value` is FET, MetaboAnalyst's plotted p-value; the engine's other
#' statistics follow, and the adjusted columns are HOLM (MetaboAnalyst's
#' p.adjust default), named so that no reader can take them for BH/FDR.
#'
#' @param pathways A data.frame of mummichog pathway results from
#'   `read_mummichog_ma_pathways()`.
#' @return A data.frame with columns `Pathway`, `Overlap`, `Pathway size`,
#'   `Enrichment ratio`, `p.value`, `p.value EASE`, `p.value Gamma`,
#'   `p.value empirical`, `adj.p Holm FET`, `adj.p Holm EASE`,
#'   `adj.p Holm Gamma`; or `NULL` when empty. The p-value column is named
#'   `p.value` (dot, not hyphen) so the report's `make_dt()` formatter renders it
#'   in scientific notation rather than rounding.
build_mummichog_pathway_table <- function(pathways) {
  if (is.null(pathways) || !is.data.frame(pathways) || nrow(pathways) == 0) {
    return(NULL)
  }
  p_col <- .mmc_find_col(pathways,
                         c("p-value", "p.value", "pvalue", "p_value", "P.Value"),
                         "^p[._-]?value$")
  if (is.null(p_col) || !all(c("pathway", "overlap_size", "pathway_size") %in%
                             names(pathways))) {
    return(NULL)
  }
  overlap      <- suppressWarnings(as.numeric(pathways$overlap_size))
  pathway_size <- suppressWarnings(as.numeric(pathways$pathway_size))
  pval         <- suppressWarnings(as.numeric(pathways[[p_col]]))

  out <- data.frame(
    check.names = FALSE,
    stringsAsFactors = FALSE,
    "Pathway"          = as.character(pathways$pathway),
    "Overlap"          = overlap,
    "Pathway size"     = pathway_size,
    "Enrichment ratio" = round(overlap / pathway_size, 3),
    "p.value"          = pval
  )
  if (!.mmc_is_ma_table(pathways)) {
    .mmc_stop("not a pathway table of the mummichog stage (it lacks the ",
              "engine's ma_rank / FET / EASE / Gamma / Holm columns).")
  }
  num <- function(col) suppressWarnings(as.numeric(pathways[[col]]))
  out[["p.value EASE"]]      <- num("EASE")
  out[["p.value Gamma"]]     <- num("Gamma")
  out[["p.value empirical"]] <- num("Empirical")
  out[["adj.p Holm FET"]]    <- num("Holm_adj_FET")
  out[["adj.p Holm EASE"]]   <- num("Holm_adj_EASE")
  out[["adj.p Holm Gamma"]]  <- num("Holm_adj_Gamma")
  out[order(num("ma_rank")), , drop = FALSE]
}

#' Compose the mummichog report plot title and subtitle
#'
#' Derives a human-readable title/subtitle from the pipeline config and DE
#' results: `"Mummichog pathway analysis — <organism> (<model> model)"` with a
#' `"<contrast>, all features"` subtitle. The model tag is a heuristic short name
#' taken from the configured model (the leading token of a `model_ref` URL
#' basename, e.g. `cre_kegg_20260711.json` -> `cre`; else a `model_json`
#' basename); with neither, the title names no model. The contrast defaults to
#' the first DE table's name, prettified `A_vs_B` -> `A vs B`.
#'
#' @param config Full pipeline config.
#' @param de_res Optional DE results; when `contrast` is not given, the subtitle
#'   uses `names(de_res$de_tables)[1]`.
#' @param contrast Optional explicit contrast label for the subtitle (takes
#'   precedence over `de_res`). Used to title per-contrast mummichog sections.
#' @return A list with character scalars `title` and `subtitle` (subtitle may be
#'   `NULL` when no contrast is available).
mummichog_report_titles <- function(config, de_res = NULL, contrast = NULL) {
  mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()

  organism <- config$modes$metabolomics$organism
  organism <- trimws(paste(unlist(organism), collapse = " "))

  model_tag <- if (!is.null(mummi_cfg$model_ref$url) &&
                   nzchar(mummi_cfg$model_ref$url)) {
    base <- sub("\\.json$", "", basename(mummi_cfg$model_ref$url),
                ignore.case = TRUE)
    sub("_.*$", "", base)                     # cre_kegg_20260711 -> cre
  } else if (!is.null(mummi_cfg$model_json) && nzchar(mummi_cfg$model_json)) {
    sub("\\.json$", "", basename(mummi_cfg$model_json), ignore.case = TRUE)
  } else {
    NULL
  }
  model_part <- if (is.null(model_tag)) "" else sprintf(" (%s model)", model_tag)

  title <- if (nzchar(organism)) {
    sprintf("Mummichog pathway analysis — %s%s", organism, model_part)
  } else {
    sprintf("Mummichog pathway analysis%s", model_part)
  }

  if (is.null(contrast) && !is.null(de_res$de_tables) &&
      length(de_res$de_tables) > 0) {
    contrast <- names(de_res$de_tables)[1]
  }
  subtitle <- if (!is.null(contrast) && nzchar(contrast)) {
    paste0(gsub("_vs_", " vs ", contrast, fixed = TRUE), ", all features")
  } else {
    NULL
  }

  list(title = title, subtitle = subtitle)
}

#' Find one contrast's DE table
#'
#' The ranking statistic GSEA needs lives in the DE result, keyed by the same
#' contrast label the mummichog stage ran under. Falls back to the single-table
#' shapes the stage itself accepts (05b), in the same order, so a config the
#' stage runs happily does not silently lose GSEA.
#'
#' Returns NULL rather than guessing when several tables are present and none
#' matches: picking one arbitrarily would rank a contrast on another contrast's
#' statistics. The caller reports that by name.
#'
#' @param de_res   DE result list, or NULL.
#' @param contrast Contrast label to look up.
#' @return A data.frame, or NULL when none can be resolved unambiguously.
#' @noRd
.mmc_de_table_for_contrast <- function(de_res, contrast) {
  if (is.null(de_res)) return(NULL)
  tabs <- de_res$de_tables
  if (!is.null(tabs) && length(tabs) > 0) {
    if (!is.null(contrast) && contrast %in% names(tabs)) return(tabs[[contrast]])
    if (length(tabs) == 1L) return(tabs[[1]])
    return(NULL)
  }
  if (is.data.frame(de_res$summary_df)) return(de_res$summary_df)
  if (is.data.frame(de_res)) return(de_res)
  NULL
}

#' Build per-contrast mummichog report sections
#'
#' Turns the per-contrast pathway tables (from `metab_mummichog_report_pathways`)
#' into ready-to-render report sections: a bubble plot + a sorted table + a
#' per-contrast title for each contrast that has a usable result, and, when the
#' mummichog output files and a readable metabolic model are supplied, that
#' contrast's supporting evidence. Reads files but writes none — the report
#' module saves the standalone exports separately.
#'
#' The evidence layer is additive and fail-soft: it recomputes no statistics,
#' and a contrast whose evidence cannot be built still renders its ORA plot and
#' table with `evidence = NULL`.
#'
#' @param pathways_by_contrast Named list keyed by contrast, each a mummichog
#'   pathway tibble (or NULL). Also tolerates a single tibble (one contrast).
#' @param config Full pipeline config (for titles + the p-value cutoff line).
#' @param files  Flat character vector of every mummichog output file across all
#'   contrasts (the `format = "file"` target's value). The evidence layer reads
#'   the matched-feature tables from it; omit it and every section's
#'   `evidence` is `NULL`, with the reason in `evidence_note`.
#' @param row_data Feature annotations (`pre$row_data`), normalised to the
#'   generic contract for the agreement comparison. Omit it and every feature
#'   reads "Not assessed".
#' @param de_res DE result list for the features mummichog ran on
#'   (`metab_mummichog_de_res`). Supplies the log2FC of the evidence's features
#'   and the size of each contrast's DE table. Omit it and those are empty,
#'   with the reason in `evidence_log2fc_note`.
#' @param model  Metabolic model index from `mmc_load_model_pathways()`; when
#'   `NULL` it is resolved from `config` once for all contrasts. Without a
#'   readable model there is no evidence to build.
#' @param enrichment_res Identified-metabolite enrichment results
#'   (`mod_metabolomics_enrichment()`), read by the Summary to say whether a
#'   mummichog pathway is also supported there. Omit it and every comparable
#'   pathway reads "Not tested".
#' @param main_de_res The main analysis's DE result list (`metab_de_res`), for
#'   the input counts' overall DE selection (`pass_any_contrast`), which
#'   belongs to the main analysis even when mummichog has features of its own.
#'   Defaults to `de_res`: one population, one DE result.
#' @return A named list keyed by contrast, each `list(title, subtitle, plot,
#'   table, gsea, gsea_plot, evidence, summary, slug, ...)`. `summary` is the
#'   table from `build_mummichog_summary()`. `slug` is a filesystem-safe,
#'   de-duplicated token for the contrast (mirrors the engine's per-contrast
#'   directory naming) so the standalone exports never collide. `plot` remains
#'   the ORA bubble and keeps its meaning; `gsea` is the engine's GSEA result
#'   (`attr(, "ma_gsea")` of the pathway table, `read_mummichog_ma_pathways()`)
#'   and `gsea_plot` its scatter, both `NULL` when GSEA did not run.
#'   `evidence` is the three-frame list from
#'   `build_mummichog_ma_pathway_evidence()`, or `NULL`; `evidence_note` is the
#'   reason evidence was not built (NULL when it was), and
#'   `evidence_log2fc_note` likewise says why its `Feature log2FC (DE)` column
#'   is empty or incomplete. `gsea_evidence`, `gsea_evidence_note` and
#'   `gsea_evidence_log2fc_note` are the same three for the GSEA Evidence
#'   (`build_mummichog_ma_gsea_evidence()`, 06w), which is separate from the
#'   ORA evidence; all three are NULL when GSEA did not run, and the note says
#'   why the evidence was not built otherwise (legacy method, results without
#'   EC score provenance, a refusal). The presentation fields (06t), which the Shiny
#'   payload does not carry: `overview` (every pathway,
#'   `build_mummichog_overview()`; its first rows are `summary`'s),
#'   `ora_detail` (`build_mummichog_ora_detail()`), `input_counts`
#'   (`mmc_input_counts()`), `p_cutoff`, `de_contrast` (the DE contrast the
#'   section belongs to), `ma_info` (the run record) and `candidate_names`
#'   (model names of the candidates the features matched,
#'   `mmc_candidate_name_map()`), read by the workbook only. Empty list when
#'   there is nothing to show.
build_mummichog_report_sections <- function(pathways_by_contrast, config,
                                            files = NULL, row_data = NULL,
                                            de_res = NULL, model = NULL,
                                            enrichment_res = NULL,
                                            main_de_res = de_res) {
  if (is.null(pathways_by_contrast)) return(list())
  # Tolerate a bare single tibble (name it "contrast").
  if (is.data.frame(pathways_by_contrast)) {
    pathways_by_contrast <- list(contrast = pathways_by_contrast)
  }
  mummi_cfg <- config$modes$metabolomics$enrichment$mummichog %||% list()
  p_cut <- mummi_cfg$p_cutoff %||% 0.05
  # Independent switch, defaulting to ON so configs written before GSEA existed
  # keep working and gain it. The stage's own `enabled` still gates everything:
  # without it there are no files to read.
  gsea_enabled <- isTRUE(mummi_cfg$gsea_enabled %||% TRUE)

  nms <- names(pathways_by_contrast)
  if (is.null(nms)) nms <- paste0("contrast_", seq_along(pathways_by_contrast))

  # Resolved once for every contrast: the model's pathway membership (mummichog
  # exports none, so it comes from the model the stage ran on) and the dataset's
  # own annotations flattened to the generic contract.
  if (is.null(model) && !is.null(files) && length(files) > 0) {
    model <- mmc_load_model_pathways(config)
  }
  # The HMDB -> KEGG mapping is optional; a config without a resolvable paths
  # block must not cost us the whole evidence layer.
  mapping_file <- tryCatch(
    resolve_input_path(config, config$modes$metabolomics$enrichment$mapping_file),
    error = function(e) NULL
  )
  annot <- normalize_metab_annotation(row_data, mapping_file = mapping_file)
  files_by_contrast <- if (is.null(files)) list() else
    group_mummichog_files_by_contrast(files)
  # The pathway ids the identified-metabolite enrichment can speak about; a
  # mummichog pathway outside them is not comparable with it at all.
  library_ids <- mmc_identified_pathway_library(config)

  sections <- list()
  for (i in seq_along(pathways_by_contrast)) {
    contrast <- nms[[i]]
    pw       <- pathways_by_contrast[[i]]
    if (is.null(pw) || !is.data.frame(pw) || nrow(pw) == 0) next
    ttl  <- mummichog_report_titles(config, contrast = contrast)
    plot <- plot_mummichog_bubble(pw, title = ttl$title,
                                  subtitle = ttl$subtitle, p_cutoff = p_cut)
    tbl  <- build_mummichog_pathway_table(pw)
    if (is.null(plot)) next            # nothing plottable -> skip this contrast
    de_tbl <- .mmc_de_table_for_contrast(de_res, contrast)

    # -- supporting evidence (additive, fail-soft) ---------------------------
    # Read from the engine's matched-feature table (06s). A missing piece is
    # not silent: the reason travels with the section and the report shows it,
    # and a failure here never costs the contrast its ORA plot and table.
    ev <- mmc_ma_section_evidence(pw, files_by_contrast[[contrast]], model,
                                  annot, de_table = de_tbl, contrast = contrast)
    evidence <- ev$evidence

    # The engine ran its GSEA in the stage, on the same ECs and pathway sets as
    # the ORA (06o); its result travels with the pathway table.
    gsea <- if (gsea_enabled) attr(pw, "ma_gsea") else NULL
    # GSEA Evidence (06w): separate from the ORA evidence above and built the
    # same fail-soft way; none without a GSEA result.
    gev <- if (is.null(gsea)) list(evidence = NULL, note = NULL, log2fc_note = NULL) else
      mmc_ma_section_gsea_evidence(pw, files_by_contrast[[contrast]], model,
                                   annot, de_table = de_tbl, contrast = contrast)
    # Same cutoff the ORA plot and the report's figure legends use: the legend
    # states the value from config, so a scatter drawn at the function default
    # would put its dashed line somewhere the caption does not claim.
    gsea_plot <- if (is.null(gsea)) NULL else
      plot_mummichog_gsea_scatter(gsea$table, title = ttl$title,
                                  subtitle = ttl$subtitle, p_cutoff = p_cut)

    identified <- mmc_identified_support(enrichment_res, contrast)
    summary <- build_mummichog_summary(
      tbl, gsea_table = gsea$table, evidence = evidence,
      pathway_ids = model$pathway_ids,
      identified  = identified,
      library_ids = library_ids, p_cutoff = p_cut)
    # Reader-facing presentation (06t), beside -- never instead of -- the
    # Summary and ORA table above, which are the Shiny app's contract. Built
    # from the same objects and the same Summary builder, so its first rows
    # are the Summary's rows.
    overview <- build_mummichog_overview(
      tbl, gsea_table = gsea$table, evidence = evidence,
      pathway_ids = model$pathway_ids, identified = identified,
      library_ids = library_ids, p_cutoff = p_cut,
      evidence_note = ev$note,
      gsea_evidence = gev$evidence, gsea_evidence_note = gev$note,
      gsea_method = gsea$method)

    sections[[contrast]] <- list(title = ttl$title, subtitle = ttl$subtitle,
                                 plot = plot, table = tbl,
                                 gsea = gsea, gsea_plot = gsea_plot,
                                 evidence = evidence, summary = summary,
                                 evidence_note = ev$note,
                                 evidence_log2fc_note = ev$log2fc_note,
                                 gsea_evidence = gev$evidence,
                                 gsea_evidence_note = gev$note,
                                 gsea_evidence_log2fc_note = gev$log2fc_note,
                                 # Model names of the candidates the features
                                 # matched, in the ORA and the GSEA Evidence,
                                 # for the workbook (06v) only.
                                 candidate_names = if (!is.null(evidence) ||
                                                       !is.null(gev$evidence))
                                   mmc_candidate_name_map(rbind(
                                     evidence$feature_table[.MMC_FEATURE_CAND_COL],
                                     gev$evidence$feature_table[.MMC_FEATURE_CAND_COL]),
                                     model),
                                 overview = overview,
                                 ora_detail = build_mummichog_ora_detail(pw, tbl),
                                 input_counts = mmc_input_counts(pw, de_tbl, main_de_res),
                                 p_cutoff = p_cut,
                                 de_contrast = contrast,
                                 ma_info = attr(pw, "ma_info"))
  }

  # Assign a de-duplicated, filesystem-safe slug per section (same sanitise +
  # make.unique idiom the engine uses for contrast directories), so two labels
  # that collapse to the same token get distinct export filenames instead of
  # overwriting each other. Used by save_mummichog_exports() for the suffix.
  if (length(sections) > 0) {
    slugs <- make.unique(gsub("[^A-Za-z0-9]+", "_", names(sections)), sep = "_")
    for (i in seq_along(sections)) sections[[i]]$slug <- slugs[[i]]
  }
  sections
}

#' The presentation export paths of one contrast slug
#'
#' The single list of the file names `save_mummichog_exports()` writes for a
#' contrast, used wherever those exports are cleared without a section.
#'
#' @param dest_dir The `mummichog_pinned/` directory.
#' @param slug     The contrast's export slug.
#' @param all      FALSE for the GSEA exports (table, scatter and the GSEA
#'   Evidence tables) and the Summary only; TRUE adds the ORA bubble and pathway
#'   table and the ORA evidence tables.
#' @return Character vector of paths (whether or not they exist).
#' @noRd
.mmc_contrast_export_paths <- function(dest_dir, slug, all = FALSE) {
  stem <- function(s, ext) file.path(dest_dir, paste0(s, slug, ext))
  c(stem("mummichog_gsea_table_", c(".tsv", ".csv")),
    stem("mummichog_gsea_scatter_", c(".png", ".pdf")),
    stem(rep(paste0(.MMC_GSEA_EVIDENCE_STEMS, "_"), each = 2), c(".tsv", ".csv")),
    stem("mummichog_summary_", c(".tsv", ".csv")),
    if (all) c(
      stem("mummichog_pathway_bubble_", c(".png", ".pdf")),
      stem("mummichog_pathway_table_", c(".tsv", ".csv")),
      stem(rep(c("mummichog_evidence_pathways_",
                 "mummichog_evidence_empirical_compounds_",
                 "mummichog_evidence_features_"), each = 2),
           c(".tsv", ".csv"))))
}

#' Clear GSEA and Summary exports belonging to contrasts with no report section
#'
#' `save_mummichog_exports()` clears a contrast's stale GSEA and Summary files
#' by name, but it only runs for contrasts that HAVE a section. A contrast the
#' mummichog stage ran whose ORA table is absent or unplottable produces no
#' section, so nothing clears those exports and a previous run's tables survive
#' on disk reading as current.
#'
#' Deliberately narrow: it removes only the four GSEA files, the six GSEA
#' Evidence files and the two Summary files, only for contrasts with no live
#' section, and never a slug a live section owns. Whether such a
#' contrast should get a GSEA analysis at all is a separate question about the
#' section contract, tracked rather than decided here.
#'
#' One exception widens it: a contrast the MetaboAnalyst-compatible engine
#' recorded as failed (`ma_failed.json`, 06n) has no current result at all, so
#' its ORA bubble and pathway table and its evidence exports are removed too.
#'
#' @param files    Flat character vector of every mummichog output file.
#' @param sections The sections from `build_mummichog_report_sections()`.
#' @param out_dir  Metabolomics mode output directory.
#' @return Character vector of the files removed (may be empty).
clear_orphan_mummichog_gsea_exports <- function(files, sections, out_dir) {
  if (length(files) == 0) return(character(0))
  groups <- group_mummichog_files_by_contrast(files)
  if (length(groups) == 0) return(character(0))

  live <- vapply(sections, function(s) s$slug %||% NA_character_, character(1),
                 USE.NAMES = FALSE)
  live <- live[!is.na(live)]
  # Same sanitise AND the same make.unique the slugs are built from. Sanitising
  # each label independently would collapse a colliding pair to one token, and
  # the `_1` member's stale files would never be named -- which is exactly the
  # case this function exists to catch.
  #
  # Over the full contrast list, not the sections: the suffixes are assigned
  # within the collision group, so the SET of possible slugs is the same
  # whatever order the groups arrive in, even though which contrast owns which
  # suffix may differ from the section numbering. Only the set is used, and
  # subtracting `live` means a file the current run wrote can never be picked
  # up here however the two numberings disagree.
  all_slugs <- make.unique(gsub("[^A-Za-z0-9]+", "_", names(groups)), sep = "_")
  orphans <- setdiff(all_slugs, live)
  if (length(orphans) == 0) return(character(0))
  # A contrast the MetaboAnalyst-compatible engine recorded as FAILED this run
  # (06n) has no current result of any kind, so every export of its slug is
  # stale -- the ORA bubble and table and the evidence tables too, not only
  # the GSEA and Summary files every orphan loses.
  failed_slugs <- all_slugs[vapply(groups, .mmc_ma_contrast_failed, logical(1),
                                   USE.NAMES = FALSE)]

  dest_dir <- file.path(out_dir, "mummichog_pinned")
  paths <- unlist(lapply(orphans, function(slug) {
    .mmc_contrast_export_paths(dest_dir, slug, all = slug %in% failed_slugs)
  }), use.names = FALSE)

  gone <- paths[file.exists(paths)]
  unlink(gone)
  gone
}

#' Save the mummichog report plot and table as standalone files
#'
#' Writes the presentation exports for the mummichog stage into the
#' `mummichog_pinned/` folder, next to the engine's per-contrast result
#' directories: the bubble plot as PNG + PDF and the sorted pathway table as
#' TSV + CSV. These are report artefacts derived from the results — the
#' engine's own result files (ma_*) are left untouched.
#'
#' Each ggsave is guarded (matching the DE/enrichment modules): a device
#' failure warns and skips that file rather than aborting report generation, so
#' the return vector lists only the files actually written.
#'
#' @param plot   A ggplot from `plot_mummichog_bubble()`, or NULL.
#' @param table  A data.frame from `build_mummichog_pathway_table()`, or NULL.
#' @param out_dir Metabolomics mode output directory (metab_out_dir); files land
#'   in its `mummichog_pinned/` subdirectory.
#' @param contrast_label Optional contrast tag woven into the filenames
#'   (e.g. `"LL_vs_HL"`); sanitised to a safe token.
#' @param evidence Optional three-frame list from
#'   `build_mummichog_ma_pathway_evidence()`. Each frame is written as TSV + CSV
#'   beside the pathway table; the HTML report caps its drill-down, so these are
#'   the complete tables. This contrast's six evidence files are removed first,
#'   by name, so a run that comes back without evidence (or without one frame)
#'   cannot leave the previous run's tables behind. Exports of other kinds, of
#'   other contrasts, and anything else in the directory are left alone.
#' @param gsea Optional GSEA result (a section's `gsea`); its table is
#'   written as `mummichog_gsea_table_<contrast>.{tsv,csv}`.
#' @param gsea_plot Optional scatter from `plot_mummichog_gsea_scatter()`;
#'   written as `mummichog_gsea_scatter_<contrast>.{png,pdf}`. This contrast's
#'   four GSEA files are cleared by name first, for the same reason the evidence
#'   ones are: GSEA can legitimately disappear from a rerun.
#' @param summary Optional Summary table from `build_mummichog_summary()`;
#'   written as `mummichog_summary_<contrast>.{tsv,csv}` (a zero-row table is
#'   still written: "nothing reached nominal p" is a result). Cleared by name
#'   first, like the others.
#' @param gsea_evidence Optional three-frame list from
#'   `build_mummichog_ma_gsea_evidence()`, written as
#'   `mummichog_gsea_evidence_{pathways,empirical_compounds,features}_<contrast>.{tsv,csv}`:
#'   every tested pathway, including those without a p-value. This contrast's
#'   six GSEA Evidence files are cleared by name first, like the ORA evidence
#'   ones.
#' @return Character vector of the files written (may be empty).
save_mummichog_exports <- function(plot, table, out_dir, contrast_label = NULL,
                                   gsea = NULL, gsea_plot = NULL,
                                   evidence = NULL, summary = NULL,
                                   gsea_evidence = NULL) {
  # Write next to the engine's per-contrast result directories, so every
  # mummichog artefact sits together under mummichog_pinned/. The stage runs
  # first and clears only its own result files, so these top-level files persist.
  dest_dir <- file.path(out_dir, "mummichog_pinned")
  suffix <- if (!is.null(contrast_label) && nzchar(contrast_label)) {
    paste0("_", gsub("[^A-Za-z0-9]+", "_", contrast_label))
  } else {
    ""
  }

  # Clear this contrast's evidence exports before writing whatever this run
  # produced. A rerun can legitimately come back without evidence -- no readable
  # model, a model that is not the one the run used, or the fail-soft branch in
  # build_mummichog_report_sections() -- and a single frame
  # can be missing from an otherwise good set. {targets} stops tracking paths a
  # later run omits but never deletes them, so without this the report correctly
  # omits the tab while last run's tables stay on disk reading as current.
  #
  # Ahead of the nothing-to-save return, so a contrast that comes back empty is
  # covered too, and unconditional, so the per-frame case is. Only these
  # twelve names (the ORA evidence's six and the GSEA Evidence's six), never a
  # pattern: the pathway and plot exports, other contrasts, and anything else
  # in the directory are untouched.
  evidence_exports <- file.path(
    dest_dir,
    paste0(rep(c("mummichog_evidence_pathways",
                 "mummichog_evidence_empirical_compounds",
                 "mummichog_evidence_features",
                 .MMC_GSEA_EVIDENCE_STEMS), each = 2),
           suffix, c(".tsv", ".csv")))
  unlink(evidence_exports[file.exists(evidence_exports)])

  # Same reasoning, same by-name discipline, for this contrast's GSEA exports:
  # GSEA can legitimately vanish from a rerun (switched off, no DE table for the
  # contrast, no pathway through the size filter) and the stale table would read
  # as current. Scoped to these four names only -- the general stale-output
  # problem is #299 and is not touched here.
  gsea_exports <- c(
    file.path(dest_dir, paste0("mummichog_gsea_table", suffix, c(".tsv", ".csv"))),
    file.path(dest_dir, paste0("mummichog_gsea_scatter", suffix, c(".png", ".pdf")))
  )
  unlink(gsea_exports[file.exists(gsea_exports)])

  summary_exports <- file.path(dest_dir,
                               paste0("mummichog_summary", suffix, c(".tsv", ".csv")))
  unlink(summary_exports[file.exists(summary_exports)])

  if (is.null(plot) && is.null(table) && is.null(evidence) &&
      is.null(gsea) && is.null(gsea_plot) && is.null(summary) &&
      is.null(gsea_evidence)) {
    return(character(0))
  }

  ensure_dir(dest_dir)
  written <- character(0)

  # One guarded ggsave for both plots: a device failure warns and skips that
  # file rather than aborting the report, and the GSEA scatter gets the same
  # treatment the bubble already had instead of a second copy of it.
  save_plot <- function(p, stem) {
    if (is.null(p)) return(character(0))
    out <- character(0)
    for (f in file.path(dest_dir, paste0(stem, suffix, c(".png", ".pdf")))) {
      ok <- tryCatch({
        ggplot2::ggsave(f, p, width = 11, height = 8, dpi = 300)
        TRUE
      }, error = function(e) {
        warning("mummichog export failed for ", basename(f), ": ",
                conditionMessage(e))
        FALSE
      })
      if (isTRUE(ok) && file.exists(f)) out <- c(out, f)
    }
    out
  }
  written <- c(written, save_plot(plot, "mummichog_pathway_bubble"))
  written <- c(written, save_plot(gsea_plot, "mummichog_gsea_scatter"))

  # NULL only: a zero-row frame is still a result, and the pathway table's
  # existing behaviour (written whenever it is not NULL) must not change.
  # quote = "needed" on the TSV too: write_tsv() defaults to "none", which
  # writes a field holding a newline, tab or double quote raw and splits or
  # shifts its record. Both files now parse back to the same frame (#305).
  save_tsv_csv <- function(df, stem) {
    if (is.null(df) || !is.data.frame(df)) return(character(0))
    tsv <- file.path(dest_dir, paste0(stem, suffix, ".tsv"))
    csv <- file.path(dest_dir, paste0(stem, suffix, ".csv"))
    readr::write_tsv(df, tsv, quote = "needed")
    readr::write_csv(df, csv)
    c(tsv, csv)
  }

  if (!is.null(table)) {
    written <- c(written, save_tsv_csv(table, "mummichog_pathway_table"))
  }

  written <- c(written, save_tsv_csv(summary, "mummichog_summary"))

  # The report caps its GSEA table too; this is the complete one.
  if (!is.null(gsea)) {
    written <- c(written, save_tsv_csv(gsea$table, "mummichog_gsea_table"))
  }

  # The report's drill-down is capped; these carry every row.
  if (!is.null(evidence)) {
    written <- c(
      written,
      save_tsv_csv(evidence$pathway_summary, "mummichog_evidence_pathways"),
      save_tsv_csv(evidence$ec_table, "mummichog_evidence_empirical_compounds"),
      save_tsv_csv(evidence$feature_table, "mummichog_evidence_features")
    )
  }
  if (!is.null(gsea_evidence)) {
    written <- c(
      written,
      save_tsv_csv(gsea_evidence$pathway_summary, .MMC_GSEA_EVIDENCE_STEMS[[1]]),
      save_tsv_csv(gsea_evidence$ec_table, .MMC_GSEA_EVIDENCE_STEMS[[2]]),
      save_tsv_csv(gsea_evidence$feature_table, .MMC_GSEA_EVIDENCE_STEMS[[3]])
    )
  }

  written
}
