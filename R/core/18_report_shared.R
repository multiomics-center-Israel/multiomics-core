# R/core/18_report_shared.R
#
# Report helpers SHARED by the metabolomics and lipidomics HTML reports
# (report_metabolomics.Rmd / report_lipidomics.Rmd).
#
# The Rmds render in a child R session that does not inherit functions sourced
# by _targets.R, so each report sources this file itself (walking up from the
# rendered Rmd to the project root, like 17_cutoff_panel.R). Before this file
# existed each Rmd carried its own copy of these helpers; the copies drifted
# (e.g. the lipidomics copy of the contrast-label helper stopped matching the
# pipeline's column names and silently emptied the whole DE section).
#
# Rule: anything used by BOTH reports lives here. Report-specific helpers stay
# in their own Rmd.
#
# Globals these helpers read from the calling report (looked up dynamically):
#   commentary, has_commentary  -- AI commentary (render_commentary)

if (!exists("%||%", mode = "function")) `%||%` <- function(a, b) if (is.null(a)) b else a


# ==== Group colours (2026-11-14) =============================================
# ONE colour per experimental group for the whole run: every plot -- all-groups
# and per-contrast (2-group) views alike -- looks colours up BY GROUP NAME here.
# assign_group_colors() (R/core/04_config.R) fills config$modes$<mode>$effects$colors
# for all groups at config load; the reports also set options(rpt.group_colors)
# so safe_print_plot() re-applies the map to every ggplot it prints.

.grp_base_palette <- c(
    "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00",
    "#A65628", "#F781BF", "#1B9E77", "#D95F02", "#7570B3",
    "#E7298A", "#66A61E", "#E6AB02", "#80B1D3", "#FB8072",
    "#BEBADA", "#FDB462", "#B3DE69", "#BC80BD", "#8DD3C7")
.grp_qc_color <- "#7F7F7F"
.is_qc_level <- function(x) grepl("^(qc|pool|pooled|blank|blk)([^a-z]|$)", tolower(trimws(x)))

#' Named colour vector for `levels`
#'
#' @param levels    group names to colour.
#' @param colors    effects$colors: named list/vector (by group) -- used by name;
#'                  an unnamed vector is taken positionally (legacy configs).
#' @param qc_levels levels to draw grey (QC pools / blanks); names that look
#'                  like QC/pool/blank are grey anyway.
#' Unnamed levels get the next palette colours not already used, in sorted
#' order, so the result does not depend on which subset is plotted when the
#' full map is in `colors` (the normal case after assign_group_colors()).
resolve_group_colors <- function(levels, colors = NULL, qc_levels = character(0)) {
    levels <- unique(as.character(levels[!is.na(levels)]))
    if (!length(levels)) return(stats::setNames(character(0), character(0)))
    ov <- unlist(colors)
    out <- stats::setNames(rep(NA_character_, length(levels)), levels)
    if (!is.null(ov) && (is.null(names(ov)) || !any(nzchar(names(ov))))) {
        n <- length(levels)
        pal <- if (n <= length(ov)) ov[seq_len(n)] else grDevices::colorRampPalette(ov)(n)
        out[] <- pal
        return(out)
    }
    if (!is.null(ov)) {
        hit <- intersect(names(ov), levels)
        out[hit] <- ov[hit]
    }
    miss <- names(out)[is.na(out)]
    if (length(miss)) {
        qc <- miss[miss %in% qc_levels | .is_qc_level(miss)]
        out[qc] <- .grp_qc_color
        rest <- sort(setdiff(miss, qc))
        if (length(rest)) {
            free <- setdiff(.grp_base_palette, c(unname(ov), unname(out)))
            if (length(free) < length(rest))
                free <- c(free, grDevices::colorRampPalette(.grp_base_palette)(length(rest) + 20L))
            out[rest] <- free[seq_along(rest)]
        }
    }
    out
}

#' Re-apply the run's group colours to a ggplot whose colour/fill is mapped to
#' group names (all values must be known groups). Other mappings (Up/Down,
#' lipid function, ...) are left alone. Patchwork objects are left alone.
rpt_recolor <- function(p, cmap = getOption("rpt.group_colors")) {
    if (is.null(cmap) || !length(cmap) || !inherits(p, "ggplot") || inherits(p, "patchwork"))
        return(p)
    for (a in c("colour", "fill")) {
        q <- p$mapping[[a]]
        if (is.null(q)) for (l in p$layers) if (!is.null(l$mapping[[a]])) { q <- l$mapping[[a]]; break }
        if (is.null(q)) next
        v <- tryCatch(rlang::eval_tidy(q, data = p$data), error = function(e) NULL)
        if (is.null(v) || !(is.character(v) || is.factor(v))) next
        u <- unique(as.character(v[!is.na(v)]))
        if (!length(u) || !all(u %in% names(cmap))) next
        sc <- if (a == "colour") ggplot2::scale_colour_manual(values = cmap, breaks = u, aesthetics = "colour")
              else ggplot2::scale_fill_manual(values = cmap, breaks = u, aesthetics = "fill")
        if (is.factor(v)) sc$breaks <- intersect(levels(v), u)
        p <- suppressMessages(p + sc)
    }
    p
}

#' Matrix to SHOW per-sample values (DE table, explorer, heatmaps, per-contrast PCA):
#' sample-normalised + transformed, NOT scaled -- the matrix the DE was run on.
#' Lipidomics: expr_log is exactly that. Metabolomics: expr_log is log2 of the
#' raw (filtered) data WITHOUT sample normalisation (PQN etc.); the normalised,
#' unscaled matrix is expr_work. Before 2026-11-14 the metabolomics report
#' showed expr_log -> boxplots / values could point the opposite way to logFC
#' when normalisation factors differ between groups (Regev Cr vs Ld).
rpt_display_matrix <- function(pre) {
    if (identical(pre$info$mode, "metabolomics") && !is.null(pre$expr_work)) return(pre$expr_work)
    pre$expr_log %||% pre$expr_work
}

#' Parse "A - B" / "A_vs_B" into c(num, den), matched against known group names
rpt_contrast_groups <- function(contrast, levels = NULL) {
    for (sep in c(" - ", "_vs_", "-")) {
        parts <- trimws(strsplit(contrast, sep, fixed = TRUE)[[1]])
        if (length(parts) != 2) next
        if (is.null(levels) || all(parts %in% levels)) return(parts)
        # labels with spaces stripped / make.names'd
        m <- vapply(parts, function(x) {
            h <- levels[gsub(" ", "", levels) == gsub(" ", "", x) | make.names(levels) == x]
            if (length(h)) h[1] else NA_character_
        }, character(1))
        if (!anyNA(m)) return(unname(m))
    }
    NULL
}


# ==== Contrasts ===============================================================

#' Resolve the label a contrast is stored under in a DE summary_df
#'
#' The two domains label contrasts differently: metabolomics uses the
#' Contrast_name of its contrasts table (e.g. "A_vs_B"), lipidomics uses the
#' space-stripped expression ("A-B"). Rather than guessing, try the candidate
#' labels and return the one that actually has columns in \code{summary_df}.
#'
#' @param summary_df Wide DE summary (linearFC.<cn>, pvalue.<cn>, ...).
#' @param contrast   Contrast as written in config, e.g. "A - B" or "A_vs_B".
#' @return The matching label, or the first candidate when none match.
rpt_contrast_label <- function(summary_df, contrast) {
    parts <- trimws(strsplit(contrast, " - ", fixed = TRUE)[[1]])
    cands <- unique(c(
        contrast,
        gsub(" ", "", contrast),
        gsub(" ", "", paste(parts, collapse = "_vs_")),
        paste(parts, collapse = "_vs_")
    ))
    cols <- names(summary_df %||% list())
    for (cn in cands) {
        if (any(cols %in% paste0(c("linearFC.", "pvalue.", "P.Value."), cn))) return(cn)
    }
    cands[2]
}

#' Per-contrast DE table from a wide summary_df
#'
#' Accepts both column conventions: "pvalue."/"padj." (current) and
#' "P.Value."/"adj.P.Val." (legacy). logFC is back-computed from the signed
#' linear FC.
#'
#' @param summary_df Wide DE summary.
#' @param label      Label from rpt_contrast_label().
#' @return data.frame(feature_id, logFC, AveExpr, P.Value, adj.P.Val).
rpt_contrast_table <- function(summary_df, label) {
    linear_fc <- summary_df[[paste0("linearFC.", label)]]
    if (is.null(linear_fc)) stop("no DE columns for contrast '", label, "'")
    logfc <- ifelse(linear_fc >= 0, log2(linear_fc), -log2(abs(linear_fc)))
    pick <- function(a, b) if (paste0(a, label) %in% names(summary_df)) paste0(a, label) else paste0(b, label)
    data.frame(
        feature_id = summary_df$feature_id,
        logFC      = logfc,
        AveExpr    = summary_df[[paste0("AveExpr.", label)]],
        P.Value    = summary_df[[pick("pvalue.", "P.Value.")]],
        adj.P.Val  = summary_df[[pick("padj.", "adj.P.Val.")]],
        stringsAsFactors = FALSE
    )
}

#' Names of the raw p-value columns of a summary_df (either convention)
rpt_pvalue_cols <- function(summary_df) {
    cols <- grep("^pvalue\\.", colnames(summary_df), value = TRUE)
    if (length(cols) == 0) cols <- grep("^P\\.Value\\.", colnames(summary_df), value = TRUE)
    cols
}


#' Resolve output-file paths recorded by the pipeline
#'
#' Modules record files relative to the PROJECT root (e.g.
#' "./outputs/<proj>/Results_.../Diagnostic_plots/volcano_A-B_padj.png"), but
#' the report renders with the working directory at the report's own folder, so
#' a plain file.exists() on those paths is FALSE and every figure looked up
#' this way was silently skipped (e.g. the static volcano tab never showed).
#' Paths that already exist are kept; otherwise each is tried against the
#' parent directories (up to 6 levels) and replaced by the first hit.
#'
#' @param files Character vector of paths.
#' @return Character vector, same length; unresolved paths returned unchanged.
rpt_resolve_paths <- function(files) {
  if (length(files) == 0) return(files)
  files <- as.character(files)
  roots <- character(0)
  d <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 1:6) { roots <- c(roots, d); d <- dirname(d) }
  vapply(files, function(f) {
    if (is.na(f) || file.exists(f)) return(f)
    for (r in roots) {
      cand <- file.path(r, sub("^[.]/", "", f))
      if (file.exists(cand)) return(cand)
    }
    f
  }, character(1), USE.NAMES = FALSE)
}

# ==== Tables / figures ========================================================
# Verbatim from report_metabolomics.Rmd (identical in report_lipidomics.Rmd).

#' Downloadable DT table with CSV/Excel export (proteomics style)
make_dt <- function(df, caption = NULL, pageLength = 15) {
  if (is.null(df) || nrow(df) == 0) return(invisible(NULL))
  safe_caption <- gsub("[^a-zA-Z0-9]", "_", caption %||% "data")
  tbl <- DT::datatable(
    df,
    caption  = caption,
    extensions = "Buttons",
    options = list(
      scrollX    = TRUE,
      pageLength = pageLength,
      dom        = "Bfrtip",
      buttons    = list(
        list(extend = "csv",   filename = safe_caption),
        list(extend = "excel", filename = safe_caption)
      )
    ),
    rownames = FALSE,
    class    = "compact stripe hover"
  )
  # Format numeric columns: scientific notation for p-values, 2 decimals for the rest
  num_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  pval_pattern <- "^(p[._]?val|p[._]?adj|padj|adj[._]?p|fdr|q[._]?val|BH|bonferroni|p\\.value|adj\\.P\\.Val|PValue|FDR)"
  pval_cols <- grep(pval_pattern, num_cols, ignore.case = TRUE, value = TRUE)
  other_cols <- setdiff(num_cols, pval_cols)
  if (length(other_cols) > 0) {
    tbl <- DT::formatRound(tbl, columns = other_cols, digits = 2)
  }
  if (length(pval_cols) > 0) {
    pval_idx <- which(names(df) %in% pval_cols) - 1L
    sci_render <- DT::JS(
      "function(data, type, row) {",
      "  if (type === 'display' && data !== null && data !== '') {",
      "    return parseFloat(data).toExponential(2);",
      "  }",
      "  return data;",
      "}"
    )
    col_defs <- lapply(pval_idx, function(i) list(targets = i, render = sci_render))
    tbl$x$options$columnDefs <- c(tbl$x$options$columnDefs, col_defs)
  }
  htmltools::tagList(tbl)
}

#' Paper-style figure legend below plots (matching proteomics)
figure_legend <- function(text) {
  cat(sprintf("<p class='figure-legend' style='text-align: center; font-size: 0.9em; color: #555; margin: 4px auto 12px auto; max-width: 88%%; line-height: 1.45; font-style: italic;'>%s</p>\n", text))
}

#' Safely print a ggplot or return invisible(NULL)
safe_print_plot <- function(p) {
  if (inherits(p, "gg") || inherits(p, "ggplot")) {
    print(rpt_recolor(p))
  } else {
    invisible(NULL)
  }
}

#' Interactive (plotly) figures: the camera button in the toolbar saves SVG
#' instead of PNG (2026-11-14).
rpt_plotly_svg <- function(p, filename = "figure") {
  if (!inherits(p, "plotly")) return(p)
  plotly::config(p, toImageButtonOptions = list(format = "svg",
                 filename = gsub("[^A-Za-z0-9_.-]+", "_", filename)))
}

#' "Download SVG" link for a figure embedded from a PNG file (markdown ![]()
#' or raw <img>), which bypasses knitr's plot hook. Uses svg_download_link()
#' (R/core/00_figure_export.R): the PNG's same-name .svg is copied to the
#' report's Figures_SVG folder. No-op when no SVG exists. (2026-11-14)
rpt_svg_link <- function(png_file, prefix = NULL) {
  if (length(png_file) >= 1 && exists("svg_download_link", mode = "function"))
    cat(svg_download_link(png_file[1], prefix = prefix))
  invisible(NULL)
}

#' Embed a PNG from a file path vector by basename pattern
embed_png <- function(files, pattern, fig_width = "100%") {
  if (is.null(files) || length(files) == 0) return(invisible(NULL))
  hits <- files[grepl(pattern, basename(files), ignore.case = TRUE)]
  hits <- rpt_resolve_paths(hits)
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0) return(invisible(NULL))
  knitr::include_graphics(hits[1])
}

#' Executive-summary metric card. `id`, when set, wraps the value in a
#' <span id=...> so the interactive cutoff panel can live-update it.
metric_card <- function(value, label, color = "#2c3e50", id = NULL) {
  value_html <- if (!is.null(id)) {
    sprintf('<span id="%s">%s</span>', id, as.character(value))
  } else {
    as.character(value)
  }
  cat(sprintf(
    "<div style='flex: 1; min-width: 120px; background: white; border-radius: 6px; padding: 12px 16px; text-align: center; box-shadow: 0 1px 3px rgba(0,0,0,0.08);'><div style='font-size: 1.8em; font-weight: bold; color: %s;'>%s</div><div style='font-size: 0.85em; color: #666;'>%s</div></div>\n",
    color, value_html, label
  ))
}


# ==== AI commentary ===========================================================

#' Collapsible AI-commentary block for a figure_id
#'
#' Reads `commentary` / `has_commentary` from the calling report environment.
#' Union of the metabolomics and lipidomics versions: shows observations,
#' statistical note, issues/checks, next steps and the backend attribution.
render_commentary <- function(figure_id) {
    has_c <- get0("has_commentary", envir = parent.frame(), inherits = TRUE, ifnotfound = FALSE)
    cm    <- get0("commentary",     envir = parent.frame(), inherits = TRUE, ifnotfound = NULL)
    if (!isTRUE(has_c) || is.null(cm)) return(invisible(NULL))
    c <- cm[[figure_id]]
    if (is.null(c)) return(invisible(NULL))
    esc <- htmltools::htmlEscape

    cat("<details class='commentary-details' style='margin: 4px 0 18px 0;'>\n")
    cat("<summary style='cursor: pointer; color: #4a90d9; font-weight: 500; font-size: 0.93em; padding: 3px 0;'>Show AI Interpretation</summary>\n")

    html <- "<div class='commentary-block' style='background: #f8f9fa; border-left: 4px solid #4a90d9; padding: 12px 16px; margin: 6px 0 4px 0; border-radius: 0 4px 4px 0; font-size: 0.92em;'>\n"
    html <- paste0(html, "<p style='margin: 0 0 8px 0;'><strong>What this shows:</strong> ",
                   esc(c$what_is_this %||% ""), "</p>\n")

    bio_interp <- c$biological_interpretation %||% ""
    if (nzchar(bio_interp)) {
        html <- paste0(html, "<p style='margin: 4px 0 8px 0;'><strong>Interpretation:</strong> ",
                       esc(bio_interp), "</p>\n")
    }

    ul <- function(title, items, bottom = "8px") {
        out <- paste0("<p style='margin: 4px 0 4px 0;'><strong>", title,
                      "</strong></p>\n<ul style='margin: 2px 0 ", bottom, " 0; padding-left: 20px;'>\n")
        for (it in items) out <- paste0(out, "<li>", esc(it), "</li>\n")
        paste0(out, "</ul>\n")
    }

    # key_observations (lipidomics/metabolomics) or observations (rnaseq)
    obs <- c$key_observations %||% c$observations
    if (!is.null(obs) && length(obs) > 0) html <- paste0(html, ul("Key observations:", obs))

    stat_note <- c$statistical_note %||% c$statistical_assessment %||% ""
    if (nzchar(stat_note)) {
        html <- paste0(html, "<p style='margin: 4px 0 8px 0;'><strong>Statistical note:</strong> ",
                       esc(stat_note), "</p>\n")
    }

    issues <- c$issues_checks
    if (!is.null(issues) && length(issues) > 0) html <- paste0(html, ul("Checks:", issues))

    checks <- c$checks
    if (!is.null(checks) && is.list(checks) && length(checks) > 0 && !is.null(names(checks))) {
        check_parts <- vapply(names(checks), function(k) {
            paste0(if (isTRUE(checks[[k]])) "&#9989;" else "&#10060;", " ", gsub("_", " ", k))
        }, character(1))
        html <- paste0(html, "<p style='margin: 4px 0 4px 0; color: #888; font-size: 0.88em;'>Checks: ",
                       paste(check_parts, collapse = " &nbsp; "), "</p>\n")
    }

    steps <- c$next_steps
    if (!is.null(steps) && length(steps) > 0) html <- paste0(html, ul("Next steps:", steps, "4px"))

    backend <- c$backend %||% "unknown"
    confidence <- c$confidence %||% ""
    backend_label <- if (grepl("claude", backend, ignore.case = TRUE)) {
        "Claude (Anthropic) + K-Dense AI scientific-skills"
    } else if (grepl("openai", backend, ignore.case = TRUE)) {
        "OpenAI + K-Dense AI scientific-skills"
    } else if (backend == "data_driven") {
        "data-driven + K-Dense AI scientific-skills"
    } else {
        paste0(backend, " + K-Dense AI scientific-skills")
    }
    if (nzchar(confidence) && confidence != "none") {
        backend_label <- paste0(backend_label, " | confidence: ", confidence)
    }
    html <- paste0(html, "<p style='margin: 4px 0 0 0; color: #888; font-size: 0.85em;'><em>Generated by: ",
                   esc(backend_label), "</em></p>\n")

    html <- paste0(html, "</div>\n")
    cat(html)
    cat("</details>\n")
}


# ==== Differential expression section ========================================

#' Render the per-contrast DE sub-sections (Volcano, MA, P-value distribution,
#' DE Results) of a report.
#'
#' Moved verbatim from report_metabolomics.Rmd (chunk `de-sections`, the base
#' version) and parameterised so the lipidomics report renders the same
#' section. With >1 contrast every sub-section is nested under a per-contrast
#' tab; with a single contrast headings stay at their original depth.
#' (Body kept at its original indentation: the HTML/JS templates must not be
#' indented or pandoc may read them as code blocks.)
#'
#' Up/Down colouring uses the RAW p-value (matching the cutoff panel default,
#' `default_ptype = "pval"`); the lipidomics copy used adj.P.Val until
#' 2026-09-25.
#'
#' @param de           DE result list (summary_df, files).
#' @param contrasts    Contrasts as written in config ("A - B").
#' @param pre          Pre object (expr_log / expr_work for the full table).
#' @param resolve_name function(feature_id) -> display name.
#' @param p_cut,lfc_cut Significance / |log2FC| thresholds.
#' @param show         list(volcano, ma, pval_hist, tables) toggles.
#' @param noun         Feature noun used in labels, hover text and JS
#'                     ("Metabolite" / "Lipid").
render_de_sections <- function(de, contrasts, pre, resolve_name, p_cut, lfc_cut,
                               show = list(volcano = TRUE, ma = FALSE,
                                           pval_hist = FALSE, tables = TRUE),
                               noun = "Metabolite") {
  .nn <- function(x) gsub("metabolite", tolower(noun),
                          gsub("Metabolite", noun, x, fixed = TRUE), fixed = TRUE)
  de$files <- rpt_resolve_paths(de$files)
# When there is more than one contrast, every DE sub-section (Volcano, MA,
# P-value Distribution, DE Results) gets its own per-contrast tab, nested one
# level deeper - mirrors the contrast-tab pattern already used by the
# Mummichog section further down this report. With a single contrast, headings
# stay at their original depth (identical to pre-existing behavior).
n_ctr_de    <- if (!is.null(contrasts)) length(contrasts) else 0
wrap_ctr_de <- n_ctr_de > 1
hd <- function(base_depth) strrep("#", base_depth + if (wrap_ctr_de) 1L else 0L)

if (!is.null(contrasts)) {
  for (ctr in contrasts) {
    ctr_label <- rpt_contrast_label(de$summary_df, ctr)

    ctr_tbl <- tryCatch(
      rpt_contrast_table(de$summary_df, ctr_label),
      error = function(e) NULL
    )
    if (is.null(ctr_tbl)) next

    # Add Name column
    ctr_tbl$Name <- vapply(ctr_tbl$feature_id, resolve_name, character(1), USE.NAMES = FALSE)

    # Direction column for coloring (uses raw P.Value)
    ctr_tbl$Direction <- ifelse(
      !is.na(ctr_tbl$P.Value) & ctr_tbl$P.Value <= p_cut &
        !is.na(ctr_tbl$logFC) & abs(ctr_tbl$logFC) >= lfc_cut,
      ifelse(ctr_tbl$logFC > 0, "Up", "Down"), "NS"
    )
    ctr_tbl$Direction <- factor(ctr_tbl$Direction, levels = c("NS", "Down", "Up"))
    ctr_tbl$neglog10_pval <- pmin(-log10(pmax(
      ifelse(is.na(ctr_tbl$P.Value), 1, ctr_tbl$P.Value), 1e-300
    )), 50)

    if (wrap_ctr_de) cat(sprintf("\n## %s {.tabset}\n\n", ctr))

    # ================================================================
    # VOLCANO
    # ================================================================
    if (show$volcano) {
    cat(sprintf("%s Volcano%s {.tabset}\n\n", hd(2), if (wrap_ctr_de) "" else paste0(": ", ctr)))

    # -- Static Volcano (sub-tabbed by p-value type) --
    # Default sub-tab matches the cutoff-panel default (`default_ptype = "pval"`)
    default_ptype <- "pval"
    vol_padj_png <- de$files[grepl(paste0("volcano_", ctr_label, "_padj\\.png$"),
                                       basename(de$files))]
    vol_pval_png <- de$files[grepl(paste0("volcano_", ctr_label, "_pval\\.png$"),
                                       basename(de$files))]
    vol_padj_png <- vol_padj_png[file.exists(vol_padj_png)]
    vol_pval_png <- vol_pval_png[file.exists(vol_pval_png)]

    if (length(vol_padj_png) > 0 || length(vol_pval_png) > 0) {
      cat(sprintf("%s Static {.tabset}\n\n", hd(3)))
      order_ptypes <- if (default_ptype == "padj") c("padj", "pval") else c("pval", "padj")
      for (pt in order_ptypes) {
        png_path <- if (pt == "padj") vol_padj_png else vol_pval_png
        tab_label <- if (pt == "padj") "Adjusted P-value" else "Raw P-value"
        if (length(png_path) > 0) {
          cat(sprintf("%s %s\n\n", hd(4), tab_label))
          cat(sprintf("\n![Volcano: %s -- %s](%s){width=100%%}\n\n",
                      ctr, tab_label, png_path[1]))
          rpt_svg_link(png_path[1])
          figure_legend(paste0(
            "Volcano plot for contrast ", ctr,
            " (y-axis: -log10 ",
            if (pt == "padj") "adjusted P-value" else "raw P-value", "). ",
            .nn("Each point is a metabolite; coloured points exceed both fold-change and significance thresholds.")
          ))
        }
      }
      render_commentary(paste0("volcano_", ctr_label))
      cat("\n\n")
    } else {
      # Backwards-compat: legacy single volcano file
      vol_png <- de$files[grepl(paste0("volcano_", ctr_label, "\\.png$"),
                                    basename(de$files))]
      vol_png <- vol_png[file.exists(vol_png)]
      if (length(vol_png) > 0) {
        cat(sprintf("%s Static\n\n", hd(3)))
        cat(sprintf("\n![Volcano: %s](%s){width=100%%}\n\n", ctr, vol_png[1]))
        rpt_svg_link(vol_png[1])
        figure_legend(paste0("Volcano plot for contrast ", ctr, .nn(". Each point is a metabolite; x-axis shows log2(fold change) and y-axis shows -log10(p-value). Colored points exceed both fold-change and significance thresholds.")))
        render_commentary(paste0("volcano_", ctr_label))
        cat("\n\n")
      }
    }

    # -- Interactive Volcano --
    if (requireNamespace("plotly", quietly = TRUE)) {
      cat(sprintf("%s Interactive\n\n", hd(3)))

      # Unique ID for this contrast's JS namespace
      vol_cid <- gsub("[^a-zA-Z0-9]", "", ctr_label)
      if (exists("cutoff_ptype_toggle_html")) cat(cutoff_ptype_toggle_html(paste0("vol_", vol_cid)))

      vol_p <- ggplot2::ggplot(
        ctr_tbl,
        ggplot2::aes(x = logFC, y = neglog10_pval, color = Direction,
                     text = paste0(.nn("Metabolite: "), Name,
                                   "<br>log2(FC): ", round(logFC, 3),
                                   "<br>P.Value: ", signif(P.Value, 3),
                                   "<br>adj.P.Val: ", signif(adj.P.Val, 3)))
      ) +
        ggplot2::geom_point(alpha = 0.6, size = 1.5) +
        ggplot2::scale_color_manual(values = c("NS" = "grey70", "Down" = "blue", "Up" = "red")) +
        ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", alpha = 0.5) +
        ggplot2::geom_hline(yintercept = -log10(p_cut), linetype = "dashed", alpha = 0.5) +
        ggplot2::labs(x = "log2(FC)", y = "-log10(P.Value)") +
        ggplot2::theme_minimal()

      vol_plotly <- rpt_plotly_svg(plotly::ggplotly(vol_p, tooltip = "text"), paste0("volcano_", ctr_label))

      # Emit search box + highlight JS (matching RNA/prot pattern)
      cat(.nn(sprintf('
<div style="margin-bottom: 15px; position: relative;">
<label for="volcano_genes_%s"><strong>Highlight metabolites:</strong></label>
<div style="display: inline-block; position: relative; margin-left: 10px;">
<input type="text" id="volcano_genes_%s" placeholder="Start typing a metabolite name..."
  autocomplete="off"
  style="padding: 8px; border-radius: 4px; border: 1px solid #ccc; width: 350px;"
  oninput="volcanoAutocomplete_%s(this)" onkeydown="volcanoAutoKey_%s(event)">
<div id="volcano_ac_%s" style="position: absolute; top: 100%%; left: 0; width: 350px; max-height: 200px; overflow-y: auto; background: white; border: 1px solid #ccc; border-top: none; border-radius: 0 0 4px 4px; z-index: 1000; display: none; box-shadow: 0 4px 6px rgba(0,0,0,0.1);"></div>
</div>
<button onclick="highlightVolcanoGenes_%s()" style="padding: 8px 15px; margin-left: 5px; background: #007bff; color: white; border: none; border-radius: 4px; cursor: pointer;">Highlight</button>
<button onclick="clearVolcanoHighlight_%s()" style="padding: 8px 15px; margin-left: 5px; background: #6c757d; color: white; border: none; border-radius: 4px; cursor: pointer;">Clear</button>
<div id="volcano_tags_%s" style="margin-top: 5px; display: flex; flex-wrap: wrap; gap: 4px;"></div>
</div>
', vol_cid, vol_cid, vol_cid, vol_cid, vol_cid, vol_cid, vol_cid, vol_cid)))

      cat(.nn(sprintf('<div id="volcano_plot_%s">\n', vol_cid)))
      print(htmltools::tagList(vol_plotly))
      cat('</div>\n')

      # Register volcano plot for cutoff panel
      if (exists("cutoff_register_plot")) {
        vol_reg_df <- data.frame(
          name = as.character(ctr_tbl$Name),
          logFC = ctr_tbl$logFC,
          pval = ctr_tbl$P.Value,
          adjPval = ctr_tbl$adj.P.Val,
          stringsAsFactors = FALSE
        )
        # NOTE: no pipeline pass flag here. The pipeline flag is FDR-based, so ANDing it
        # with the panel thresholds made the Raw / Adjusted P-value switch (and any
        # looser cutoff) unable to change which features are significant. The panel now
        # classifies from the p-values itself; at the default thresholds with the
        # adjusted p-value it gives exactly the pipeline counts.
        # The plotly widget is inside the wrapper div; JS uses querySelector fallback
        cat(cutoff_register_plot(
          paste0("volcano_plot_", vol_cid),
          vol_reg_df, "volcano", .nn("Metabolite"), ctr
        ))
      }

      # JS for autocomplete + highlight
      cat(.nn(sprintf('<script>
(function() {
  var cid = "%s";
  var selectedGenes = [];
  var acIndex = -1;
  function getMetaboliteNames() {
    var plotDiv = document.getElementById("volcano_plot_" + cid);
    if (!plotDiv) plotDiv = document.querySelector("#volcano_plot_" + cid + " .plotly");
    var el = plotDiv ? plotDiv.querySelector(".js-plotly-plot") || plotDiv : null;
    if (!el || !el.data) return [];
    var names = [];
    for (var t = 0; t < el.data.length; t++) {
      var d = el.data[t];
      if (!d.text) continue;
      for (var i = 0; i < d.text.length; i++) {
        var txt = typeof d.text[i] === "string" ? d.text[i] : "";
        var m = txt.match(/Metabolite:\\s*(.+?)(?:<br>|$)/);
        if (m && m[1] && names.indexOf(m[1]) === -1) names.push(m[1]);
      }
    }
    return names.sort();
  }
  function renderTags() {
    var c = document.getElementById("volcano_tags_" + cid);
    c.innerHTML = "";
    selectedGenes.forEach(function(g) {
      var tag = document.createElement("span");
      tag.style.cssText = "display:inline-flex;align-items:center;background:#007bff;color:white;padding:2px 8px;border-radius:12px;font-size:12px;gap:4px;";
      var txt = document.createTextNode(g + " ");
      tag.appendChild(txt);
      var btn = document.createElement("span");
      btn.textContent = String.fromCharCode(215);
      btn.style.cssText = "cursor:pointer;font-weight:bold;";
      btn.addEventListener("click", (function(gene){return function(){window["removeVolcanoGene_"+cid](gene);};})(g));
      tag.appendChild(btn);
      c.appendChild(tag);
    });
  }
  function applyHighlight() {
    var plotDiv = document.getElementById("volcano_plot_" + cid);
    var el = plotDiv ? plotDiv.querySelector(".js-plotly-plot") || plotDiv : null;
    if (!el || !el.data) return;
    if (selectedGenes.length === 0) { Plotly.relayout(el, {annotations:[]}); return; }
    var gl = selectedGenes.map(function(g){return g.toLowerCase();});
    var ann = [];
    for (var t = 0; t < el.data.length; t++) {
      var d = el.data[t];
      if (!d.text) continue;
      for (var i = 0; i < d.text.length; i++) {
        var txt = typeof d.text[i] === "string" ? d.text[i] : "";
        var m2 = txt.match(/Metabolite:\\s*(.+?)(?:<br>|$)/);
        if (m2 && gl.indexOf(m2[1].toLowerCase()) !== -1) {
          ann.push({x:d.x[i],y:d.y[i],text:m2[1],showarrow:true,arrowhead:2,ax:20,ay:-30,
            font:{size:11,color:"black"},bgcolor:"rgba(255,255,255,0.9)",bordercolor:"black",borderwidth:1});
        }
      }
    }
    Plotly.relayout(el, {annotations:ann});
  }
  window["volcanoAutocomplete_" + cid] = function(el) {
    var ac = document.getElementById("volcano_ac_" + cid);
    var val = el.value.trim().toLowerCase(); ac.innerHTML = ""; acIndex = -1;
    if (val.length < 1) {ac.style.display="none"; return;}
    var all = getMetaboliteNames();
    var matches = all.filter(function(g){return g.toLowerCase().indexOf(val)!==-1 && selectedGenes.indexOf(g)===-1;}).slice(0,15);
    if (matches.length===0){ac.style.display="none"; return;}
    matches.forEach(function(g){
      var item=document.createElement("div"); item.textContent=g;
      item.style.cssText="padding:6px 10px;cursor:pointer;font-size:13px;";
      item.onmouseenter=function(){this.style.background="#e9ecef";};
      item.onmouseleave=function(){this.style.background="white";};
      item.onclick=function(){selectedGenes.push(g);el.value="";ac.style.display="none";renderTags();applyHighlight();};
      ac.appendChild(item);
    });
    ac.style.display="block";
  };
  window["volcanoAutoKey_" + cid] = function(e) {
    var ac = document.getElementById("volcano_ac_" + cid);
    var items = ac.children;
    if (e.key==="ArrowDown"){acIndex=Math.min(acIndex+1,items.length-1);for(var i=0;i<items.length;i++)items[i].style.background=i===acIndex?"#e9ecef":"white";}
    else if(e.key==="ArrowUp"){acIndex=Math.max(acIndex-1,0);for(var i=0;i<items.length;i++)items[i].style.background=i===acIndex?"#e9ecef":"white";}
    else if(e.key==="Enter"&&acIndex>=0&&items[acIndex]){items[acIndex].click();e.preventDefault();}
  };
  window["highlightVolcanoGenes_" + cid] = function() {
    var el = document.getElementById("volcano_genes_" + cid);
    var val = el.value.trim();
    if (val && selectedGenes.indexOf(val)===-1) { selectedGenes.push(val); el.value=""; renderTags(); applyHighlight(); }
  };
  window["clearVolcanoHighlight_" + cid] = function() { selectedGenes=[]; renderTags(); applyHighlight(); };
  window["removeVolcanoGene_" + cid] = function(g) { selectedGenes=selectedGenes.filter(function(x){return x!==g;}); renderTags(); applyHighlight(); };
})();
</script>\n', vol_cid)))

      figure_legend(paste0("Interactive volcano plot for ", ctr, .nn(". Type metabolite names in the search box to annotate them on the plot. Hover over points for details.")))
      cat("\n\n")
    }

    } # end show$volcano

    # ================================================================
    # MA PLOT  (default-off after Apr 2026 reviewer feedback; toggle via
    #           report_sections$de$ma: true to restore)
    # ================================================================
    if (show$ma) {
    ma_png <- de$files[grepl(paste0("MA_", ctr_label, "\\.png$"), basename(de$files))]
    ma_png <- ma_png[file.exists(ma_png)]
    if (length(ma_png) > 0) {
      cat(sprintf("%s MA Plot%s {.tabset}\n\n", hd(2), if (wrap_ctr_de) "" else paste0(": ", ctr)))

      cat(sprintf("%s Static\n\n", hd(3)))
      cat(sprintf("\n![MA Plot: %s](%s){width=100%%}\n\n", ctr, ma_png[1]))
      rpt_svg_link(ma_png[1])
      figure_legend(paste0("MA plot for contrast ", ctr, ". The x-axis shows average expression and the y-axis shows log2 fold change. Significant features are highlighted."))
      cat("\n\n")

      # Interactive MA
      if (requireNamespace("plotly", quietly = TRUE)) {
        cat(sprintf("%s Interactive\n\n", hd(3)))

        ma_cid <- paste0("ma_", gsub("[^a-zA-Z0-9]", "", ctr_label))
        if (exists("cutoff_ptype_toggle_html")) cat(cutoff_ptype_toggle_html(ma_cid))

        ma_p <- ggplot2::ggplot(
          ctr_tbl,
          ggplot2::aes(x = AveExpr, y = logFC, color = Direction,
                       text = paste0(.nn("Metabolite: "), Name,
                                     "<br>log2(FC): ", round(logFC, 3),
                                     "<br>AveExpr: ", round(AveExpr, 3),
                                     "<br>P.Value: ", signif(P.Value, 3),
                                     "<br>adj.P.Val: ", signif(adj.P.Val, 3)))
        ) +
          ggplot2::geom_point(alpha = 0.6, size = 1.5) +
          ggplot2::scale_color_manual(values = c("NS" = "grey70", "Down" = "blue", "Up" = "red")) +
          ggplot2::geom_hline(yintercept = c(-lfc_cut, 0, lfc_cut),
                              linetype = c("dashed", "solid", "dashed"),
                              alpha = c(0.5, 0.3, 0.5)) +
          ggplot2::labs(x = "Average Expression", y = "log2(FC)") +
          ggplot2::theme_minimal()

        ma_plotly <- rpt_plotly_svg(plotly::ggplotly(ma_p, tooltip = "text"), paste0("MA_", ctr_label))

        cat(.nn(sprintf('
<div style="margin-bottom: 15px; position: relative;">
<label for="ma_genes_%s"><strong>Highlight metabolites:</strong></label>
<div style="display: inline-block; position: relative; margin-left: 10px;">
<input type="text" id="ma_genes_%s" placeholder="Start typing a metabolite name..."
  autocomplete="off"
  style="padding: 8px; border-radius: 4px; border: 1px solid #ccc; width: 350px;"
  oninput="maAutocomplete_%s(this)" onkeydown="maAutoKey_%s(event)">
<div id="ma_ac_%s" style="position: absolute; top: 100%%; left: 0; width: 350px; max-height: 200px; overflow-y: auto; background: white; border: 1px solid #ccc; border-top: none; border-radius: 0 0 4px 4px; z-index: 1000; display: none; box-shadow: 0 4px 6px rgba(0,0,0,0.1);"></div>
</div>
<button onclick="highlightMAGenes_%s()" style="padding: 8px 15px; margin-left: 5px; background: #007bff; color: white; border: none; border-radius: 4px; cursor: pointer;">Highlight</button>
<button onclick="clearMAHighlight_%s()" style="padding: 8px 15px; margin-left: 5px; background: #6c757d; color: white; border: none; border-radius: 4px; cursor: pointer;">Clear</button>
<div id="ma_tags_%s" style="margin-top: 5px; display: flex; flex-wrap: wrap; gap: 4px;"></div>
</div>
', ma_cid, ma_cid, ma_cid, ma_cid, ma_cid, ma_cid, ma_cid, ma_cid)))

        cat(.nn(sprintf('<div id="ma_plot_%s">\n', ma_cid)))
        print(htmltools::tagList(ma_plotly))
        cat('</div>\n')

        # Register MA plot for cutoff panel
        if (exists("cutoff_register_plot")) {
          ma_reg_df <- data.frame(
            name = as.character(ctr_tbl$Name),
            logFC = ctr_tbl$logFC,
            pval = ctr_tbl$P.Value,
            avgExpr = ctr_tbl$AveExpr,
            adjPval = ctr_tbl$adj.P.Val,
            stringsAsFactors = FALSE
          )
          # no FDR pass flag (see the volcano registration above)
          cat(cutoff_register_plot(
            paste0("ma_plot_", ma_cid),
            ma_reg_df, "ma", .nn("Metabolite"), ctr
          ))
        }

        cat(.nn(sprintf('<script>
(function() {
  var cid = "%s"; var selectedGenes = []; var acIndex = -1;
  function getNames() {
    var plotDiv = document.getElementById("ma_plot_" + cid);
    var el = plotDiv ? plotDiv.querySelector(".js-plotly-plot") || plotDiv : null;
    if (!el || !el.data) return [];
    var names = [];
    for (var t = 0; t < el.data.length; t++) {
      var d = el.data[t]; if (!d.text) continue;
      for (var i = 0; i < d.text.length; i++) {
        var m = (typeof d.text[i]==="string"?d.text[i]:"").match(/Metabolite:\\s*(.+?)(?:<br>|$)/);
        if (m && m[1] && names.indexOf(m[1])===-1) names.push(m[1]);
      }
    } return names.sort();
  }
  function renderTags() {
    var c = document.getElementById("ma_tags_" + cid); c.innerHTML = "";
    selectedGenes.forEach(function(g) {
      var tag = document.createElement("span");
      tag.style.cssText = "display:inline-flex;align-items:center;background:#007bff;color:white;padding:2px 8px;border-radius:12px;font-size:12px;gap:4px;";
      var txt = document.createTextNode(g + " ");
      tag.appendChild(txt);
      var btn = document.createElement("span");
      btn.textContent = String.fromCharCode(215);
      btn.style.cssText = "cursor:pointer;font-weight:bold;";
      btn.addEventListener("click",(function(gene){return function(){window["removeMAGene_"+cid](gene);};})(g));
      tag.appendChild(btn);
      c.appendChild(tag);
    });
  }
  function applyHighlight() {
    var plotDiv = document.getElementById("ma_plot_" + cid);
    var el = plotDiv ? plotDiv.querySelector(".js-plotly-plot") || plotDiv : null;
    if (!el || !el.data) return;
    if (selectedGenes.length===0){Plotly.relayout(el,{annotations:[]});return;}
    var gl = selectedGenes.map(function(g){return g.toLowerCase();});
    var ann = [];
    for (var t=0;t<el.data.length;t++){var d=el.data[t];if(!d.text)continue;
      for(var i=0;i<d.text.length;i++){var m2=(typeof d.text[i]==="string"?d.text[i]:"").match(/Metabolite:\\s*(.+?)(?:<br>|$)/);
        if(m2&&gl.indexOf(m2[1].toLowerCase())!==-1){ann.push({x:d.x[i],y:d.y[i],text:m2[1],showarrow:true,arrowhead:2,ax:20,ay:-30,font:{size:11,color:"black"},bgcolor:"rgba(255,255,255,0.9)",bordercolor:"black",borderwidth:1});}
    }} Plotly.relayout(el,{annotations:ann});
  }
  window["maAutocomplete_"+cid]=function(el){var ac=document.getElementById("ma_ac_"+cid);var val=el.value.trim().toLowerCase();ac.innerHTML="";acIndex=-1;if(val.length<1){ac.style.display="none";return;}var all=getNames();var matches=all.filter(function(g){return g.toLowerCase().indexOf(val)!==-1&&selectedGenes.indexOf(g)===-1;}).slice(0,15);if(matches.length===0){ac.style.display="none";return;}matches.forEach(function(g){var item=document.createElement("div");item.textContent=g;item.style.cssText="padding:6px 10px;cursor:pointer;font-size:13px;";item.onmouseenter=function(){this.style.background="#e9ecef";};item.onmouseleave=function(){this.style.background="white";};item.onclick=function(){selectedGenes.push(g);el.value="";ac.style.display="none";renderTags();applyHighlight();};ac.appendChild(item);});ac.style.display="block";};
  window["maAutoKey_"+cid]=function(e){var ac=document.getElementById("ma_ac_"+cid);var items=ac.children;if(e.key==="ArrowDown"){acIndex=Math.min(acIndex+1,items.length-1);for(var i=0;i<items.length;i++)items[i].style.background=i===acIndex?"#e9ecef":"white";}else if(e.key==="ArrowUp"){acIndex=Math.max(acIndex-1,0);for(var i=0;i<items.length;i++)items[i].style.background=i===acIndex?"#e9ecef":"white";}else if(e.key==="Enter"&&acIndex>=0&&items[acIndex]){items[acIndex].click();e.preventDefault();}};
  window["highlightMAGenes_"+cid]=function(){var el=document.getElementById("ma_genes_"+cid);var val=el.value.trim();if(val&&selectedGenes.indexOf(val)===-1){selectedGenes.push(val);el.value="";renderTags();applyHighlight();}};
  window["clearMAHighlight_"+cid]=function(){selectedGenes=[];renderTags();applyHighlight();};
  window["removeMAGene_"+cid]=function(g){selectedGenes=selectedGenes.filter(function(x){return x!==g;});renderTags();applyHighlight();};
})();
</script>\n', ma_cid)))
        figure_legend(paste0("Interactive MA plot for ", ctr, .nn(". Search and highlight specific metabolites.")))
        cat("\n\n")
      }
    }

    } # end show$ma

    # ================================================================
    # P-VALUE DISTRIBUTION  (default-off after Apr 2026 reviewer feedback;
    #                        toggle via report_sections$de$pval_hist: true)
    # ================================================================
    if (show$pval_hist) {
    phist_png <- de$files[grepl(paste0("pvalue_hist_", ctr_label, "\\.png$"), basename(de$files))]
    phist_png <- phist_png[file.exists(phist_png)]
    if (length(phist_png) > 0) {
      cat(sprintf("%s P-value Distribution%s\n\n", hd(2), if (wrap_ctr_de) "" else paste0(": ", ctr)))
      cat(sprintf("\n![P-value Distribution: %s](%s){width=85%%}\n\n", ctr, phist_png[1]))
      rpt_svg_link(phist_png[1])
      figure_legend(paste0("Distribution of raw p-values for contrast ", ctr, ". A uniform distribution suggests no differential signal; enrichment near zero indicates true positives."))
      cat("\n\n")
    }

    } # end show$pval_hist

    # ================================================================
    # DE RESULTS TABLE (statistics + normalized intensity)
    # ================================================================
    if (show$tables) {
    cat(sprintf("%s DE Results%s {.tabset}\n\n", hd(2), if (wrap_ctr_de) "" else paste0(": ", ctr)))

    # Top 50 table
    top_tbl <- ctr_tbl[order(ctr_tbl$P.Value), ]
    top_tbl <- head(top_tbl, 50)
    top_display <- top_tbl[, c("feature_id", "Name", "logFC", "AveExpr", "P.Value", "adj.P.Val", "Direction")]
    cat(sprintf(.nn("%s Top 50 DE Metabolites\n\n"), hd(3)))
    top_dt <- make_dt(top_display, caption = paste0(.nn("Top 50 DE metabolites: "), ctr))
    cat(knitr::knit_print(top_dt))
    cat("\n\n")

    # Full table with normalized intensities
    cat(sprintf("%s Full Results + Expression\n\n", hd(3)))
    cat("<p style='font-size: 0.9em; color: #555; margin-bottom: 8px;'><em>",
        "Full DE results merged with normalized expression values. ",
        .nn("Use the search box to find specific metabolites and the buttons to export.</em></p>\n"))

    full_tbl <- ctr_tbl[order(ctr_tbl$P.Value), ,drop=FALSE]
    full_display <- full_tbl[, c("feature_id", "Name", "logFC", "AveExpr", "P.Value", "adj.P.Val", "Direction")]

    # Merge transformed expression (glog10, before scaling) for meaningful values
    de_tbl_expr <- rpt_display_matrix(pre)
    if (!is.null(de_tbl_expr)) {
      expr_df2 <- as.data.frame(de_tbl_expr, check.names = FALSE)
      expr_df2$feature_id <- rownames(de_tbl_expr)
      merged <- merge(full_display, expr_df2, by = "feature_id", all.x = TRUE)
      if (nrow(merged) > 0) full_display <- merged
    }

    full_dt <- DT::datatable(
      full_display,
      caption = paste0("DE Results + Normalized Expression: ", ctr),
      extensions = "Buttons",
      options = list(
        scrollX = TRUE, pageLength = 10, dom = "Bfrtip",
        buttons = list(
          list(extend = "csv", filename = paste0("DE_expression_", ctr_label)),
          list(extend = "excel", filename = paste0("DE_expression_", ctr_label))
        ),
        search = list(regex = TRUE, caseInsensitive = TRUE)
      ),
      rownames = FALSE, filter = "top",
      class = "compact stripe hover"
    ) |> DT::formatSignif(
      columns = which(vapply(full_display, is.numeric, logical(1))), digits = 4
    )
    cat(knitr::knit_print(full_dt))
    cat("\n\n")

    } # end show$tables

  } # end contrast loop
}
  invisible(NULL)
}


# ==== Feature explorer (DE section) ==========================================
# Moved from report_metabolomics.Rmd (chunks `metabolite-explorer-prep` /
# `metabolite-explorer`, the base version) -- adds to lipidomics the
# name-keyed group colours (effects$colors) and identification-level filter.

#' Same as report_metabolomics.Rmd's lipid_filter_by_level(): restrict feature_ids to
#' Schymanski identification levels; no-op without an identification_level
#' column (e.g. lipidomics) or when levels is NULL / "all".
rpt_filter_by_level <- function(row_data, feature_ids, levels) {
  if (is.null(levels) || identical(levels, "all")) return(feature_ids)
  if (is.null(row_data) || !"identification_level" %in% colnames(row_data)) return(feature_ids)
  levels <- as.integer(unlist(levels))
  keep_ids <- row_data$feature_id[row_data$identification_level %in% levels]
  feature_ids[feature_ids %in% keep_ids]
}

#' Build the data behind the interactive feature explorer
#'
#' @param pre          Pre object (expr_log preferred, else expr_work; meta).
#' @param mode_cfg     config$modes$<mode> (effects$samples, effects$colors,
#'                     identification_levels$de_levels).
#' @param cond_col     Group column in pre$meta.
#' @param resolve_name function(feature_id) -> display name.
#' @return list(ready, json, group_col, colors_json)
rpt_explorer_data <- function(pre, mode_cfg, cond_col, resolve_name) {
explorer_ready <- FALSE
explorer_json_str <- "{}"
# Name-keyed color override for the explorer's group boxes (e.g.
# {"ASD":"#E41A1C","Control":"#377EB8"}), sourced from the same
# effects$colors used by PCA/PLS-DA/heatmaps so groups stay a consistent
# color across the report. "{}" when unconfigured - the injected JS then
# falls back to its own default palette by first-appearance order.
group_color_json <- "{}"

# Use expr_log (transform-only, e.g. glog10) for the explorer so that means
# reflect actual intensity levels rather than z-scored zeros.
# Fall back to expr_work if expr_log is not available.
explorer_expr <- rpt_display_matrix(pre)

# Restrict to configured identification levels (e.g. levels 1 & 2 only) -
# same de_levels setting used for the Volcano/DE Results/Heatmap sections.
# No-op when no Level column / no restriction is configured.
if (!is.null(explorer_expr)) {
  explorer_levels <- mode_cfg$identification_levels$de_levels %||% "all"
  explorer_keep_ids <- rpt_filter_by_level(pre$row_data, rownames(explorer_expr), explorer_levels)
  explorer_expr <- explorer_expr[explorer_keep_ids, , drop = FALSE]
}

if (!is.null(explorer_expr) && nrow(explorer_expr) > 0 && !is.null(pre$meta)) {
  # Build display names
  feat_ids <- rownames(explorer_expr)
  feat_display <- vapply(feat_ids, resolve_name, character(1), USE.NAMES = FALSE)

  # Build sample -> group mapping
  sample_col_exp <- mode_cfg$effects$samples %||% "sample_id"
  group_col_exp  <- cond_col
  meta_exp       <- pre$meta

  if (sample_col_exp %in% names(meta_exp) && group_col_exp %in% names(meta_exp)) {
    group_map_exp <- stats::setNames(as.character(meta_exp[[group_col_exp]]),
                                      meta_exp[[sample_col_exp]])
    sample_groups_exp <- as.character(group_map_exp[colnames(explorer_expr)])
    sample_groups_exp[is.na(sample_groups_exp)] <- "Unknown"
  } else {
    sample_groups_exp <- rep("All", ncol(explorer_expr))
  }

  # Build expression matrix as list of numeric vectors
  expr_matrix_list <- lapply(seq_len(nrow(explorer_expr)), function(i) {
    round(as.numeric(explorer_expr[i, ]), 3)
  })

  explorer_data <- list(
    genes   = feat_display,
    samples = colnames(explorer_expr),
    groups  = sample_groups_exp,
    expr    = expr_matrix_list
  )

  explorer_json_str <- jsonlite::toJSON(explorer_data, auto_unbox = FALSE)
  explorer_ready <- TRUE

  explorer_color_override <- unlist(mode_cfg$effects$colors)
  if (!is.null(explorer_color_override)) {
    group_color_json <- jsonlite::toJSON(as.list(explorer_color_override), auto_unbox = TRUE)
  }
}
  list(ready = explorer_ready, json = explorer_json_str,
       group_col = if (exists("group_col_exp", inherits = FALSE)) group_col_exp else cond_col,
       colors_json = group_color_json)
}

#' Emit the interactive explorer (search box + per-group boxplot)
#'
#' @param ex           Result of rpt_explorer_data().
#' @param norm_y_label Y-axis label (normalisation description).
#' @param noun         "Metabolite" / "Lipid" (labels, placeholder, JS text).
render_feature_explorer <- function(ex, norm_y_label, noun = "Metabolite") {
  .nn <- function(x) gsub("metabolite", tolower(noun),
                          gsub("Metabolite", noun, x, fixed = TRUE), fixed = TRUE)
  explorer_ready     <- isTRUE(ex$ready)
  explorer_json_str  <- ex$json
  group_col_exp      <- ex$group_col
  group_color_json   <- ex$colors_json
  norm_y_label_report <- norm_y_label
if (explorer_ready) {
  cat(sprintf(.nn('
<div style="margin: 15px 0 20px 0;">
<div style="display: flex; align-items: center; gap: 10px; flex-wrap: wrap;">
<label for="boxplot_gene_input" style="font-weight: bold; white-space: nowrap;">Search metabolite:</label>
<div style="position: relative; flex: 1; max-width: 400px;">
<input type="text" id="boxplot_gene_input" placeholder="Start typing a metabolite name..."
  autocomplete="off"
  style="padding: 10px 12px; border-radius: 6px; border: 1px solid #ccc; width: 100%%; font-size: 14px; box-sizing: border-box;"
  oninput="boxplotAutocomplete(this)" onkeydown="boxplotAutoKey(event)">
<div id="boxplot_ac" style="position: absolute; top: 100%%; left: 0; width: 100%%; max-height: 220px; overflow-y: auto; background: white; border: 1px solid #ccc; border-top: none; border-radius: 0 0 6px 6px; z-index: 1000; display: none; box-shadow: 0 4px 8px rgba(0,0,0,0.12);"></div>
</div>
<button onclick="addGeneToPlot()" style="padding: 10px 20px; background: #007bff; color: white; border: none; border-radius: 6px; cursor: pointer; font-size: 14px;">Add</button>
<button onclick="clearBoxplot()" style="padding: 10px 20px; background: #6c757d; color: white; border: none; border-radius: 6px; cursor: pointer; font-size: 14px;">Clear All</button>
</div>
<div id="boxplot_gene_tags" style="margin-top: 8px; display: flex; flex-wrap: wrap; gap: 6px;"></div>
<div id="boxplot_gene_info" style="margin-top: 8px; font-size: 0.9em; color: #555;"></div>
</div>
<div id="boxplot_container" style="width: 100%%; min-height: 450px; margin-bottom: 10px;"></div>
<div id="boxplot_export_bar" style="display: none; margin-bottom: 20px; gap: 8px; align-items: center;">
  <span style="font-size: 0.85em; color: #555; margin-right: 4px;">Export:</span>
  <button onclick="exportBoxplot(\'svg\')" style="padding: 5px 14px; background: #28a745; color: white; border: none; border-radius: 4px; cursor: pointer; font-size: 13px;">SVG</button>
  <button onclick="exportBoxplot(\'png\')" style="padding: 5px 14px; background: #17a2b8; color: white; border: none; border-radius: 4px; cursor: pointer; font-size: 13px;">PNG</button>
</div>
')))

  # Inject JS data and rendering logic
  cat(sprintf(.nn('<script>
var geneExprData = %s;
var bpGroupLabel = "%s";
var bpYLabel = "%s";
var bpGroupColors = %s;
var boxplotAcIndex = -1;
var selectedGenes = [];

function boxplotAutocomplete(el) {
  var ac = document.getElementById("boxplot_ac");
  var val = el.value.trim().toLowerCase(); ac.innerHTML = ""; boxplotAcIndex = -1;
  if (val.length < 1) { ac.style.display = "none"; return; }
  var matches = [];
  for (var i = 0; i < geneExprData.genes.length; i++) {
    if (geneExprData.genes[i].toLowerCase().indexOf(val) !== -1) {
      if (selectedGenes.some(function(g){return g.idx===i;})) continue;
      matches.push({name: geneExprData.genes[i], idx: i});
      if (matches.length >= 20) break;
    }
  }
  if (matches.length === 0) { ac.style.display = "none"; return; }
  matches.forEach(function(m) {
    var item = document.createElement("div"); item.textContent = m.name;
    item.style.cssText = "padding: 8px 12px; cursor: pointer; font-size: 13px; border-bottom: 1px solid #f0f0f0;";
    item.onmouseenter = function() { this.style.background = "#e9ecef"; };
    item.onmouseleave = function() { this.style.background = "white"; };
    item.onclick = function() { document.getElementById("boxplot_gene_input").value = ""; ac.style.display = "none"; addGeneByIdx(m.idx, m.name); };
    ac.appendChild(item);
  });
  ac.style.display = "block";
}
function boxplotAutoKey(e) {
  var ac = document.getElementById("boxplot_ac"); var items = ac.children;
  if (e.key==="ArrowDown"){boxplotAcIndex=Math.min(boxplotAcIndex+1,items.length-1);for(var i=0;i<items.length;i++)items[i].style.background=i===boxplotAcIndex?"#e9ecef":"white";}
  else if(e.key==="ArrowUp"){boxplotAcIndex=Math.max(boxplotAcIndex-1,0);for(var i=0;i<items.length;i++)items[i].style.background=i===boxplotAcIndex?"#e9ecef":"white";}
  else if(e.key==="Enter"){if(boxplotAcIndex>=0&&items[boxplotAcIndex])items[boxplotAcIndex].click(); else addGeneToPlot(); e.preventDefault();}
}
function addGeneToPlot() {
  var el = document.getElementById("boxplot_gene_input");
  var val = el.value.trim(); if (!val) return;
  var vl = val.toLowerCase();
  for (var i = 0; i < geneExprData.genes.length; i++) {
    if (geneExprData.genes[i].toLowerCase() === vl) { addGeneByIdx(i, geneExprData.genes[i]); el.value = ""; return; }
  }
  // Partial match
  for (var i = 0; i < geneExprData.genes.length; i++) {
    if (geneExprData.genes[i].toLowerCase().indexOf(vl) !== -1) { addGeneByIdx(i, geneExprData.genes[i]); el.value = ""; return; }
  }
}
function addGeneByIdx(idx, name) {
  if (selectedGenes.some(function(g){return g.idx===idx;})) return;
  selectedGenes.push({name:name, idx:idx}); renderGeneTags(); renderMultiBoxplot();
}
function removeGene(idx) {
  selectedGenes = selectedGenes.filter(function(g){return g.idx!==idx;});
  renderGeneTags(); if (selectedGenes.length>0) renderMultiBoxplot();
  else { document.getElementById("boxplot_container").innerHTML=""; document.getElementById("boxplot_gene_info").innerHTML=""; document.getElementById("boxplot_export_bar").style.display="none"; }
}
function clearBoxplot() {
  selectedGenes = []; renderGeneTags();
  document.getElementById("boxplot_container").innerHTML = "";
  document.getElementById("boxplot_gene_info").innerHTML = "";
  document.getElementById("boxplot_export_bar").style.display = "none";
}
function renderGeneTags() {
  var c = document.getElementById("boxplot_gene_tags"); c.innerHTML = "";
  selectedGenes.forEach(function(g) {
    var tag = document.createElement("span");
    tag.style.cssText = "display:inline-flex;align-items:center;background:#007bff;color:white;padding:3px 10px;border-radius:14px;font-size:12px;gap:4px;";
    var txt = document.createTextNode(g.name + " ");
    tag.appendChild(txt);
    var btn = document.createElement("span");
    btn.textContent = String.fromCharCode(215);
    btn.style.cssText = "cursor:pointer;font-weight:bold;margin-left:3px;";
    btn.addEventListener("click", (function(idx){return function(){removeGene(idx);};})(g.idx));
    tag.appendChild(btn);
    c.appendChild(tag);
  });
}
function renderMultiBoxplot() {
  if (selectedGenes.length === 0) return;
  var groups = geneExprData.groups; var samples = geneExprData.samples;
  var uGroups = []; groups.forEach(function(g){if(uGroups.indexOf(g)===-1)uGroups.push(g);});
  var colors = ["#e41a1c","#377eb8","#4daf4a","#984ea3","#ff7f00","#a65628","#f781bf","#999999"];
  function bpColor(g, gi) { return bpGroupColors[g] || colors[gi %% colors.length]; }
  var nGenes = selectedGenes.length; var traces = [];
  if (nGenes === 1) {
    var gIdx = selectedGenes[0].idx; var values = geneExprData.expr[gIdx];
    uGroups.forEach(function(g, gi) {
      var gv = [], gs = [];
      for (var i=0;i<values.length;i++) { if(groups[i]===g){gv.push(values[i]);gs.push(samples[i]);} }
      traces.push({y:gv,type:"box",name:g,boxpoints:"all",jitter:0.4,pointpos:0,text:gs,
        hovertemplate:"Sample: %%{text}<br>Expression: %%{y:.3f}<extra>"+g+"</extra>",
        marker:{color:bpColor(g,gi),size:6,opacity:0.7},
        line:{color:bpColor(g,gi)},fillcolor:bpColor(g,gi)+"33"});
    });
    var layout = {title:{text:selectedGenes[0].name+" Expression",font:{size:16}},yaxis:{title:bpYLabel},xaxis:{title:bpGroupLabel},showlegend:false,margin:{t:50,b:80,l:70,r:30},boxgap:0.3};
  } else {
    uGroups.forEach(function(g, gi) {
      var xv=[],yv=[],st=[];
      selectedGenes.forEach(function(sg){var vals=geneExprData.expr[sg.idx];for(var i=0;i<vals.length;i++){if(groups[i]===g){xv.push(sg.name);yv.push(vals[i]);st.push(samples[i]);}}});
      traces.push({x:xv,y:yv,type:"box",name:g,boxpoints:"all",jitter:0.4,pointpos:0,text:st,
        hovertemplate:"%%{x}<br>Sample: %%{text}<br>Expression: %%{y:.3f}<extra>"+g+"</extra>",
        marker:{color:bpColor(g,gi),size:5,opacity:0.7},
        line:{color:bpColor(g,gi)},fillcolor:bpColor(g,gi)+"33"});
    });
    var gNames = selectedGenes.map(function(sg){return sg.name;});
    var layout = {title:{text:"Metabolite Expression Comparison",font:{size:16}},yaxis:{title:bpYLabel},xaxis:{title:"Metabolite",categoryorder:"array",categoryarray:gNames},showlegend:true,legend:{title:{text:bpGroupLabel}},boxmode:"group",margin:{t:50,b:100,l:70,r:30},boxgap:0.15,boxgroupgap:0.1};
  }
  var ch = Math.max(450, 350 + nGenes * 30);
  document.getElementById("boxplot_container").style.height = ch + "px";
  Plotly.newPlot("boxplot_container", traces, layout, {responsive:true});
  var info = selectedGenes.map(function(sg){var vals=geneExprData.expr[sg.idx].filter(function(v){return !isNaN(v);});var mean=vals.reduce(function(a,b){return a+b;},0)/vals.length;return "<strong>"+sg.name+"</strong>: mean "+mean.toFixed(3)+" ("+vals.length+" samples)";});
  document.getElementById("boxplot_gene_info").innerHTML = info.join(" &nbsp;|&nbsp; ");
  document.getElementById("boxplot_export_bar").style.display = "flex";
}
function exportBoxplot(fmt) {
  var c = document.getElementById("boxplot_container");
  if (!c||!c.data){alert("No plot to export.");return;}
  var gNames = selectedGenes.map(function(g){return g.name;}).join("_");
  var w = fmt==="svg"?1200:2400, h = fmt==="svg"?800:1600, s = fmt==="svg"?1:3;
  Plotly.downloadImage(c,{format:fmt,width:w,height:h,scale:s,filename:"metabolite_expression_"+gNames});
}
</script>\n'), explorer_json_str, group_col_exp, norm_y_label_report, group_color_json))

  figure_legend("Metabolite Expression Explorer. Search for metabolites by name, add multiple for side-by-side comparison. Each box shows the distribution of normalized expression values per group. Individual sample points are overlaid. Use the export buttons to save as SVG or PNG.")
}
  invisible(NULL)
}


# ==== Sample helpers (moved from report_metabolomics.Rmd) ====================

.isTRUE_vec <- function(x) {
  out <- as.logical(x)
  out[is.na(out)] <- FALSE
  out
}

#' Same definition as R/domain/metabolomics/03_differential.R's
#' identify_biological_samples(): QC/blank samples are only relevant to the QC
#' diagnostics section; every other group/contrast listing excludes them.
identify_biological_samples <- function(meta, condition_col, sample_col) {
  condition_vals <- trimws(as.character(meta[[condition_col]]))
  sample_vals    <- trimws(as.character(meta[[sample_col]]))
  is_qc_or_blank_condition <- grepl("(^|_)(qc|blank|blanks)($|_)",
                                    condition_vals, ignore.case = TRUE)
  is_qc_sample <- grepl("^QC", sample_vals, ignore.case = TRUE)
  is_bio <- !(is_qc_or_blank_condition | is_qc_sample)
  if ("is_QC" %in% colnames(meta)) is_bio <- is_bio & !.isTRUE_vec(meta[["is_QC"]])
  if ("is_blank" %in% colnames(meta)) is_bio <- is_bio & !.isTRUE_vec(meta[["is_blank"]])
  is_bio
}

#' pre$meta restricted to biological (non-QC/blank) rows, or unchanged if the
#' needed columns aren't present.
biological_meta <- function(meta, condition_col, sample_col) {
  if (is.null(meta) || !condition_col %in% names(meta) || !sample_col %in% names(meta)) return(meta)
  meta[identify_biological_samples(meta, condition_col, sample_col), , drop = FALSE]
}

#' Truncate long labels for plot axes / heatmap rows so a single huge IUPAC
#' name does not stretch the plot area. Table/hover values keep the full name.
truncate_label <- function(x, max_len = 40) {
  x <- as.character(x)
  long <- !is.na(x) & nchar(x) > max_len
  x[long] <- paste0(substr(x[long], 1, max_len - 1), "...")  # ASCII: file is sourced in native encoding on Windows
  x
}


# ==== Top DE heatmaps =========================================================

#' Z-scored heatmap -> PNG -> markdown image. Returns TRUE on success.
#' pheatmap parameters are the ones report_metabolomics.Rmd has always used.
rpt_heatmap_png <- function(mat, file, anno_df, anno_colors, main, fig_h,
                            show_rownames, fontsize_row, fontsize_col, alt) {
  mat_z <- t(scale(t(mat)))
  mat_z[is.na(mat_z)] <- 0
  ok <- tryCatch({
    p_hm <- pheatmap::pheatmap(
      mat_z,
      annotation_col = anno_df,
      annotation_colors = anno_colors,
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      show_rownames = show_rownames,
      show_colnames = TRUE,
      fontsize_row = fontsize_row,
      fontsize_col = fontsize_col,
      main = main,
      color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
      border_color = NA,
      silent = TRUE
    )
    ggsave_png_svg(file, p_hm, width = 10, height = fig_h, dpi = 150)
    TRUE
  }, error = function(e) { message("Heatmap '", main, "' failed: ", e$message); FALSE })
  if (ok && file.exists(file)) {
    cat(sprintf("\n![%s](%s){width=100%%}\n\n", alt, file))
    rpt_svg_link(file)
    return(TRUE)
  }
  FALSE
}

#' Render the "Top DE Heatmaps" section body (shared by both reports)
#'
#' Moved from report_metabolomics.Rmd (chunk `de-heatmaps`). Per contrast
#' (own tab when >1 contrast) -> Raw / Adjusted P-value tabs -> Top 10/25/50/100
#' and All DE heatmaps, ranked by that contrast's own p-values.
#'
#' Optional `family` adds a second feature-group view per contrast: the
#' contrast tab then holds two sub-tabs, "<noun>s" (the per-feature heatmaps
#' above) and `family$label` (e.g. "Lipid Families"). `family` is a list:
#'   label    -- tab title
#'   matrix   -- groups x samples matrix (e.g. log2 lipid-class totals)
#'   group_of -- named character: feature_id -> group (e.g. lipid class)
#'   legend   -- one sentence on how `matrix` was built
#' Rows shown = groups containing >= 1 DE feature for that contrast/p-type;
#' row labels carry "(DE / total)" feature counts.
#'
#' @param name_map_v Named character feature_id -> display name (or NULL).
#' @param p_cut      Adjusted-p cutoff (raw-p cutoff = mode_cfg$de$pval_cutoff %||% p_cut).
#' @param mode_dir   Mode sub-folder of the results dir ("metabolomics" / "lipidomics").
#' @param noun       "Metabolite" / "Lipid".
render_de_heatmaps <- function(de, contrasts, pre, mode_cfg, cond_col, name_map_v,
                               p_cut, mode_dir, noun = "Metabolite", family = NULL) {
  if (is.null(de$summary_df) || !requireNamespace("pheatmap", quietly = TRUE) || is.null(contrasts))
    return(invisible(NULL))
  nouns <- paste0(noun, "s"); nouns_lc <- tolower(nouns); noun_lc <- tolower(noun)

  # Find the Diagnostic_plots directory for heatmap images
  files <- rpt_resolve_paths(de$files)
  hm_out_dir <- NULL
  if (length(files) > 0) {
    png_files <- files[grepl("[.]png$", files)]
    if (length(png_files) > 0) {
      diag_dirs <- unique(dirname(png_files))
      diag_dirs <- diag_dirs[dir.exists(diag_dirs)]
      if (length(diag_dirs) > 0) hm_out_dir <- diag_dirs[1]
    }
  }
  if (is.null(hm_out_dir)) hm_out_dir <- file.path(dirname(knitr::current_input(dir = TRUE)), mode_dir, "Diagnostic_plots")
  dir.create(hm_out_dir, recursive = TRUE, showWarnings = FALSE)

  sum_df <- de$summary_df

  # expr_log (transform-only): z-scoring removes scale anyway, but expr_log
  # preserves natural variance structure better than auto-scaled data.
  # QC/blank samples are excluded from the columns (QC section only).
  hm_expr <- rpt_display_matrix(pre)
  sample_col_hm <- mode_cfg$effects$samples %||% "sample_id"
  if (!is.null(pre$meta) && sample_col_hm %in% names(pre$meta)) {
    bio_meta_hm <- biological_meta(pre$meta, cond_col, sample_col_hm)
    bio_samples_hm <- intersect(colnames(hm_expr), bio_meta_hm[[sample_col_hm]])
    hm_expr <- hm_expr[, bio_samples_hm, drop = FALSE]
  }

  # Annotation (contrast-independent) + effects$colors override for the Group
  # sidebar (NULL = pheatmap's own default palette when unconfigured).
  anno_df <- NULL
  anno_colors_hm <- NULL
  if (!is.null(pre$meta) && cond_col %in% colnames(pre$meta)) {
    anno_df <- data.frame(
      row.names = pre$meta[[sample_col_hm]],
      Group = pre$meta[[cond_col]],
      stringsAsFactors = FALSE
    )
    anno_df <- anno_df[colnames(hm_expr), , drop = FALSE]
    # one colour per group, by name (2026-11-14)
    anno_colors_hm <- list(Group = resolve_group_colors(
      sort(unique(as.character(anno_df$Group))),
      getOption("rpt.group_colors") %||% mode_cfg$effects$colors))
  }

  pval_cut_de_hm <- mode_cfg$de$pval_cutoff %||% p_cut
  resolve_pcol_hm <- function(ctr_label, ptype) {
    candidates <- if (ptype == "pval") {
      c(paste0("pvalue.", ctr_label), paste0("P.Value.", ctr_label))
    } else {
      c(paste0("padj.", ctr_label), paste0("adj.P.Val.", ctr_label))
    }
    hit <- candidates[candidates %in% names(sum_df)]
    if (length(hit)) hit[1] else NA_character_
  }
  # DE features of one contrast/p-type, ordered by p-value
  select_de <- function(ctr_label, ptype) {
    p_col <- resolve_pcol_hm(ctr_label, ptype)
    if (is.na(p_col)) return(NULL)
    p_cut_hm <- if (ptype == "pval") pval_cut_de_hm else p_cut
    pvals <- sum_df[[p_col]]
    feats <- sum_df$feature_id[!is.na(pvals) & pvals <= p_cut_hm]
    if (length(feats) > 0) {
      fp <- stats::setNames(pvals, sum_df$feature_id)
      feats <- feats[order(fp[feats])]
    }
    list(feats = feats, cut = p_cut_hm)
  }

  ptype_labels <- c(pval = "Raw P-value", padj = "Adjusted P-value")
  n_ctr_hm    <- length(contrasts)
  wrap_ctr_hm <- n_ctr_hm > 1
  fam_lvl     <- if (!is.null(family)) 1L else 0L
  hd_hm  <- function(extra) strrep("#", 2L + (if (wrap_ctr_hm) 1L else 0L) + fam_lvl + extra)
  hd_grp <- strrep("#", 2L + (if (wrap_ctr_hm) 1L else 0L))
  lbl <- function(ids) truncate_label(vapply(ids, function(fid) {
    nm <- if (!is.null(name_map_v)) name_map_v[fid] else NA
    if (!is.na(nm) && nzchar(nm)) nm else fid
  }, character(1), USE.NAMES = FALSE), max_len = 40)

  # ---- 2026-11-14 (Ifat): "All Groups" tab + per-contrast tabs that show ONLY
  # the samples of the two groups of that contrast (z-scores computed on them).
  grp_of_sample <- if (!is.null(anno_df)) stats::setNames(as.character(anno_df$Group), rownames(anno_df)) else NULL
  n_grp_hm <- length(unique(grp_of_sample))
  ctr_samples <- function(ctr) {
    if (is.null(grp_of_sample)) return(colnames(hm_expr))
    g2 <- rpt_contrast_groups(ctr, unique(grp_of_sample))
    if (is.null(g2)) return(colnames(hm_expr))
    s2 <- names(grp_of_sample)[grp_of_sample %in% g2]
    s2 <- intersect(colnames(hm_expr), s2)
    if (length(s2) < 2) colnames(hm_expr) else s2
  }
  # DE features of ANY contrast, ranked by their smallest p across contrasts
  select_de_any <- function(ptype) {
    best <- NULL; cut <- NULL
    for (ctr in contrasts) {
      sel <- select_de(rpt_contrast_label(sum_df, ctr), ptype)
      if (is.null(sel)) next
      cut <- sel$cut
      p_col <- resolve_pcol_hm(rpt_contrast_label(sum_df, ctr), ptype)
      pv <- stats::setNames(sum_df[[p_col]], sum_df$feature_id)[sel$feats]
      best <- if (is.null(best)) pv else {
        u <- union(names(best), names(pv))
        stats::setNames(pmin(best[u], pv[u], na.rm = TRUE), u)
      }
    }
    if (is.null(cut)) return(NULL)
    list(feats = if (is.null(best)) character(0) else names(sort(best)), cut = cut)
  }

  render_hm_view <- function(view, file_tag, sel_fun, samples, view_desc) {
    expr_v <- hm_expr[, samples, drop = FALSE]
    anno_v <- if (!is.null(anno_df)) anno_df[samples, , drop = FALSE] else NULL
    col_v  <- anno_colors_hm
    if (!is.null(col_v) && !is.null(anno_v)) col_v$Group <- col_v$Group[intersect(names(col_v$Group), unique(anno_v$Group))]
    if (!is.null(family)) cat(sprintf("\n%s %s {.tabset}\n\n", hd_grp, nouns))

    # ---- per-feature heatmaps ----
    for (ptype in c("pval", "padj")) {
      sel <- sel_fun(ptype)
      if (is.null(sel)) next
      de_feats <- sel$feats; p_cut_hm <- sel$cut

      cat(sprintf("\n%s %s {.tabset}\n\n", hd_hm(0), ptype_labels[[ptype]]))

      if (length(de_feats) >= 2 && !is.null(expr_v)) {
        for (n_top in c(10, 25, 50, 100)) {
          if (n_top > length(de_feats)) next
          top_ids <- utils::head(de_feats, n_top)
          mat_hm <- expr_v[top_ids, , drop = FALSE]
          rownames(mat_hm) <- lbl(rownames(mat_hm))
          cat(sprintf("%s Top %d\n\n", hd_hm(1), n_top))
          ok <- rpt_heatmap_png(
            mat_hm, file.path(hm_out_dir, sprintf("heatmap_top%d_DE_%s_%s.png", n_top, file_tag, ptype)),
            anno_v, col_v,
            main = sprintf("Top %d DE %s (z-score) - %s (%s)", n_top, nouns, view, ptype_labels[[ptype]]),
            fig_h = max(6, min(20, 4 + n_top * 0.15)), show_rownames = n_top <= 60,
            fontsize_row = max(6, min(10, 160 / n_top)), fontsize_col = 9,
            alt = sprintf("Top %d DE Heatmap: %s (%s)", n_top, view, ptype_labels[[ptype]]))
          if (ok) {
            figure_legend(sprintf(
              "Heatmap of the top %d differentially expressed %s %s, selected by %s (p <= %s). Values are z-score normalized per %s over the samples shown. Rows and columns are hierarchically clustered.",
              n_top, nouns_lc, view_desc, tolower(ptype_labels[[ptype]]), p_cut_hm, noun_lc
            ))
            cat("\n\n")
          }
        }

        # All DE heatmap (if reasonable size)
        if (length(de_feats) <= 500) {
          n_all <- length(de_feats)
          mat_all <- expr_v[de_feats, , drop = FALSE]
          rownames(mat_all) <- lbl(rownames(mat_all))
          cat(sprintf("%s All DE (%d)\n\n", hd_hm(1), n_all))
          rpt_heatmap_png(
            mat_all, file.path(hm_out_dir, sprintf("heatmap_all%d_DE_%s_%s.png", n_all, file_tag, ptype)),
            anno_v, col_v,
            main = sprintf("All %d DE %s (z-score) - %s (%s)", n_all, nouns, view, ptype_labels[[ptype]]),
            fig_h = max(8, min(30, 4 + n_all * 0.06)), show_rownames = n_all <= 60,
            fontsize_row = max(4, min(8, 100 / n_all)), fontsize_col = 8,
            alt = sprintf("All DE Heatmap: %s (%s)", view, ptype_labels[[ptype]]))
          figure_legend(sprintf(
            "Heatmap of all %d differentially expressed %s %s, selected by %s. Values are z-score normalized per %s over the samples shown.",
            n_all, nouns_lc, view_desc, tolower(ptype_labels[[ptype]]), noun_lc
          ))
          cat("\n\n")
        }
      } else if (length(de_feats) < 2) {
        cat(sprintf("\n*Fewer than 2 DE %s %s (%s) - heatmap not generated.*\n\n",
                    nouns_lc, view_desc, tolower(ptype_labels[[ptype]])))
      }
    }

    # ---- feature-group (family) heatmaps ----
    if (!is.null(family)) {
      cat(sprintf("\n%s %s {.tabset}\n\n", hd_grp, family$label))
      fam_mat <- family$matrix
      if (!is.null(fam_mat)) fam_mat <- fam_mat[, intersect(colnames(fam_mat), samples), drop = FALSE]
      grp_of  <- family$group_of
      all_grp <- table(grp_of)
      for (ptype in c("pval", "padj")) {
        sel <- sel_fun(ptype)
        if (is.null(sel)) next
        cat(sprintf("\n%s %s\n\n", hd_hm(0), ptype_labels[[ptype]]))
        de_grp <- table(grp_of[intersect(sel$feats, names(grp_of))])
        groups <- if (is.null(fam_mat)) character(0) else
          intersect(names(de_grp)[de_grp > 0], rownames(fam_mat))
        if (length(groups) < 2) {
          cat(sprintf("\n*Fewer than 2 %s contain DE %s %s (%s) - heatmap not generated.*\n\n",
                      tolower(family$label), nouns_lc, view_desc, tolower(ptype_labels[[ptype]])))
          next
        }
        m <- fam_mat[groups, , drop = FALSE]
        rownames(m) <- sprintf("%s (%d/%d)", groups, as.integer(de_grp[groups]), as.integer(all_grp[groups]))
        anno_f <- if (!is.null(anno_v)) anno_v[colnames(m), , drop = FALSE] else NULL
        ok <- rpt_heatmap_png(
          m, file.path(hm_out_dir, sprintf("heatmap_family_DE_%s_%s.png", file_tag, ptype)),
          anno_f, col_v,
          main = sprintf("%s with DE %s (z-score) - %s (%s)", family$label, nouns, view, ptype_labels[[ptype]]),
          fig_h = max(5, min(16, 3 + length(groups) * 0.3)), show_rownames = TRUE,
          fontsize_row = 9, fontsize_col = 8,
          alt = sprintf("%s heatmap: %s (%s)", family$label, view, ptype_labels[[ptype]]))
        if (ok) {
          figure_legend(sprintf(
            "%s containing at least one differentially expressed %s %s (%s <= %s); label = (DE %s / all %s in the group). %s Values are z-score normalized per row over the samples shown; rows and columns are hierarchically clustered.",
            family$label, noun_lc, view_desc, tolower(ptype_labels[[ptype]]), sel$cut, nouns_lc, nouns_lc, family$legend %||% ""
          ))
          cat("\n\n")
        }
      }
    }
  }

  if (wrap_ctr_hm && n_grp_hm > 2) {
    cat("\n## All Groups {.tabset}\n\n")
    render_hm_view("All Groups", "AllGroups", select_de_any, colnames(hm_expr),
                   "in at least one contrast (all samples; ranked by the smallest p of any contrast)")
  }
  for (ctr in contrasts) {
    ctr_label_hm <- rpt_contrast_label(sum_df, ctr)
    if (wrap_ctr_hm) cat(sprintf("\n## %s {.tabset}\n\n", ctr))
    render_hm_view(ctr, ctr_label_hm, function(pt) select_de(ctr_label_hm, pt), ctr_samples(ctr),
                   sprintf("for %s (samples of these two groups only)", ctr))
  }
  invisible(NULL)
}


# ==== QC Diagnostics =========================================================
# Moved from report_metabolomics.Rmd (chunks qc-pca-*, qc-density, qc-boxplots,
# qc-heatmaps; the base version) and shared with the lipidomics report.
# `domain` ("metabolomics" / "lipidomics") and `noun` only change wording.

#' Pick the primary PCA plot key for a subset (with-QC vs without-QC)
.pick_pca_key <- function(plots, axes_prefix, subset = c("with_qc", "no_qc")) {
  subset <- match.arg(subset)
  keys <- grep(paste0("^", axes_prefix), names(plots), value = TRUE)
  keys <- keys[!grepl("_lvl12$", keys)]
  if (subset == "no_qc") {
    keys <- keys[grepl("_noQC$", keys)]
  } else {
    keys <- keys[!grepl("_noQC$", keys)]
  }
  if (length(keys) == 0) NA_character_ else keys[1]
}

#' PERMANOVA result -> display data.frame
rpt_permanova_df <- function(perm) {
  if (is.null(perm)) return(NULL)
  if (is.data.frame(perm)) return(perm)
  if (!is.null(perm$F_statistic)) {
    df <- data.frame(
      Statistic = c("F statistic", "R-squared", "p-value"),
      Value = c(round(perm$F_statistic, 2), round(perm$R2, 2), sprintf("%.2e", perm$p_value)),
      stringsAsFactors = FALSE
    )
    if (!is.null(perm$dispersion_p) && !is.na(perm$dispersion_p)) {
      df <- rbind(df, data.frame(Statistic = "Dispersion p-value (betadisper)",
                                 Value = sprintf("%.2e", perm$dispersion_p),
                                 stringsAsFactors = FALSE))
    }
    if (!is.null(perm$n_samples)) {
      df <- rbind(df, data.frame(Statistic = "Samples / groups",
                                 Value = sprintf("%d / %d", as.integer(perm$n_samples), as.integer(perm$n_groups)),
                                 stringsAsFactors = FALSE))
    }
    return(df)
  }
  if (!is.null(perm$aov.tab)) return(as.data.frame(perm$aov.tab))
  if (!is.null(perm$table)) return(as.data.frame(perm$table))
  NULL
}

#' "## PCA" section body
#'
#' Tabs: Static / With Sample Names / Interactive (each split into With/Without
#' QC samples when QC samples exist), Levels 1 & 2 (metabolomics, when
#' computed), then Scree / Loadings / PERMANOVA (new for metabolomics; moved
#' here from separate QC tabs in lipidomics).
#' When a Levels 1 & 2 PCA exists the main views are wrapped in an
#' "All Levels" tab; otherwise they sit directly under PCA.
#'
#' @param qc_res   QC module result (plots with pca_1_2* / pca_1_3* keys).
#' @param extras   list(scree = ggplot, loading = ggplot, permanova = list/df).
render_qc_pca <- function(qc_res, domain = "metabolomics", extras = list(),
                          pre = NULL, mode_cfg = NULL, cond_col = NULL, contrasts = NULL) {
  plots <- qc_res$plots %||% list()
  has_noqc  <- any(grepl("_noQC$", names(plots)))
  has_lvl12 <- any(grepl("_lvl12$", names(plots)))
  subsets <- if (has_noqc) {
    list(list(tab = "With QC samples",    sub = "with_qc"),
         list(tab = "Without QC samples", sub = "no_qc"))
  } else {
    list(list(tab = "All samples", sub = "with_qc"))
  }
  # 2026-11-14 (Ifat): with > 2 groups the all-groups PCA moves into an
  # "All Groups" tab and every defined contrast gets its own PCA (two groups).
  ctr_pca <- rpt_contrast_pca_list(pre, mode_cfg, cond_col, contrasts)
  o <- if (length(ctr_pca)) 1L else 0L
  b <- (if (has_lvl12) 4L else 3L) + o   # depth of Static / Names / Interactive
  h <- function(d) strrep("#", d)
  H <- function(d) strrep("#", d + o)
  label_plot <- function(p) {
    if (!is.null(p) && "sample" %in% colnames(p$data)) {
      safe_print_plot(rpt_add_ellipses(p) + ggplot2::geom_text(ggplot2::aes(label = sample), size = 2.5,
                                             vjust = -0.8, show.legend = FALSE))
      cat("

")   # blank line: otherwise the next "####" is not a heading
    }
  }

  .noun <- if (identical(domain, "lipidomics")) "Lipid" else "Metabolite"
  rpt_info(rpt_explain("qc_pca", .noun))
  if (o) cat("\n### All Groups {.tabset}\n\n")
  if (has_lvl12) cat(sprintf("\n%s All Levels {.tabset}\n\n", H(3)))

  # -- Static --
  cat(sprintf("\n%s Static {.tabset}\n\n", h(b)))
  for (sub in subsets) {
    cat(sprintf("\n%s %s\n\n", h(b + 1), sub$tab))
    k12 <- .pick_pca_key(plots, "pca_1_2", sub$sub)
    if (!is.na(k12)) {
      safe_print_plot(rpt_add_ellipses(plots[[k12]]))
      figure_legend(sprintf(
        "PCA of normalized %s data (PC1 vs PC2) - %s. Each point represents one sample, colored by experimental group.",
        domain, tolower(sub$tab)))
      render_commentary(paste0("pca_pc1_vs_pc2", if (sub$sub == "no_qc") "_noQC" else ""))
    }
    k13 <- .pick_pca_key(plots, "pca_1_3", sub$sub)
    if (!is.na(k13)) {
      safe_print_plot(rpt_add_ellipses(plots[[k13]]))
      figure_legend(sprintf(
        "PCA projection onto PC1 vs PC3 - %s. Captures additional variance beyond the first two components.",
        tolower(sub$tab)))
      render_commentary(paste0("pca_pc1_vs_pc3", if (sub$sub == "no_qc") "_noQC" else ""))
    }
  }

  # -- With Sample Names --
  cat(sprintf("\n%s With Sample Names {.tabset}\n\n", h(b)))
  for (sub in subsets) {
    cat(sprintf("\n%s %s\n\n", h(b + 1), sub$tab))
    k12 <- .pick_pca_key(plots, "pca_1_2", sub$sub)
    if (!is.na(k12)) label_plot(plots[[k12]])
    k13 <- .pick_pca_key(plots, "pca_1_3", sub$sub)
    if (!is.na(k13)) label_plot(plots[[k13]])
  }

  # -- Interactive --
  cat(sprintf("\n%s Interactive\n\n", h(b)))
  if (requireNamespace("plotly", quietly = TRUE)) {
    pca_keys <- grep("^pca_1_2", names(plots), value = TRUE)
    pca_keys <- pca_keys[!grepl("_lvl12$", pca_keys)]
    pca_main <- pca_keys[!grepl("_noQC$", pca_keys)][1]
    if (!is.na(pca_main)) {
      sc <- plots[[pca_main]]$data
      if ("sample" %in% colnames(sc)) {
        non_pc <- setdiff(colnames(sc), c("sample", "sample_id", grep("^PC", colnames(sc), value = TRUE)))
        color_var <- if (length(non_pc) > 0) non_pc[1] else NA
        sc$hover_text <- paste0("Sample: ", sc$sample,
                                if (!is.na(color_var)) paste0("<br>", color_var, ": ", sc[[color_var]]) else "")
        .cm <- getOption("rpt.group_colors")
        .cm <- if (!is.na(color_var) && !is.null(.cm)) .cm[intersect(names(.cm), unique(as.character(sc[[color_var]])))] else NULL
        pl <- plotly::plot_ly(sc, x = ~PC1, y = ~PC2,
                              color = if (!is.na(color_var)) as.formula(paste0("~`", color_var, "`")) else NULL,
                              colors = if (length(.cm)) .cm else NULL,
                              text = ~hover_text, hoverinfo = "text",
                              type = "scatter", mode = "markers",
                              marker = list(size = 10)) |>
          plotly::layout(title = "PCA: PC1 vs PC2 - Hover for sample names")
        print(htmltools::tagList(rpt_plotly_svg(pl, "PCA_interactive")))
      }
    }
  } else {
    cat("*Interactive PCA not available (plotly package missing).*\n")
  }

  # -- Levels 1 & 2 (metabolomics only, when computed) --
  if (has_lvl12) {
    cat(sprintf("\n%s Levels 1 & 2 {.tabset}\n\n", H(3)))
    cat("Same normalized data as \"All Levels\", restricted to Schymanski identification levels 1 & 2 (confirmed / probable structures) before computing PCA - normalization itself still uses all levels.\n\n")
    cat(sprintf("\n%s Static\n\n", H(4)))
    if (!is.null(plots[["pca_1_2_w_qc_lvl12"]])) {
      safe_print_plot(rpt_add_ellipses(plots[["pca_1_2_w_qc_lvl12"]]))
      figure_legend("PCA restricted to identification levels 1 & 2 (PC1 vs PC2). Each point represents one sample, colored by experimental group.")
    }
    if (!is.null(plots[["pca_1_3_w_qc_lvl12"]])) {
      safe_print_plot(rpt_add_ellipses(plots[["pca_1_3_w_qc_lvl12"]]))
      figure_legend("PCA restricted to identification levels 1 & 2 (PC1 vs PC3).")
    }
    cat(sprintf("\n%s With Sample Names\n\n", H(4)))
    label_plot(plots[["pca_1_2_w_qc_lvl12"]])
    label_plot(plots[["pca_1_3_w_qc_lvl12"]])
  }

  # -- Scree / Loadings / PERMANOVA --
  if (!is.null(extras$scree)) {
    cat(sprintf("\n%s Scree\n\n", H(3)))
    rpt_info(rpt_explain("qc_scree", .noun))
    safe_print_plot(extras$scree)
    figure_legend("PCA scree plot: variance explained by each principal component (bars) and cumulative variance (line). Computed on the biological samples (QC pools excluded).")
    render_commentary("pca_scree")
  }
  if (!is.null(extras$loading)) {
    cat(sprintf("\n%s Loadings\n\n", H(3)))
    rpt_info(rpt_explain("qc_loadings", .noun))
    safe_print_plot(extras$loading)
    figure_legend("PCA loadings (PC1 vs PC2): each point is a feature; the 20 features contributing most to the first two components are labelled and drawn as arrows. Features far from the origin drive the sample separation seen in the score plot.")
    render_commentary("pca_loading")
  }
  if (!is.null(extras$permanova)) {
    cat(sprintf("\n%s PERMANOVA\n\n", H(3)))
    rpt_info(rpt_explain("qc_permanova", .noun))
    perm_df <- tryCatch(rpt_permanova_df(extras$permanova), error = function(e) NULL)
    if (!is.null(perm_df)) print(make_dt(perm_df, caption = "PERMANOVA Results"))
    figure_legend("PERMANOVA (vegan::adonis2, Euclidean distance, 999 permutations) on the matrix used for PCA, biological samples only. It tests whether overall profiles differ between groups: R-squared = fraction of between-sample variation explained by group; it is an omnibus test and does not say which groups differ. A significant result can also arise from unequal within-group spread - a non-significant dispersion p-value (betadisper) supports reading it as a difference in group centroids.")
  }
  # -- one PCA per defined contrast (only the samples of its two groups) --
  for (ct in names(ctr_pca)) {
    cp <- ctr_pca[[ct]]
    cat(sprintf("\n### %s {.tabset}\n\n", ct))
    cat("\n#### Scores\n\n")
    safe_print_plot(cp)
    figure_legend(sprintf(
      "PCA computed on the biological samples of %s only (%s; each %s %s). Ellipses: 95%% confidence region of each group (groups with >= 3 samples).",
      ct, attr(cp, "n_txt"), tolower(.noun), attr(cp, "scaling_txt")))
    cat("\n#### With Sample Names\n\n")
    safe_print_plot(cp + ggplot2::geom_text(ggplot2::aes(label = sample), size = 2.5,
                                            vjust = -0.8, show.legend = FALSE))
    cat("\n\n")
  }
  invisible(NULL)
}

#' Add 95% confidence ellipses (one per group with >= 3 samples) to a PCA
#' ggplot whose colour is mapped to the group (as in the PLS-DA / MetaboAnalyst).
rpt_add_ellipses <- function(p, level = 0.95, min_n = 3) {
  if (!inherits(p, "ggplot") || is.null(p$mapping$colour) || is.null(p$mapping$x)) return(p)
  d <- p$data
  g <- tryCatch(as.character(rlang::eval_tidy(p$mapping$colour, data = d)), error = function(e) NULL)
  if (is.null(g)) return(p)
  keep <- g %in% names(which(table(g) >= min_n))
  if (!any(keep)) return(p)
  p + ggplot2::stat_ellipse(
    data = d[keep, , drop = FALSE],
    mapping = ggplot2::aes(x = !!p$mapping$x, y = !!p$mapping$y,
                           colour = !!p$mapping$colour, group = !!p$mapping$colour),
    type = "norm", level = level, linewidth = 0.7, inherit.aes = FALSE, show.legend = FALSE)
}

#' Feature-wise scaling as in the pipeline (auto / pareto / range / none)
rpt_scale_rows <- function(m, method = "none") {
  method <- tolower(method %||% "none")
  if (method %in% c("none", "")) return(m)
  mu <- rowMeans(m, na.rm = TRUE); sdv <- apply(m, 1, stats::sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- 1
  if (method == "auto")   return((m - mu) / sdv)
  if (method == "pareto") return((m - mu) / sqrt(sdv))
  if (method == "range") {
    rg <- apply(m, 1, function(x) diff(range(x, na.rm = TRUE))); rg[!is.finite(rg) | rg == 0] <- 1
    return((m - mu) / rg)
  }
  m
}

#' One PCA ggplot per contrast, on the biological samples of its two groups
#'
#' Matrix: pre$expr_log (sample-normalised + transformed, no scaling) of the
#' two groups, scaled with the config's scaling method on THESE samples, then
#' prcomp (centred) as in compute_pca_scores(). Only when there are > 2 groups.
#' @return named list (contrast -> ggplot), possibly empty.
rpt_contrast_pca_list <- function(pre, mode_cfg, cond_col, contrasts) {
  out <- list()
  if (is.null(pre) || is.null(mode_cfg) || is.null(cond_col) || length(contrasts) == 0) return(out)
  sample_col <- mode_cfg$effects$samples %||% "sample_id"
  if (is.null(pre$meta) || !all(c(sample_col, cond_col) %in% names(pre$meta))) return(out)
  base <- rpt_display_matrix(pre)
  if (is.null(base)) return(out)
  bm <- biological_meta(pre$meta, cond_col, sample_col)
  bm <- bm[bm[[sample_col]] %in% colnames(base), , drop = FALSE]
  grp <- stats::setNames(as.character(bm[[cond_col]]), bm[[sample_col]])
  if (length(unique(grp)) <= 2) return(out)
  scaling <- mode_cfg$normalization$scaling %||% "none"
  cmap <- getOption("rpt.group_colors") %||% resolve_group_colors(sort(unique(grp)), mode_cfg$effects$colors)
  for (ct in contrasts) {
    g2 <- rpt_contrast_groups(ct, unique(grp))
    if (is.null(g2)) next
    smp <- names(grp)[grp %in% g2]
    if (length(smp) < 3) next
    m <- as.matrix(base[, smp, drop = FALSE])
    m[!is.finite(m)] <- NA
    ok <- apply(m, 1, function(x) sum(!is.na(x)) >= 2 && stats::var(x, na.rm = TRUE) > 0)
    m <- m[ok, , drop = FALSE]
    if (nrow(m) < 3) next
    if (anyNA(m)) { md <- apply(m, 1, stats::median, na.rm = TRUE); i <- which(is.na(m), arr.ind = TRUE); m[i] <- md[i[, 1]] }
    m <- rpt_scale_rows(m, scaling)
    pc <- tryCatch(stats::prcomp(t(m), center = TRUE, scale. = FALSE), error = function(e) NULL)
    if (is.null(pc) || ncol(pc$x) < 2) next
    ve <- 100 * pc$sdev^2 / sum(pc$sdev^2)
    df <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], sample = rownames(pc$x),
                     stringsAsFactors = FALSE)
    df[[cond_col]] <- factor(grp[df$sample], levels = g2)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = PC1, y = PC2, colour = .data[[cond_col]])) +
      ggplot2::geom_point(size = 3) +
      ggplot2::scale_colour_manual(values = cmap[g2], breaks = g2) +
      ggplot2::labs(title = sprintf("PCA: %s", ct),
                    x = sprintf("PC1: %.2f%% of variance", ve[1]),
                    y = sprintf("PC2: %.2f%% of variance", ve[2]), colour = cond_col) +
      ggplot2::theme_minimal()
    p <- rpt_add_ellipses(p)
    attr(p, "n_txt") <- paste(sprintf("%s n = %d", g2, as.integer(table(grp[smp])[g2])), collapse = ", ")
    attr(p, "scaling_txt") <- if (tolower(scaling) %in% c("none", "")) "not scaled" else paste0(scaling, "-scaled on these samples")
    out[[ct]] <- p
  }
  out
}

#' "## Density" section body
render_qc_density <- function(qc_res, pre, noun = "Metabolite") {
  if (is.null(qc_res$plots)) return(invisible(NULL))
  rpt_info(rpt_explain("qc_density", noun))
  noun_lc <- tolower(noun)
  if (!is.null(qc_res$plots[["density_raw"]])) {
    safe_print_plot(qc_res$plots[["density_raw"]])
    figure_legend("Per-sample density of log2(raw intensities) before any normalization. Well-overlapping curves indicate consistent sample loading and acquisition.")
    render_commentary("density_raw")
  }
  ni_dens <- pre$info$normalization
  has_scaling_dens <- !is.null(ni_dens$scaling) && tolower(ni_dens$scaling) != "none"
  if (has_scaling_dens && !is.null(qc_res$plots[["density_transformed"]])) {
    safe_print_plot(qc_res$plots[["density_transformed"]])
    figure_legend("Per-sample density after the transform step. This is the matrix used for differential expression testing. Well-overlapping curves confirm the transform brought samples onto a comparable scale.")
  }
  if (!is.null(qc_res$plots[["density_norm"]])) {
    safe_print_plot(qc_res$plots[["density_norm"]])
    if (has_scaling_dens) {
      figure_legend(sprintf(
        "Per-sample density after full normalization (%s + %s). %s scaling standardizes each %s independently (mean=0, SD=1), so divergent per-sample curves reflect biological differences between groups. This matrix is used for PCA, heatmaps, and multivariate analyses (RF, PLS-DA).",
        ni_dens$transform %||% "", ni_dens$scaling %||% "",
        tools::toTitleCase(ni_dens$scaling %||% ""), noun_lc
      ))
    } else {
      figure_legend("Per-sample density after normalization. Well-aligned curves confirm effective normalization across samples.")
      render_commentary("density_normalized")
    }
  }
  invisible(NULL)
}

#' "## Boxplots" section body
render_qc_boxplots <- function(qc_res, pre, noun = "Metabolite") {
  if (is.null(qc_res$plots)) return(invisible(NULL))
  rpt_info(rpt_explain("qc_boxplots", noun))
  noun_lc <- tolower(noun)
  if (!is.null(qc_res$plots[["boxplot_raw"]])) {
    safe_print_plot(qc_res$plots[["boxplot_raw"]])
    figure_legend(sprintf("Per-sample boxplots of log2-transformed raw %s intensities before normalization. Log2 transformation is applied for visualization to make intensity distributions comparable across the dynamic range.", noun_lc))
    render_commentary("boxplot_raw")
  }
  # Transform-only boxplot when scaling is applied; otherwise the fully
  # normalized boxplot (identical when no scaling).
  ni_box <- pre$info$normalization
  has_scaling_box <- !is.null(ni_box$scaling) && tolower(ni_box$scaling) != "none"
  if (has_scaling_box && !is.null(qc_res$plots[["boxplot_transformed"]])) {
    safe_print_plot(qc_res$plots[["boxplot_transformed"]])
    figure_legend("Per-sample boxplots after the transform step. This is the matrix used for differential expression testing. Aligned medians confirm the transform effectively standardized sample distributions.")
  }
  if (!is.null(qc_res$plots[["boxplot"]])) {
    safe_print_plot(qc_res$plots[["boxplot"]])
    if (has_scaling_box) {
      figure_legend(sprintf(
        "Per-sample boxplots after full normalization (%s + %s). %s scaling standardizes each %s independently (mean=0, SD=1), so shifted medians between groups reflect biological differences. This matrix is used for PCA, heatmaps, and multivariate analyses (RF, PLS-DA).",
        ni_box$transform %||% "", ni_box$scaling %||% "",
        tools::toTitleCase(ni_box$scaling %||% ""), noun_lc
      ))
    } else {
      figure_legend("Per-sample boxplots after normalization. Comparable medians and spreads indicate successful normalization.")
      render_commentary("boxplot_normalized")
    }
  }
  invisible(NULL)
}

#' "## Heatmaps" section body: sample distance heatmap, tabs by QC subset.
#' (Correlation heatmap intentionally omitted after Apr 2026 reviewer feedback;
#' the pipeline still writes it to disk.) Paths are resolved with
#' rpt_resolve_paths() -- before 2026-09-25 file.exists() on the relative
#' paths failed and the heatmap never showed in either report.
render_qc_heatmaps <- function(qc_res, noun = "Metabolite", cid = "sample_distance_heatmap") {
  if (is.null(qc_res$files)) return(invisible(NULL))
  files  <- rpt_resolve_paths(qc_res$files)
  fnames <- basename(files)
  ok <- file.exists(files)
  # Lipidomics names: sample_distance_heatmap.png (all) / _noQC.png (no QC).
  # Metabolomics names: sample_distance_metab_heatmap_w_qc.png (all) /
  # sample_distance_metab_heatmap.png (no QC) -- the old report looked only for
  # the lipidomics names, so the metabolomics heatmap never showed either.
  dist_with <- files[ok & fnames %in% c("sample_distance_heatmap.png",
                                        "sample_distance_metab_heatmap_w_qc.png")]
  dist_no   <- files[ok & fnames %in% c("sample_distance_heatmap_noQC.png",
                                        "sample_distance_metab_heatmap.png")]

  hm_subsets <- list()
  if (length(dist_with) > 0) {
    hm_subsets[[length(hm_subsets) + 1]] <- list(
      tab  = if (length(dist_no) > 0) "With QC samples" else "All samples",
      path = dist_with[1], cid = cid)
  }
  if (length(dist_no) > 0) {
    hm_subsets[[length(hm_subsets) + 1]] <- list(
      tab = "Without QC samples", path = dist_no[1], cid = paste0(cid, "_noQC"))
  }
  if (length(hm_subsets) == 0) {
    cat("*No sample distance heatmap available.*\n\n")
    return(invisible(NULL))
  }
  rpt_info(rpt_explain("qc_heatmap", noun))
  for (sub in hm_subsets) {
    cat(sprintf("\n### %s\n\n", sub$tab))
    cat(sprintf("![Sample Distance Heatmap -- %s](%s){width=100%%}\n\n", sub$tab, sub$path))
    rpt_svg_link(sub$path)
    figure_legend(sprintf(
      "Sample distance heatmap based on Euclidean distances between normalized %s profiles (%s). Darker colors indicate larger distances (less similar samples).",
      tolower(noun), tolower(sub$tab)))
    render_commentary(sub$cid)
  }
  invisible(NULL)
}


# ==== Feature selection (RF + PLS-DA) ========================================
# Moved from report_metabolomics.Rmd (chunk feature-selection-sections).
# per_contrast = TRUE: rf_res / plsda_res are named lists ("All Groups" first,
# then one fit per contrast) -> one tab per entry; otherwise single objects.
render_feature_selection <- function(rf_res, plsda_res, per_contrast = FALSE,
                                     show = list(rf = TRUE, plsda = TRUE),
                                     domain_adj = "metabolomic") {
# render_rf_block/render_plsda_block are shared by both the single-fit
# (0/1 contrast, byte-identical to pre-existing behavior) and per-contrast
# rendering paths below. `header_fn(0)` gives the block's own heading depth,
# `header_fn(1)` gives its children's - both shift one level deeper when
# wrapped inside a per-contrast "## {contrast} {.tabset}" tab.
render_rf_block <- function(rf_obj, header_fn, add_commentary = FALSE) {
  if (is.null(rf_obj) || !show$rf) return(invisible(NULL))
  cat(sprintf("\n%s Random Forest {.tabset}\n\n", header_fn(0)))

  cat(sprintf("%s Importance Plot\n\n", header_fn(1)))
  if (!is.null(rf_obj$plots$rf_importance)) {
    safe_print_plot(rf_obj$plots$rf_importance)
    figure_legend("Random Forest variable importance plot showing the top features ranked by their contribution to classification accuracy. Higher Mean Decrease Accuracy indicates greater importance.")
    if (add_commentary) render_commentary("rf_importance")
  }

  cat(sprintf("\n\n%s Importance Table\n\n", header_fn(1)))
  if (!is.null(rf_obj$importance_df)) {
    imp_df <- rf_obj$importance_df
    sort_col <- if ("MeanDecreaseAccuracy" %in% names(imp_df)) "MeanDecreaseAccuracy" else "importance"
    imp_df <- imp_df[order(-imp_df[[sort_col]]), ]
    if ("Name" %in% names(imp_df)) {
      other_cols <- setdiff(names(imp_df), c("Name", "feature_id"))
      imp_df <- imp_df[, c("Name", other_cols, "feature_id")]
    }
    print(htmltools::tagList(make_dt(head(imp_df, 50), caption = "RF Feature Importance (top 50)")))
  }
  cat("\n\n")
}

render_plsda_block <- function(plsda_obj, header_fn, add_commentary = FALSE) {
  if (is.null(plsda_obj) || !show$plsda) return(invisible(NULL))
  cat(sprintf("\n%s PLS-DA {.tabset}\n\n", header_fn(0)))

  cat(sprintf("%s Scores Plot\n\n", header_fn(1)))
  if (!is.null(plsda_obj$plots$plsda_scores)) {
    safe_print_plot(plsda_obj$plots$plsda_scores)
    figure_legend(sprintf("PLS-DA scores plot showing sample separation along the first two latent variables. Clustering by group indicates good discriminatory power of the %s profiles.", domain_adj))
    if (add_commentary) render_commentary("plsda_scores")
  }

  cat(sprintf("\n\n%s VIP Plot\n\n", header_fn(1)))
  if (!is.null(plsda_obj$plots$plsda_vip)) {
    safe_print_plot(plsda_obj$plots$plsda_vip)
    figure_legend("PLS-DA Variable Importance in Projection (VIP) scores. Features with VIP > 1 are generally considered important for group discrimination.")
  }

  cat(sprintf("\n\n%s VIP Table\n\n", header_fn(1)))
  if (!is.null(plsda_obj$vip_df)) {
    vip_df <- plsda_obj$vip_df
    vip_col <- if ("VIP" %in% names(vip_df)) "VIP" else grep("^VIP", names(vip_df), value = TRUE)[1]
    vip_df <- vip_df[order(-vip_df[[vip_col]]), ]
    if ("Name" %in% names(vip_df)) {
      other_cols <- setdiff(names(vip_df), c("Name", "feature_id"))
      vip_df <- vip_df[, c("Name", other_cols, "feature_id")]
    }
    print(htmltools::tagList(make_dt(head(vip_df, 50), caption = "PLS-DA VIP Scores (top 50)")))
  }
  cat("\n\n")
  # Optional model-validation tabs (lipidomics computes them for the
  # all-groups fit in mod_lipidomics_qc_enhanced()).
  if (!is.null(plsda_obj$plots$plsda_cv)) {
    cat(sprintf("\n\n%s Cross-Validation\n\n", header_fn(1)))
    safe_print_plot(plsda_obj$plots$plsda_cv)
    figure_legend("PLS-DA cross-validation (mixOmics::perf): classification error rate by number of components. A low, stable error indicates a model that generalises beyond the training samples.")
    cat("\n\n")
  }
  if (!is.null(plsda_obj$plots$plsda_confusion)) {
    cat(sprintf("\n\n%s Confusion Matrix\n\n", header_fn(1)))
    safe_print_plot(plsda_obj$plots$plsda_confusion)
    figure_legend("PLS-DA confusion matrix (max.dist predictions): how many samples of each actual group were assigned to each predicted group.")
    cat("\n\n")
  }
}

if (isTRUE(per_contrast)) {
  ctr_names_fs <- union(names(rf_res), names(plsda_res))
  wrap_ctr_fs  <- length(ctr_names_fs) > 1
  hd_fs <- function(extra) strrep("#", 2L + (if (wrap_ctr_fs) 1L else 0L) + extra)

  for (ctr in ctr_names_fs) {
    if (wrap_ctr_fs) cat(sprintf("\n## %s {.tabset}\n\n", ctr))
    render_rf_block(rf_res[[ctr]], hd_fs)
    render_plsda_block(plsda_res[[ctr]], hd_fs)
  }
} else {
  hd_fs0 <- function(extra) strrep("#", 2L + extra)
  render_rf_block(rf_res, hd_fs0, add_commentary = TRUE)
  render_plsda_block(plsda_res, hd_fs0, add_commentary = TRUE)
}
  invisible(NULL)
}


# ==== Frame sections (Executive Summary, Parameters, Status, Methods) =========
# Moved from report_metabolomics.Rmd (base version) and shared with the
# lipidomics report. Domain-specific rows/cards are passed in by the caller.

#' Executive Summary panel
#'
#' Metric cards (samples, groups, features, [extra_cards_mid], contrasts,
#' DE at FDR-adjusted AND raw p, [extra_cards_end]), a one-line FDR
#' reconciliation, and the per-contrast DE breakdown. DE counts are
#' deduplicated across contrasts; the interactive cutoff panel later
#' live-updates the cards by id ("exec-de-count" / "exec-de-count-raw").
#'
#' @param extra_cards_mid,extra_cards_end list(list(value=, label=, color=)).
render_exec_summary <- function(de, contrasts, mode_cfg, n_samples, n_groups, n_features,
                                noun = "Metabolite", extra_cards_mid = list(),
                                extra_cards_end = list()) {
  nouns <- paste0(noun, "s"); nouns_lc <- tolower(nouns)
  card_list <- function(cards) for (cd in cards) {
    if (!is.null(cd$value) && !is.na(cd$value)) metric_card(cd$value, cd$label, color = cd$color %||% "#2c3e50")
  }
  cat("<div style='background: linear-gradient(135deg, #f8f9fa 0%, #e9ecef 100%); border: 1px solid #dee2e6; border-radius: 8px; padding: 20px 24px; margin: 10px 0 20px 0;'>\n")
  cat("<div style='display: flex; flex-wrap: wrap; gap: 16px; margin-bottom: 16px;'>\n")

  if (!is.na(n_samples)) metric_card(n_samples, "Samples")
  if (!is.na(n_groups)) metric_card(n_groups, "Groups")
  if (!is.na(n_features)) metric_card(format(n_features, big.mark = ","), nouns)
  card_list(extra_cards_mid)
  n_contrasts <- length(contrasts)
  if (n_contrasts > 0) metric_card(n_contrasts, "Contrasts")

  n_de_total <- NA   # FDR-adjusted count (deduplicated across contrasts)
  n_de_raw   <- NA   # raw-p count (deduplicated across contrasts)
  sdf <- de$summary_df
  padj_cut0 <- mode_cfg$de$p_cutoff %||% 0.05
  pval_cut0 <- mode_cfg$de$pval_cutoff %||% padj_cut0
  log2_lfc0 <- if (!is.null(mode_cfg$de$logfc_cutoff)) mode_cfg$de$logfc_cutoff
               else log2(mode_cfg$de$linear_fc_cutoff %||% 1.5)
  if (!is.null(sdf) && n_contrasts > 0) {
    raw_hit <- rep(FALSE, nrow(sdf)); fdr_hit <- rep(FALSE, nrow(sdf))
    for (ctr in contrasts) {
      cl <- rpt_contrast_label(sdf, ctr)
      pcol <- paste0("pvalue.", cl); qcol <- paste0("padj.", cl); fcol <- paste0("linearFC.", cl)
      if (all(c(pcol, qcol, fcol) %in% names(sdf))) {
        absl <- log2(abs(sdf[[fcol]]))   # |log2 fold-change|
        raw_hit <- raw_hit | (!is.na(sdf[[pcol]]) & sdf[[pcol]] <= pval_cut0 &
                              !is.na(absl) & absl >= log2_lfc0)
        fdr_hit <- fdr_hit | (!is.na(sdf[[qcol]]) & sdf[[qcol]] <= padj_cut0 &
                              !is.na(absl) & absl >= log2_lfc0)
      }
    }
    n_de_raw   <- sum(raw_hit, na.rm = TRUE)
    n_de_total <- sum(fdr_hit, na.rm = TRUE)
    metric_card(format(n_de_total, big.mark = ","), "DE (FDR-adj.)", color = "#c0392b",
                id = "exec-de-count")
    metric_card(format(n_de_raw,   big.mark = ","), "DE (raw p)", color = "#e67e22",
                id = "exec-de-count-raw")
  }
  card_list(extra_cards_end)
  cat("</div>\n")

  if (!is.na(n_de_raw) && !is.na(n_de_total)) {
    cat(sprintf(
      "<p style='margin:8px 0;color:#555;font-size:14px;'><strong>%s</strong> %s(s) at raw p &le; %s; <strong>%s</strong> remain after FDR correction (adj. p &le; %s), |FC| &ge; %s.</p>\n",
      format(n_de_raw, big.mark = ","), tolower(noun), pval_cut0,
      format(n_de_total, big.mark = ","), padj_cut0, round(2^log2_lfc0, 2)
    ))
  }

  # ---- DE breakdown per contrast (raw p, matching the cutoff panel default) ----
  if (n_contrasts > 0 && !is.null(sdf)) {
    cat("<div style='margin: 12px 0;'>\n")
    cat("<strong>Differential Expression per Contrast:</strong>\n<ul style='margin: 6px 0; padding-left: 20px;'>\n")
    for (ctr in contrasts) {
      ctr_tbl <- tryCatch(rpt_contrast_table(sdf, rpt_contrast_label(sdf, ctr)), error = function(e) NULL)
      if (!is.null(ctr_tbl)) {
        sig <- !is.na(ctr_tbl$P.Value) & ctr_tbl$P.Value <= padj_cut0 &
               !is.na(ctr_tbl$logFC) & abs(ctr_tbl$logFC) >= log2_lfc0
        n_up   <- sum(sig & ctr_tbl$logFC > 0, na.rm = TRUE)
        n_down <- sum(sig & ctr_tbl$logFC < 0, na.rm = TRUE)
        if (exists("cutoff_summary_span")) {
          cat(sprintf("<li><strong>%s</strong>: %s</li>\n",
                      ctr, cutoff_summary_span(ctr, n_up, n_down, nouns_lc)))
        } else {
          cat(sprintf("<li><strong>%s</strong>: %d DE %s (%d up, %d down)</li>\n",
                      ctr, n_up + n_down, nouns_lc, n_up, n_down))
        }
      }
    }
    cat("</ul>\n</div>\n")
  }
  cat("</div>\n")
  invisible(NULL)
}

#' Analysis Parameters -> Project table
rpt_params_project <- function(cfg) {
  proj <- data.frame(
    Parameter = c("Project Name", "Analyst", "Project Directory",
                  "Raw Data Path", "Output Path"),
    Value = c(
      cfg$project$name %||% "N/A",
      gsub("_", " ", cfg$project$analyst %||% "N/A"),
      cfg$project$dir %||% "N/A",
      cfg$paths$raw %||% "N/A",
      cfg$paths$out %||% "N/A"
    ),
    stringsAsFactors = FALSE
  )
  make_dt(proj, "Project Parameters")
}

#' Analysis Parameters -> Experimental Design (biological samples only)
rpt_params_design <- function(pre, cond_col, mode_cfg) {
  if (is.null(pre$meta) || !cond_col %in% colnames(pre$meta)) return(invisible(NULL))
  sample_col_design <- mode_cfg$effects$samples %||% "sample_id"
  design_tbl <- as.data.frame(table(biological_meta(pre$meta, cond_col, sample_col_design)[[cond_col]]))
  colnames(design_tbl) <- c("Group", "n (replicates)")
  make_dt(design_tbl, "Experimental Design")
}

#' Analysis Parameters -> Contrasts
rpt_params_contrasts <- function(contrasts) {
  if (is.null(contrasts) || length(contrasts) == 0) {
    cat("No contrasts defined.\n")
    return(invisible(NULL))
  }
  make_dt(data.frame(`#` = seq_along(contrasts), Contrast = contrasts,
                     stringsAsFactors = FALSE, check.names = FALSE), "Contrasts")
}

#' Module Status table from a named list: module label -> result object
#' (NULL = "Skipped"). Pass `de` separately-checked values as needed.
rpt_module_status <- function(modules) {
  make_dt(data.frame(
    Module = names(modules),
    Status = vapply(modules, function(x) if (isTRUE(x) || (!is.null(x) && !is.logical(x))) "Completed" else "Skipped",
                    character(1), USE.NAMES = FALSE),
    stringsAsFactors = FALSE
  ), "Module Status", pageLength = 10)
}

#' Methods -> Statistical Analysis text
render_methods_stats <- function(de_method, p_cut, lfc_cut, noun = "metabolite") {
  noun <- tolower(noun)
  test_desc <- switch(tolower(de_method %||% ""),
    "t_test"       = sprintf("Welch's t-tests (unequal variance) were performed for each %s.", noun),
    "t_test_equal" = sprintf("Student's t-tests (equal variance assumed, MetaboAnalyst convention) were performed for each %s.", noun),
    "wilcoxon"     = "Wilcoxon rank-sum tests were used as a non-parametric alternative for differential expression testing.",
    "limma"        = "Moderated t-tests were performed using the *limma* R/Bioconductor package, which applies empirical Bayes shrinkage of variance estimates to improve statistical power.",
    sprintf("Differential expression was assessed using the *%s* method.", de_method)
  )
  cat(test_desc, "\n\n")
  cat(sprintf(
    "Multiple testing correction was applied using the Benjamini-Hochberg procedure to control the false discovery rate (FDR). %ss were considered differentially expressed at adjusted p-value $\\leq$ %s and |linear fold change| $\\geq$ %s.\n\n",
    tools::toTitleCase(noun), p_cut, lfc_cut
  ))
  cat(sprintf(
    "All analyses were performed in R (version %s) using the multiomics-core pipeline.\n\n",
    paste(R.version$major, R.version$minor, sep = ".")
  ))
  invisible(NULL)
}

#' Image viewer: click any figure -> full-size overlay with "Open in new tab"
#' and "Download PNG" (the embedded PNG at its full resolution; figures are
#' saved at 150-300 dpi but shown shrunk to the page width). Esc / click
#' outside closes. Plain JS + CSS, no dependencies.
render_image_viewer <- function() {
  cat('
<style>
.main-container img:not(.no-zoom) { cursor: zoom-in; }
#rpt-img-viewer { display: none; position: fixed; inset: 0; z-index: 99999;
  background: rgba(20,20,20,0.88); overflow: auto; }
#rpt-img-viewer .bar { position: sticky; top: 0; display: flex; gap: 10px; justify-content: flex-end;
  padding: 10px 16px; background: rgba(20,20,20,0.95); }
#rpt-img-viewer .bar button { padding: 6px 14px; border: 1px solid #888; border-radius: 6px;
  background: #fff; color: #222; cursor: pointer; font-size: 13px; }
#rpt-img-viewer .wrap { padding: 10px 20px 40px; text-align: center; }
#rpt-img-viewer img { max-width: none; background: #fff; cursor: zoom-out; }
#rpt-img-viewer img.fit { max-width: 96vw; max-height: 86vh; }
</style>
<div id="rpt-img-viewer"><div class="bar">
  <span style="color:#ddd;font-size:12px;margin-right:auto;align-self:center;">Click the image to switch fit / full size &middot; Esc to close</span>
  <button id="rpt-iv-open">Open in new tab</button>
  <button id="rpt-iv-dl">Download PNG</button>
  <button id="rpt-iv-close">Close</button>
</div><div class="wrap"><img id="rpt-iv-img" class="fit no-zoom" alt=""></div></div>
<script>
(function() {
  var v = document.getElementById("rpt-img-viewer"), im = document.getElementById("rpt-iv-img"), n = 0;
  function blobUrl(src, cb) { fetch(src).then(function(r) { return r.blob(); })
    .then(function(b) { cb(URL.createObjectURL(b)); }); }
  function close() { v.style.display = "none"; document.body.style.overflow = ""; }
  document.addEventListener("click", function(e) {
    var t = e.target;
    if (t.tagName !== "IMG" || t.classList.contains("no-zoom") || t.closest("#rpt-img-viewer") ||
        !t.closest(".main-container") || t.naturalWidth < 300) return;
    im.src = t.src; im.className = "fit no-zoom"; n++;
    v.style.display = "block"; document.body.style.overflow = "hidden";
  });
  im.addEventListener("click", function() { im.classList.toggle("fit"); });
  v.addEventListener("click", function(e) { if (e.target === v || e.target.classList.contains("wrap")) close(); });
  document.getElementById("rpt-iv-close").onclick = close;
  document.addEventListener("keydown", function(e) { if (e.key === "Escape") close(); });
  document.getElementById("rpt-iv-open").onclick = function() { blobUrl(im.src, function(u) { window.open(u, "_blank"); }); };
  document.getElementById("rpt-iv-dl").onclick = function() {
    var sec = (document.querySelector(".tab-pane.active h2, .tab-pane.active h3") || {}).textContent || "figure";
    blobUrl(im.src, function(u) { var a = document.createElement("a"); a.href = u;
      a.download = sec.replace(/[^A-Za-z0-9]+/g, "_").replace(/^_|_$/g, "").slice(0, 60) + "_" + n + ".png";
      document.body.appendChild(a); a.click(); a.remove(); });
  };
})();
</script>
')
  invisible(NULL)
}

#' JS: redraw DT tables inside hidden tabs when the tab becomes visible
#' (also installs the click-to-enlarge image viewer)
render_dt_tab_fix <- function() {
  render_image_viewer()
  cat('
<script>
$(document).on("shown.bs.tab", function(e) {
  var pane = $($(e.target).attr("href"));
  pane.find(".datatables.html-widget").each(function() {
    var widget = HTMLWidgets.find("#" + this.id);
    if (widget && widget.table) {
      widget.table.columns.adjust().draw(false);
    }
  });
  // Plotly widgets drawn inside a hidden tab get width 0 and stay blank
  // (e.g. the interactive volcano) -- redraw them once the tab is visible.
  if (window.Plotly) {
    pane.find(".js-plotly-plot").each(function() {
      try { Plotly.Plots.resize(this); } catch (err) {}
    });
  }
});
$(document).ready(function() {
  setTimeout(function() {
    $(".datatables.html-widget").each(function() {
      var widget = HTMLWidgets.find("#" + this.id);
      if (widget && widget.table) {
        widget.table.columns.adjust().draw(false);
      }
    });
  }, 500);
});
</script>
')
  invisible(NULL)
}


# ==== Explanation boxes (2026-10-01, Ifat) ===================================

#' Collapsible "What is this?" box: closed by default, opens on click, so the
#' explanations are always there without cluttering the page. `body` is HTML.
rpt_info <- function(body, title = "What is this? How to read it") {
  cat(sprintf(paste0('\n<details class="rpt-info" style="margin:6px 0 14px;padding:6px 12px;',
                     'background:#f4f8fb;border-left:4px solid #2E86AB;border-radius:4px;">',
                     '<summary style="cursor:pointer;font-weight:600;color:#2E86AB;">&#9432; %s</summary>',
                     '<div style="margin-top:8px;font-size:0.95em;line-height:1.5;">%s</div></details>\n\n'),
              title, body))
  invisible()
}


# ==== Illustrations (inline SVG, 2026-10-01) =================================
# Schematic, not chemically exact: topology sketches of the lipid building
# blocks (after Ifat's "Lipids Annotations and Abbreviations" guide).

.svg_txt <- function(x, y, s, size = 11, col = "#333", anchor = "middle", bold = FALSE)
  sprintf('<text x="%s" y="%s" font-size="%s" fill="%s" text-anchor="%s"%s font-family="Segoe UI,Arial,sans-serif">%s</text>',
          x, y, size, col, anchor, if (bold) ' font-weight="bold"' else "", s)
.svg_chain <- function(x1, y, len = 150, col = "#E67E22", w = 4)
  sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="%s" stroke-width="%s" stroke-linecap="round"/>', x1, y, x1 + len, y, col, w)
.svg_head <- function(x, y, lab, r = 20, fill = "#4A90E2")
  paste0(sprintf('<circle cx="%s" cy="%s" r="%s" fill="%s" stroke="#2c5d8f" stroke-width="1.5"/>', x, y, r, fill),
         .svg_txt(x, y + 4, lab, 10, "#fff", bold = TRUE))
.svg_p <- function(x, y) paste0(sprintf('<circle cx="%s" cy="%s" r="11" fill="#D4A03A"/>', x, y), .svg_txt(x, y + 4, "P", 11, "#fff", bold = TRUE))
.svg_box <- function(x, y, w, h, lab, fill = "#9E9E9E", tcol = "#fff")
  paste0(sprintf('<rect x="%s" y="%s" width="%s" height="%s" rx="4" fill="%s" stroke="#555"/>', x, y, w, h, fill),
         .svg_txt(x + w / 2, y + h / 2 + 4, lab, 10, tcol, bold = TRUE))
.svg_bond <- function(x1, y1, x2, y2) sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#333" stroke-width="2"/>', x1, y1, x2, y2)
.svg_hex <- function(cx, cy, r = 13, fill = "#B39DDB") {
  a <- seq(0, 2 * pi, length.out = 7)[1:6] + pi / 6
  sprintf('<polygon points="%s" fill="%s" stroke="#5E35B1" stroke-width="1.2"/>',
          paste(sprintf("%.1f,%.1f", cx + r * cos(a), cy + r * sin(a)), collapse = " "), fill)
}

#' One schematic lipid structure as an SVG string (300 x 120)
rpt_svg_structure <- function(type) {
  b <- switch(type,
    glycerophospholipid = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 78, 60), .svg_p(90, 60), .svg_bond(101, 60, 120, 60),
      .svg_box(120, 35, 26, 50, "Gly"), .svg_chain(146, 45), .svg_chain(146, 75),
      .svg_txt(222, 37, "sn-1 acyl chain", 9), .svg_txt(222, 95, "sn-2 acyl chain", 9),
      .svg_txt(-26, 98, "head: choline / etn / ser / ino / gly", 8, anchor = "start")),
    lyso = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 78, 60), .svg_p(90, 60), .svg_bond(101, 60, 120, 60),
      .svg_box(120, 35, 26, 50, "Gly"), .svg_chain(146, 45), .svg_txt(160, 79, "OH", 10, "#c0392b", "start", TRUE),
      .svg_txt(222, 37, "one acyl chain", 9), .svg_txt(222, 95, "second chain removed (PLA2)", 9)),
    ether = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 78, 60), .svg_p(90, 60), .svg_bond(101, 60, 120, 60),
      .svg_box(120, 35, 26, 50, "Gly"), .svg_txt(149, 49, "O&#8211;CH&#8322;", 10, "#c0392b", "start", TRUE), .svg_chain(190, 45, 106),
      .svg_chain(146, 75), .svg_txt(225, 30, "sn-1 alkyl ether (O-)", 9, "#c0392b"),
      .svg_txt(222, 95, "sn-2 acyl chain", 9)),
    plasmalogen = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 78, 60), .svg_p(90, 60), .svg_bond(101, 60, 120, 60),
      .svg_box(120, 35, 26, 50, "Gly"), .svg_txt(149, 49, "O&#8211;CH=CH", 10, "#8e44ad", "start", TRUE), .svg_chain(222, 45, 74),
      .svg_chain(146, 75), .svg_txt(225, 30, "sn-1 vinyl ether (P-)", 9, "#8e44ad"),
      .svg_txt(222, 95, "sn-2 acyl chain (often PUFA)", 9)),
    cardiolipin = paste0(.svg_box(10, 45, 26, 30, "Gly", "#757575"), .svg_bond(36, 60, 48, 40), .svg_bond(36, 60, 48, 80),
      .svg_p(58, 36), .svg_p(58, 84), .svg_bond(69, 36, 90, 36), .svg_bond(69, 84, 90, 84),
      .svg_box(90, 22, 22, 28, "G"), .svg_box(90, 70, 22, 28, "G"),
      .svg_chain(112, 28, 120, w = 3.5), .svg_chain(112, 44, 120, w = 3.5), .svg_chain(112, 76, 120, w = 3.5), .svg_chain(112, 92, 120, w = 3.5),
      .svg_txt(272, 64, "4 acyl chains", 9)),
    sphingolipid = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 100, 60), .svg_box(100, 38, 60, 44, "sphingoid", "#B3D4EC", "#2c5d8f"),
      .svg_chain(160, 47, 135, "#7f8c8d"), .svg_txt(155, 79, "N", 10, "#2c5d8f", "start", TRUE), .svg_chain(166, 75, 129),
      .svg_txt(228, 33, "sphingoid base tail (18:1;O2 = d18:1)", 9), .svg_txt(228, 95, "N-acyl fatty chain", 9),
      .svg_txt(-26, 100, "head: P-choline (SM) / sugar (HexCer) / H (Cer)", 8, anchor = "start")),
    sphingoid_base = paste0(.svg_head(30, 60, "Head"), .svg_bond(50, 60, 100, 60), .svg_box(100, 38, 60, 44, "sphingoid", "#B3D4EC", "#2c5d8f"),
      .svg_chain(160, 47, 135, "#7f8c8d"), .svg_txt(166, 80, "NH2  (no N-acyl chain)", 9, "#2c5d8f", "start"),
      .svg_txt(-26, 100, "head: H (SPB) / P (S1P) / P-choline (LSM)", 8, anchor = "start")),
    glycerolipid = paste0(.svg_box(60, 25, 28, 70, "Gly"), .svg_chain(88, 35, 170), .svg_chain(88, 60, 170), .svg_chain(88, 85, 170),
      .svg_txt(175, 18, "1-3 acyl chains (MG / DG / TG)", 9), .svg_txt(175, 110, "no phosphate, no head group", 9)),
    glyceroglycolipid = paste0(.svg_hex(28, 60, 18), .svg_txt(28, 64, "sugar", 8, "#fff", bold = TRUE), .svg_bond(46, 60, 120, 60),
      .svg_box(120, 35, 26, 50, "Gly"), .svg_chain(146, 45), .svg_chain(146, 75),
      .svg_txt(222, 37, "two acyl chains", 9), .svg_txt(-26, 98, "galactose / sulfoquinovose", 8, anchor = "start")),
    sterol_ester = paste0(.svg_hex(40, 70), .svg_hex(62, 57), .svg_hex(62, 83), .svg_hex(84, 70),
      sprintf('<polygon points="96,58 112,63 112,77 96,82 90,70" fill="#B39DDB" stroke="#5E35B1" stroke-width="1.2"/>'),
      .svg_bond(112, 63, 130, 52), .svg_txt(22, 74, "O", 10, "#c0392b", "middle", TRUE), .svg_bond(18, 72, 8, 72),
      .svg_txt(70, 108, "sterol (e.g. cholesterol)", 9), .svg_chain(150, 40, 140), .svg_txt(150, 30, "ester-linked fatty acid (CE / SE)", 9, anchor = "start"),
      sprintf('<path d="M8,72 C 0,50 120,45 150,40" fill="none" stroke="#999" stroke-dasharray="3,3"/>')),
    fatty_acyl = paste0(.svg_box(30, 45, 60, 30, "COOH / X", "#E8A33D"), .svg_chain(90, 60, 190),
      .svg_txt(185, 48, "carbon chain C:D (e.g. FA 18:1)", 9), .svg_txt(60, 98, "X = carnitine (CAR), ethanolamine (NAE), alcohol (WE)", 8, anchor = "start")),
    other = .svg_txt(150, 60, "(see description)", 11, "#777"),
    .svg_txt(150, 60, type, 11, "#777"))
  sprintf('<svg viewBox="0 0 340 120" width="340" height="120" xmlns="http://www.w3.org/2000/svg" style="background:#fff"><g transform="translate(30,0)">%s</g></svg>', b)
}

#' Gallery of the backbone sketches (one figure)
rpt_svg_structure_gallery <- function() {
  items <- list(c("glycerophospholipid", "Glycerophospholipid (PC, PE, PS, PI, PG, PA)"),
                c("lyso", "Lyso-glycerophospholipid (LPC, LPE, ...)"),
                c("ether", "Ether lipid, plasmanyl (PC O-, PE O-)"),
                c("plasmalogen", "Plasmalogen, plasmenyl (PE P-, PC P-)"),
                c("cardiolipin", "Cardiolipin (CL)"),
                c("sphingolipid", "Sphingolipid (Cer, SM, HexCer, gangliosides)"),
                c("sphingoid_base", "Sphingoid base (SPB, S1P, LSM)"),
                c("glycerolipid", "Glycerolipid (MG, DG, TG)"),
                c("sterol_ester", "Sterol ester (CE / ChE, SE)"),
                c("glyceroglycolipid", "Glyceroglycolipid (MGDG, DGDG, SQDG)"),
                c("fatty_acyl", "Fatty acyl (FA, CAR, NAE, WE)"))
  cells <- vapply(items, function(it) sprintf(
    '<div style="border:1px solid #e3e3e3;border-radius:6px;padding:4px;background:#fff;text-align:center">%s<div style="font-size:12px;font-weight:600;color:#333">%s</div></div>',
    rpt_svg_structure(it[1]), it[2]), character(1))
  paste0('<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(350px,1fr));gap:10px;margin:8px 0 14px">',
         paste(cells, collapse = ""), "</div>")
}

#' How to read a volcano plot (schematic)
rpt_svg_volcano <- function() {
  pts <- c("60,150", "75,142", "90,155", "120,158", "150,160", "170,159", "200,157", "230,152", "255,145", "100,150",
           "185,150", "140,152", "215,148")
  up <- c("265,60", "280,85", "300,40", "275,110"); dn <- c("40,70", "25,95", "55,105")
  dots <- function(v, col) paste(vapply(strsplit(v, ","), function(p) sprintf('<circle cx="%s" cy="%s" r="4" fill="%s"/>', p[1], p[2], col), ""), collapse = "")
  sprintf(paste0('<svg viewBox="0 0 340 200" width="340" height="200" xmlns="http://www.w3.org/2000/svg" style="background:#fff">',
    '<line x1="20" y1="170" x2="330" y2="170" stroke="#333"/><line x1="160" y1="10" x2="160" y2="170" stroke="#bbb"/>',
    '<line x1="20" y1="125" x2="330" y2="125" stroke="#888" stroke-dasharray="4,3"/><line x1="105" y1="10" x2="105" y2="170" stroke="#888" stroke-dasharray="4,3"/>',
    '<line x1="215" y1="10" x2="215" y2="170" stroke="#888" stroke-dasharray="4,3"/>%s%s%s',
    .svg_txt(175, 192, "log2 fold change  (left: lower in group 1  |  right: higher)", 10),
    .svg_txt(270, 22, "UP", 11, "#c0392b", bold = TRUE), .svg_txt(50, 22, "DOWN", 11, "#2471a3", bold = TRUE),
    .svg_txt(160, 185, "0", 9), .svg_txt(325, 120, "p-value cutoff", 9, "#666", "end"),
    .svg_txt(105, 8, "-FC cut", 8, "#666"), .svg_txt(215, 8, "+FC cut", 8, "#666"),
    '<text x="12" y="100" font-size="10" fill="#333" transform="rotate(-90 12 100)" text-anchor="middle" font-family="Segoe UI,Arial,sans-serif">-log10 p  (higher = more significant)</text>',
    '</svg>'), dots(pts, "#bbbbbb"), dots(up, "#c0392b"), dots(dn, "#2471a3"))
}

#' Reaction ratio used by the pathway analysis (schematic)
rpt_svg_reaction <- function() {
  paste0('<svg viewBox="0 0 560 120" width="560" height="120" xmlns="http://www.w3.org/2000/svg" style="background:#fff">',
    '<defs><marker id="arr" markerWidth="10" markerHeight="10" refX="9" refY="5" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#333"/></marker></defs>',
    .svg_box(20, 30, 110, 44, "Reactant (PE)", "#5DADE2"), .svg_box(330, 30, 110, 44, "Product (PC)", "#58D68D"),
    '<line x1="132" y1="52" x2="326" y2="52" stroke="#333" stroke-width="2.5" marker-end="url(#arr)"/>',
    .svg_txt(229, 44, "enzyme (PEMT)", 11, "#333", bold = TRUE),
    .svg_txt(229, 70, "per sample: log2(product / reactant)", 10, "#555"),
    .svg_txt(500, 40, "Z > 0", 12, "#1e8449", bold = TRUE), .svg_txt(500, 56, "more product in", 9), .svg_txt(500, 68, "group 1: conversion", 9),
    .svg_txt(500, 80, "favoured (activated)", 9),
    .svg_txt(280, 108, "The ratio is compared between the two groups (limma) and the p-value is turned into a signed Z-score.", 10, "#555"),
    '</svg>')
}


# ==== Explanation texts (one place, 2026-10-01) ==============================

#' HTML body of an explanation box. `noun` = "Lipid" / "Metabolite".
rpt_explain <- function(key, noun = "Metabolite") {
  n <- tolower(noun); N <- noun
  gl <- if (n == "lipid") " Abbreviations: see the <a href='#lipid-nomenclature-guide'>Lipid Nomenclature Guide</a>." else ""
  switch(key,
  exec_summary = sprintf(paste0(
    "<p>Key numbers of the run: biological samples and groups analysed, %ss measured after cleaning / filtering, ",
    "and for each comparison the number of %ss that pass the significance cutoffs (raw p by default; adjusted p = FDR in the DE section). ",
    "These counts depend on the cutoffs -- the interactive panel at the top of the Differential Expression section shows how they change.</p>"), n, n),
  module_status = "<p>Which analysis modules ran in this report (<i>completed</i>) and which were switched off or had too few samples / groups (<i>not run</i>). A module that did not run simply has no section below.</p>",
  qc_pca = sprintf(paste0(
    "<p><b>Principal component analysis (PCA)</b> summarises all %ss of every sample into a few axes (principal components, PCs) that capture most of the variation. ",
    "Each point is one sample; samples that are close have similar overall profiles. The %% on each axis is the share of total variation it explains.</p>",
    "<ul><li><b>What to look for:</b> replicates of a group should cluster together; groups that separate along PC1 or PC2 differ in their overall profile. ",
    "QC / pool samples (if present) should sit tightly in the middle -- a spread-out QC cloud signals analytical drift.</li>",
    "<li>A single sample far away from all others is a possible outlier (check its boxplot / density).</li>",
    "<li><b>Tabs:</b> <i>Static</i> = PC1 vs PC2 and PC1 vs PC3; <i>With Sample Names</i> = the same with labels; <i>Interactive</i> = hover for names; ",
    "<i>With / Without QC samples</i> = whether QC pools are included in the PCA.</li>",
    "<li><i>Scree</i>, <i>Loadings</i> and <i>PERMANOVA</i> tabs say how much each PC explains, which %ss drive it, and whether the group difference is statistically significant.</li></ul>",
    "<p>PCA is unsupervised (it does not know the groups), so a group separation here is a strong sign of a real global difference.</p>"), n, n),
  qc_scree = "<p>Variance explained by each principal component (bars) and the cumulative total (line). If PC1 + PC2 explain a large share, the 2-D PCA plot is a faithful summary; if the variance is spread over many PCs, group differences may be hidden in later components.</p>",
  qc_loadings = sprintf("<p>Which %ss drive the PCA: each point is a %s placed by its contribution (loading) to PC1 and PC2. %ss far from the centre in the direction where a group lies in the score plot are higher in that group. The 20 strongest are labelled.</p>", n, n, N),
  qc_permanova = paste0(
    "<p><b>PERMANOVA</b> tests whether the overall profiles of the groups differ (the statistical counterpart of a separation seen in the PCA). ",
    "<b>R&sup2;</b> = fraction of the between-sample variation explained by the group factor; <b>p</b> from 999 permutations. ",
    "It is an omnibus test: it says that groups differ, not which ones.</p>",
    "<p>A significant result can also come from groups that differ only in their spread; the <i>dispersion</i> p-value (betadisper) checks that -- ",
    "if it is not significant, the result can be read as a difference in the group centres.</p>"),
  qc_density = sprintf(paste0("<p>One curve per sample: the distribution of its %s intensities (log2). <b>Raw</b> curves show differences in loading / instrument response between samples; ",
    "after <b>normalization</b> the curves should overlap closely. A sample whose curve stays shifted or has a different shape after normalization deserves a second look ",
    "(e.g. failed injection, much lower amount of material).</p>"), n),
  qc_boxplots = sprintf(paste0("<p>One box per sample: median (line), middle 50%% of the %s intensities (box) and range (whiskers), log2 scale. ",
    "Before normalization medians may differ (different sample amounts); after normalization they should be aligned. ",
    "With scaling (e.g. auto / Pareto) each %s is standardised separately, so remaining shifts between groups are biological.</p>"), n, n),
  qc_pool_cv = sprintf(paste0("<p>QC pool samples are injected repeatedly from the same mixture, so any variation between them is analytical, not biological. ",
    "For each %s the coefficient of variation (CV = SD / mean) across the pools is computed; the curve shows their distribution. ",
    "A median CV below 20%% is good, below 30%% acceptable for untargeted %somics; %ss with very high CV are measured less reliably.</p>"), n, n, n),
  qc_heatmap = sprintf(paste0("<p>Pairwise distance between all samples (Euclidean, normalised %s profiles), with hierarchical clustering. Dark = very different, light = similar. ",
    "Replicates of a group should form blocks along the diagonal; a sample that is dark against everything is a possible outlier.</p>"), n),
  de_overview = paste0(
    sprintf("<p><b>Differential expression (DE)</b> tests every %s separately for a difference between the two groups of each comparison (limma, moderated t-test, unless stated otherwise in Methods). ", n),
    "<b>log2FC</b> = log2 fold change (1 = twice as high in the first group, -1 = half); <b>p</b> = raw p-value; <b>adjusted p (FDR)</b> = Benjamini-Hochberg corrected for testing many ",
    sprintf("%ss at once -- use it when you want to limit false positives across the whole list.</p>", n),
    "<div style='display:flex;gap:16px;align-items:center;flex-wrap:wrap'>", rpt_svg_volcano(),
    sprintf("<div style='flex:1;min-width:260px'><p><b>Volcano plot:</b> each point is a %s; right = higher in the first group, left = lower; up = more significant. ", n),
    "The dashed lines are the cutoffs (fold change and p); coloured points pass both. <i>Static</i> plots exist for raw and adjusted p; <i>Interactive</i> lets you search and hover.</p>",
    "<p><b>Tables:</b> the top hits and the full results (with normalised values per sample) can be filtered and downloaded (CSV / Excel).</p>",
    "<p><b>Cutoff panel</b> (top of this section): change the p / fold-change cutoffs to see live how many features pass.</p></div></div>", gl),
  de_explorer = sprintf("<p>Type one or more %s names to see their values in every sample (box = group distribution, dots = samples). Useful to check a hit by eye: is the difference driven by all replicates or by one extreme sample?</p>", n),
  de_heatmaps = sprintf(paste0("<p>The top differentially expressed %ss of each comparison (by raw or adjusted p), one row per %s and one column per sample. ",
    "Values are z-scores per row (red = higher than that %s's average, blue = lower), so rows can be compared even though their intensities differ. ",
    "Rows and columns are clustered: samples of a group should group together, and %ss with similar behaviour sit next to each other.</p>%s"), n, n, n, n,
    if (n == "lipid") "<p><b>Lipid Families</b> tab: the same for lipid classes -- each value is the total of all lipids of that family in a sample (z-scored), showing whether whole families shift.</p>" else ""),
  clustering = sprintf("<p>Groups %ss with similar patterns across the samples / groups. <b>Hierarchical</b>: a tree of similarity; <b>Partition</b>: a fixed number of clusters with their mean profile per group (e.g. \"up in group B only\"); <b>Binary patterns</b>: %ss assigned to on/off patterns across groups. Clusters suggest co-regulated sets that can be interpreted together.</p>", n, n),
  fs = sprintf(paste0(
    "<p>Two multivariate methods that look at all %ss together to find those that best <i>distinguish</i> the groups (with several groups: one model for all groups and one per comparison).</p><ul>",
    "<li><b>Random Forest</b>: many decision trees vote on the group of each sample. <i>Mean Decrease Accuracy</i> = how much the classification gets worse when that %s is scrambled -- larger = more important. Robust to non-linear effects; no direction (up / down) is given.</li>",
    "<li><b>PLS-DA</b>: projects the samples onto components that separate the groups. <i>Scores</i> = samples in that space; <b>VIP</b> &gt; 1 = %s important for the separation. ",
    "PLS-DA always separates the groups somewhat because it is told the groups -- the <i>Cross-Validation</i> tab (error rate on left-out samples) and the <i>Confusion Matrix</i> show whether the separation is real.</li></ul>",
    "<p>Features found by RF, PLS-DA <b>and</b> DE are the most convincing candidates.</p>"), n, n, n),
  class_abundance = paste0("<p>Each panel is one lipid family: the sum of the sample-normalised intensities of all its lipids, per sample (bars = group mean &plusmn; SE, points = samples). ",
    "Brackets mark comparisons with p &lt; 0.05 (limma on log2 totals; table: raw p and FDR).</p>",
    "<p><b>Why no percentages?</b> Different lipid families respond differently in the mass spectrometer, so without class-specific internal standards their peak areas are not comparable ",
    "to each other -- a family is only compared with itself across groups.</p>", gl),
  class_correlation = "<p>Correlation (Pearson) between lipid families across the samples, each family as the log2 total of its lipids. Red = families that go up and down together (possible co-regulation or shared pathway, e.g. PC and PE), blue = opposite behaviour (e.g. a precursor and its product). Strong correlations within the same group of samples are more informative than those driven by the group difference.</p>",
  class_ora = "<p><b>Over-representation analysis:</b> are the lipids that changed in a comparison concentrated in some families more than expected by chance? For each family: how many of its lipids changed (Up or Down separately) vs how many would be expected from its size. One-sided Fisher's exact test, FDR within each comparison. A significant family means \"this family is specifically affected\", not just \"it contains many lipids\".</p>",
  chain_length = "<p>Length of the <b>individual fatty chains</b> (not the summed carbons of a lipid): SCFA &le; 5 C, MCFA 6-12 C, LCFA 13-21 C, VLCFA &ge; 22 C. Each chain contributes the intensity of its lipid; sphingoid bases are excluded. The <i>Carbon number</i> tab shows exact chain lengths (C16, C18, ...), which reveals shifts such as elongation (more C20-C22) that the categories can hide.</p>",
  chain_profiles = "<p>For each lipid family, which fatty chains its lipids carry (summed intensity of the lipids carrying each chain). Shows <i>which chains</i> drive a change within a family -- e.g. a PC increase carried only by 20:4-containing species points to arachidonic-acid remodelling.</p>",
  biomarker = "<p>How well each single lipid separates the two groups of a comparison: <b>AUC</b> (0.5 = no separation, 1 = complete separation, no overlap), <b>Cohen's d</b> (difference of means in pooled-SD units; |d| &gt; 0.8 = large), log2FC, p and FDR. Candidates are ranked by AUC, then |d|. With small groups AUC = 1 is common -- each tab states how many lipids separate perfectly vs how many would by chance. Biomarker candidates always need validation in an independent cohort.</p>",
  "")
}

#' Lipid Nomenclature Guide section body (glossary table + structures + syntax)
render_lipid_glossary <- function(pre = NULL) {
  f <- NA_character_
  d <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  for (i in 1:6) { cand <- file.path(d, "resources", "lipidomics", "lipid_class_glossary.tsv")
                   if (file.exists(cand)) { f <- cand; break }; d <- dirname(d) }
  cat("Lipid classes, their abbreviations in **LipidSearch** (Thermo Fisher) and in **LIPID MAPS shorthand** (the names used in this report), what they are, and how their names are built. Based on the BCF *Lipid Annotation Guide* (LipidSearch 5.0 sub-class reference sheet) and Liebisch et al. 2020 (*J Lipid Res* 61:1539).\n\n")
  cat("## Symbols\n\n")
  cat("What the shapes in the sketches stand for.\n\n")
  cat(rpt_svg_legend_html(), "\n\n")
  cat("## Backbone structures\n\n")
  cat("Schematic topology sketches (not chemically exact) of the building blocks shared by each group of lipids. The symbols are explained in the *Symbols* tab.\n\n")
  cat(rpt_svg_structure_gallery(), "\n\n")
  cat("## Ether vs plasmalogen\n\n")
  cat("Glycerophospholipids normally carry both chains as esters. In ether lipids the sn-1 chain is bound through an ether oxygen instead -- as a saturated alkyl ether (**O-**, plasmanyl) or as a vinyl ether with a double bond right next to the oxygen (**P-**, plasmalogen). This one bond changes chemistry and function.\n\n")
  cat(rpt_svg_ether_types(), "\n\n")
  cat(rpt_ether_vs_plasmalogen_html(), "\n\n")
  cat("## Sphingoid bases (m / d / t)\n\n")
  cat(rpt_svg_sphingoid_bases(), "\n\n")
  cat(rpt_sphingoid_html(), "\n\n")
  cat("## Head groups\n\n")
  cat(rpt_head_groups_html(), "\n\n")
  cat("## Annotation syntax\n\n")
  cat(paste0(
    "<table class='table table-condensed' style='width:auto;font-size:0.92em'><thead><tr><th>Meaning</th><th>LipidSearch</th><th>LIPID MAPS shorthand (this report)</th></tr></thead><tbody>",
    "<tr><td>Species with known sn-positions</td><td>PC(16:0/18:1)</td><td>PC 16:0/18:1</td></tr>",
    "<tr><td>Chains known, positions not (typical MS result)</td><td>PC(16:0_18:1)</td><td>PC 16:0_18:1</td></tr>",
    "<tr><td>Only the sum of all chains (C:DB)</td><td>PC(34:1)</td><td>PC 34:1</td></tr>",
    "<tr><td>C:DB = carbon atoms : double bonds of a chain</td><td colspan='2'>18:1 = 18 carbons, 1 C=C double bond (e.g. oleic acid); 16:0 = saturated (palmitic acid)</td></tr>",
    "<tr><td>Sphingoid base, 2 OH (sphingosine)</td><td>Cer(d18:1/24:0)</td><td>Cer 18:1;O2/24:0</td></tr>",
    "<tr><td>Sphingoid base, 3 OH (phytosphingosine) / 1 OH (1-deoxy)</td><td>t18:0 / m18:0</td><td>18:0;O3 / 18:0;O1</td></tr>",
    "<tr><td>Dihydro base (sphinganine, no C=C)</td><td>Cer(d18:0/16:0)</td><td>Cer 18:0;O2/16:0 (dhCer)</td></tr>",
    "<tr><td>Ether (alkyl) chain at sn-1</td><td>PC(O-16:0/18:1)</td><td>PC O-16:0/18:1</td></tr>",
    "<tr><td>Plasmalogen (vinyl ether, alkenyl) at sn-1</td><td>PE(P-18:0/22:6)</td><td>PE P-18:0/22:6 (isobaric with PE O-18:1/22:6)</td></tr>",
    "<tr><td>Oxidised chain terminus: aldehyde / carboxylic acid</td><td>9:0(CHO) / 9:0(COOH)</td><td>written with the oxidation suffix of the chain (truncated oxidised lipids, e.g. lipid peroxidation)</td></tr>",
    "<tr><td>Cholesteryl ester</td><td>ChE(18:1)</td><td>CE 18:1 (= SE 27:1/18:1)</td></tr>",
    "<tr><td>Free cholesterol</td><td>-</td><td>ST 27:1;O &nbsp;(<b>caution:</b> LipidSearch ST = sulfatide)</td></tr>",
    "</tbody></table>\n\n"))
  cat("## Lipid classes\n\n")
  if (is.na(f)) { cat("*Glossary file resources/lipidomics/lipid_class_glossary.tsv not found.*\n\n"); return(invisible()) }
  g <- utils::read.delim(f, stringsAsFactors = FALSE, fileEncoding = "UTF-8", check.names = FALSE)
  if (!is.null(pre$row_data$lipid_class)) {
    tab <- table(as.character(pre$row_data$lipid_class))
    key <- sub("[ (].*$", "", g$shorthand)
    g$in_this_data <- vapply(seq_len(nrow(g)), function(i) {
      k <- unique(c(key[i], g$lipidsearch[i])); k <- k[k %in% names(tab)]
      if (length(k)) paste0(sum(tab[k]), " lipids") else ""
    }, character(1))
  }
  g$structure <- NULL
  names(g) <- sub("^lipidsearch$", "LipidSearch", sub("^shorthand$", "LIPID MAPS shorthand", sub("^full_name$", "Full name", names(g))))
  cat("*in_this_data* = number of lipids of that class measured in this data set. Use the search box (e.g. a LipidSearch or shorthand abbreviation).\n\n")
  print(htmltools::tagList(make_dt(g, caption = "Lipid classes and abbreviations", pageLength = 25)))
  cat("\n\n")
  invisible()
}

#' Link to the guide (top of the lipid report)
rpt_glossary_link <- function() {
  cat("<div style='margin:6px 0 14px;padding:8px 12px;background:#fdf6e3;border-left:4px solid #E67E22;border-radius:4px'>&#128214; <b>New to lipid names?</b> The <a href='#lipid-nomenclature-guide'>Lipid Nomenclature Guide</a> (end of the report) explains every lipid class, the LipidSearch vs LIPID MAPS abbreviations and the backbone structures. Throughout the report, the <span style='color:#2E86AB;font-weight:600'>&#9432; What is this?</span> boxes explain each analysis -- click to open.</div>\n\n")
}


# ==== Nomenclature guide v2 (2026-10-01, Ifat) ===============================

.svg_wrap <- function(w, h, body)
  sprintf('<svg viewBox="0 0 %s %s" width="%s" height="%s" xmlns="http://www.w3.org/2000/svg" style="background:#fff">%s</svg>', w, h, w, h, body)
.svg_zig <- function(x0, y0, n, dx = 16, dy = 9, col = "#E67E22", w = 2.5) {
  x <- x0 + (0:n) * dx; y <- y0 + ifelse((0:n) %% 2 == 0, 0, dy)
  sprintf('<polyline fill="none" stroke="%s" stroke-width="%s" points="%s"/>', col, w, paste(x, y, sep = ",", collapse = " "))
}

#' Symbol legend of the sketches
rpt_svg_legend_html <- function() {
  it <- list(
    c(.svg_wrap(70, 44, .svg_head(35, 22, "Head")), "<b>Head group</b> -- the polar part that faces the water (choline, ethanolamine, serine, inositol, glycerol, sugar, ...). It defines the lipid class (PC, PE, PS, ...). See the <i>Head groups</i> tab."),
    c(.svg_wrap(70, 44, .svg_p(35, 22)), "<b>Phosphate</b> (&minus;PO<sub>4</sub>&minus;) -- links the head group to the backbone in all <i>phospho</i>lipids (PC, PE, SM, ...); carries a negative charge."),
    c(.svg_wrap(70, 44, .svg_box(22, 4, 26, 36, "Gly")), "<b>Glycerol backbone</b> -- a 3-carbon alcohol; its positions <i>sn-1</i>, <i>sn-2</i> and <i>sn-3</i> carry the fatty chains and the phosphate / head group (glycerolipids and glycerophospholipids)."),
    c(.svg_wrap(70, 44, .svg_box(8, 6, 54, 32, "sphingoid", "#B3D4EC", "#2c5d8f")), "<b>Sphingoid base</b> -- an amino-alcohol backbone (e.g. sphingosine) that already contains its own long hydrocarbon tail (grey line); the fatty acid is attached to its nitrogen (N-acyl). Backbone of all sphingolipids."),
    c(.svg_wrap(70, 44, .svg_chain(6, 22, 58)), "<b>Fatty acyl chain</b> -- written C:DB (e.g. 18:1 = 18 carbons, 1 double bond); attached by an ester bond (or an amide bond in sphingolipids)."),
    c(.svg_wrap(70, 44, .svg_chain(6, 22, 58, "#7f8c8d")), "<b>Sphingoid-base tail</b> -- the hydrocarbon chain that belongs to the sphingoid base itself (not a separate fatty acid)."),
    c(.svg_wrap(70, 44, paste0(.svg_txt(14, 27, "O-", 12, "#c0392b", bold = TRUE), .svg_chain(26, 22, 40))), "<b>Ether bond</b> at sn-1 (O- alkyl or P- vinyl ether) instead of the usual ester bond -- see <i>Ether vs plasmalogen</i>."),
    c(.svg_wrap(70, 44, .svg_hex(35, 22, 15)), "<b>Sugar</b> -- glucose / galactose (HexCer), several sugars (Hex2Cer, Hex3Cer) or sugar + sialic acid (gangliosides); in plants galactose / sulfoquinovose (MGDG, SQDG)."),
    c(.svg_wrap(70, 44, paste0(.svg_hex(22, 24, 9), .svg_hex(37, 16, 9), .svg_hex(52, 24, 9))), "<b>Sterol ring system</b> -- the four fused rings of cholesterol and other sterols (free: ST; esterified to a fatty acid: CE / SE)."))
  rows <- vapply(it, function(x) sprintf("<tr><td style='width:80px;vertical-align:middle'>%s</td><td style='vertical-align:middle'>%s</td></tr>", x[1], x[2]), character(1))
  paste0("<table class='table table-condensed' style='max-width:900px'><tbody>", paste(rows, collapse = ""), "</tbody></table>")
}

#' sn-1 linkage: ester vs ether (O-) vs vinyl ether (P-)
rpt_svg_ether_types <- function() {
  row <- function(y, title, bond_svg, ex, col) paste0(
    .svg_txt(10, y - 18, title, 12, col, "start", TRUE),
    .svg_head(30, y + 8, "Head", r = 16), .svg_bond(46, y + 8, 62, y + 8), .svg_p(72, y + 8), .svg_bond(83, y + 8, 98, y + 8),
    .svg_box(98, y - 10, 24, 44, "Gly"),
    bond_svg, .svg_zig(244, y - 6, 13), .svg_chain(122, y + 26, 330, w = 3.5),
    .svg_txt(470, y + 30, "sn-2 acyl", 9, "#555", "start"), .svg_txt(475, y - 6, ex, 10, "#333", "start"))
  .svg_wrap(640, 330, paste0(
    row(30, "Diacyl (ester) -- the usual form", sprintf('<text x="126" y="%s" font-size="13" fill="#2c3e50" font-weight="bold" font-family="Segoe UI,Arial,sans-serif">&#8211;O&#8211;C(=O)&#8211;CH&#8322;&#8211;</text>', 33), "PC 16:0/18:1", "#2c3e50"),
    row(140, "Ether / plasmanyl  (O-)", sprintf('<text x="126" y="%s" font-size="13" fill="#c0392b" font-weight="bold" font-family="Segoe UI,Arial,sans-serif">&#8211;O&#8211;CH&#8322;&#8211;CH&#8322;&#8211;</text>', 143), "PC O-16:0/18:1", "#c0392b"),
    row(250, "Plasmalogen / plasmenyl  (P-)", paste0(sprintf('<text x="126" y="%s" font-size="13" fill="#8e44ad" font-weight="bold" font-family="Segoe UI,Arial,sans-serif">&#8211;O&#8211;CH=CH&#8211;</text>', 253),
      .svg_txt(130, 270, "vinyl-ether double bond (cis), next to the oxygen", 9, "#8e44ad", "start")), "PE P-18:0/22:6", "#8e44ad")))
}

#' Plasmanyl vs plasmalogen: functions (HTML table)
rpt_ether_vs_plasmalogen_html <- function() paste0(
  "<table class='table table-condensed table-bordered' style='max-width:1000px;font-size:0.93em'><thead><tr><th></th><th>Ether lipid, plasmanyl (O-)</th><th>Plasmalogen, plasmenyl (P-)</th></tr></thead><tbody>",
  "<tr><td><b>sn-1 bond</b></td><td>alkyl ether: O&#8211;CH<sub>2</sub>&#8211;</td><td>vinyl ether: O&#8211;CH=CH&#8211; (cis double bond next to the oxygen)</td></tr>",
  "<tr><td><b>Synthesis</b></td><td>starts in peroxisomes (GNPAT, AGPS form the ether bond), completed in the ER</td><td>made from plasmanyl-PE by the desaturase PEDS1 (TMEM189) in the ER; P-PC mostly by head-group exchange from P-PE</td></tr>",
  "<tr><td><b>Main classes</b></td><td>PC O- (incl. PAF), PE O-, alkyl-DG (O-DG)</td><td>mainly PE P- (brain, myelin, kidney, immune cells); PC P- in heart and skeletal muscle</td></tr>",
  "<tr><td><b>Functions</b></td><td>precursors of plasmalogens; source of <b>PAF</b> (PC O-16:0/2:0), a potent platelet / inflammatory mediator; chemically stable bond</td>",
  "<td>the vinyl-ether bond reacts with reactive oxygen species first -- a <b>sacrificial antioxidant</b> that protects other lipids; favours curved (non-lamellar) membranes -> membrane fusion, vesicle trafficking, lipid rafts; sn-2 is rich in PUFA (AA, DHA) -> reservoir of signalling precursors</td></tr>",
  "<tr><td><b>Disease links</b></td><td>altered ether-lipid levels in cancer and metabolic disease</td><td>deficient in peroxisomal disorders (Zellweger spectrum, rhizomelic chondrodysplasia punctata); lowered in Alzheimer's disease and in oxidative stress</td></tr>",
  "<tr><td><b>Mass spectrometry</b></td><td colspan='2'>a P- species is <b>isobaric</b> with the O- species having one more double bond (PE P-18:0/22:6 = PE O-18:1/22:6 by mass); the software assigns O- or P- by rules / fragments -- confirmation may need other methods.</td></tr>",
  "</tbody></table>")

#' Sphingoid bases with 1, 2 or 3 hydroxyl groups (m / d / t)
rpt_svg_sphingoid_bases <- function() {
  one <- function(x0, title, sub, c1_lab, c4_oh, db45) {
    xs <- x0 + c(0, 26, 52, 78, 104, 130); ys <- c(70, 84, 70, 84, 70, 84)
    pts <- paste(xs, ys, sep = ",", collapse = " ")
    paste0(.svg_txt(x0 + 75, 18, title, 12, "#2c3e50", bold = TRUE), .svg_txt(x0 + 75, 33, sub, 9, "#555"),
      sprintf('<polyline fill="none" stroke="#2c3e50" stroke-width="2.4" points="%s"/>', pts),
      .svg_chain(xs[6], 84, 60, "#7f8c8d", 3),
      if (db45) sprintf('<line x1="%s" y1="%s" x2="%s" y2="%s" stroke="#c0392b" stroke-width="2.4"/>', xs[4] + 3, ys[4] - 6, xs[5] + 1, ys[5] - 4) else "",
      .svg_txt(xs[1] - 4, 62, c1_lab, 11, if (grepl("HO", c1_lab)) "#c0392b" else "#7f8c8d", "end", TRUE),
      .svg_txt(xs[1], 98, "C1", 8, "#888"), .svg_txt(xs[2], 112, "C2", 8, "#888"), .svg_txt(xs[3], 98, "C3", 8, "#888"), .svg_txt(xs[4], 112, "C4", 8, "#888"),
      .svg_bond(xs[2], ys[2], xs[2], 122), .svg_txt(xs[2] + 4, 136, "NH&#8211;fatty acyl", 10, "#2c5d8f", "middle", TRUE),
      .svg_bond(xs[3], ys[3], xs[3], 50), .svg_txt(xs[3], 46, "OH", 11, "#c0392b", bold = TRUE),
      if (c4_oh) paste0(.svg_bond(xs[4], ys[4], xs[4] + 14, 104), .svg_txt(xs[4] + 26, 112, "OH", 11, "#c0392b", bold = TRUE)) else "")
  }
  .svg_wrap(740, 150, paste0(
    one(40, "m  (;O1)  1-deoxy", "1 OH, e.g. m18:0 / 18:0;O1", "H3C", FALSE, FALSE),
    one(290, "d  (;O2)  sphingosine", "2 OH, e.g. d18:1 / 18:1;O2", "HO&#8211;", FALSE, TRUE),
    one(540, "t  (;O3)  phytosphingosine", "3 OH, e.g. t18:0 / 18:0;O3", "HO&#8211;", TRUE, FALSE)))
}

rpt_sphingoid_html <- function() paste0(
  "<p>The letter before the sphingoid base (LipidSearch) or the ;O number (LIPID MAPS) gives its number of <b>hydroxyl (OH) groups</b>; the number after it its carbons and double bonds (d18:1 = 18 carbons, 1 double bond). ",
  "The <b>OH at C1</b> is where the head group is attached (phosphocholine &rarr; SM, sugar &rarr; HexCer, phosphate &rarr; S1P / CerP); the fatty acid is bound to the nitrogen at C2.</p><ul>",
  "<li><b>m / ;O1 -- 1-deoxy bases.</b> No OH at C1 (CH<sub>3</sub> instead), formed when serine palmitoyltransferase (SPT) uses <i>alanine</i> instead of serine. Without C1-OH they cannot get a head group and cannot be degraded by the normal route (no phosphorylation to S1P &rarr; S1P lyase), so they accumulate; toxic to neurons and beta cells (hereditary sensory neuropathy HSAN1, type 2 diabetes).</li>",
  "<li><b>d / ;O2 -- the standard base.</b> OH at C1 and C3. <b>d18:1 = sphingosine</b>, with the C4=C5 <i>trans</i> double bond introduced by the desaturase DEGS1; <b>d18:0 = sphinganine</b> (dihydro, dh-), the precursor in de novo synthesis (dhCer &rarr; Cer). Most mammalian ceramides and SM.</li>",
  "<li><b>t / ;O3 -- phytosphingosine.</b> An extra OH at C4 (added by DEGS2 / the C4-hydroxylase). Typical of plants and yeast; in mammals in skin (barrier ceramides), small intestine and kidney. The additional OH adds hydrogen bonds -> more ordered, tightly packed membranes (e.g. the skin water barrier).</li></ul>")

#' Head groups: sketch + charge + classes + function
rpt_head_groups_html <- function() {
  hg <- list(
    c("Cho", "#4A90E2", "Choline", "&#8211;CH<sub>2</sub>CH<sub>2</sub>N<sup>+</sup>(CH<sub>3</sub>)<sub>3</sub>", "zwitterion (net 0)", "PC, LPC, PC O-/P-, PAF; SM (as phosphocholine)",
      "PC is the most abundant membrane phospholipid: its large head and cylindrical shape form flat bilayers, mainly in the outer leaflet. LPC (one chain) is a detergent-like signalling lipid and a marker of PLA2 activity."),
    c("Etn", "#5DADE2", "Ethanolamine", "&#8211;CH<sub>2</sub>CH<sub>2</sub>NH<sub>3</sub><sup>+</sup>", "zwitterion (net 0)", "PE, LPE, PE O-/P- (most plasmalogens)",
      "A small head gives PE a cone shape that bends membranes (fusion, fission, autophagy); enriched in the inner leaflet and in mitochondria. Methylation of PE (PEMT) yields PC in the liver."),
    c("Ser", "#E74C3C", "Serine", "&#8211;CH<sub>2</sub>CH(NH<sub>3</sub><sup>+</sup>)COO<sup>&minus;</sup>", "negative (net &minus;1)", "PS, LPS",
      "Kept in the inner leaflet; when exposed on the cell surface PS is the 'eat-me' signal of apoptotic cells and activates blood coagulation. Recruits signalling proteins (e.g. PKC) to membranes."),
    c("Ins", "#8E44AD", "Inositol", "myo-inositol ring (6 OH)", "negative (net &minus;1)", "PI, LPI, PIP, PIP2, PIP3",
      "Phosphorylation of the ring at positions 3, 4, 5 creates the phosphoinositides that label organelles and drive signalling (PI3K &rarr; AKT; PLC cuts PIP2 into the messengers DG and IP3)."),
    c("Gro", "#27AE60", "Glycerol", "&#8211;CH<sub>2</sub>CH(OH)CH<sub>2</sub>OH", "negative (net &minus;1)", "PG, LPG; precursor of CL, BMP",
      "PG is the precursor of cardiolipin (the mitochondrial inner-membrane lipid, four chains) and of BMP in late endosomes; abundant in bacteria and in lung surfactant."),
    c("H", "#95A5A6", "None (H)", "phosphate only", "negative", "PA, LPA",
      "PA is the simplest phospholipid and the branch point for all others (via CDP-DAG or DG). Its small, charged head makes it a signalling lipid (mTOR, PLD pathway) and a curvature promoter; LPA is a growth-factor-like signal (LPA receptors)."),
    c("PCh", "#2E86C1", "Phosphocholine on ceramide", "Cer&#8211;O&#8211;P&#8211;choline", "zwitterion (net 0)", "SM, LSM",
      "Sphingomyelin packs tightly with cholesterol into ordered domains (lipid rafts) and is a major lipid of myelin; sphingomyelinases release ceramide, a stress / apoptosis signal."),
    c("Hex", "#B39DDB", "Sugar(s)", "glucose / galactose (+ more sugars)", "neutral", "HexCer (GlcCer, GalCer), Hex2Cer (LacCer), Hex3Cer; SHexCer (sulfatide, negative)",
      "GlcCer is the precursor of complex glycosphingolipids; GalCer and sulfatide are major myelin lipids. Glycolipids face the outside of the cell and act in cell recognition."),
    c("Sia", "#D35400", "Sugars + sialic acid", "glycan with 1-4 sialic acids", "negative", "Gangliosides GM (1 sialic acid), GD (2), GT (3), GQ (4)",
      "Abundant in neurons; act as receptors (e.g. GM1 for cholera toxin) and modulators of growth-factor signalling. Defective degradation causes storage diseases (Tay-Sachs: GM2)."),
    c("P", "#D4A03A", "Phosphate on a sphingoid", "&#8211;PO<sub>4</sub><sup>2&minus;</sup>", "negative", "S1P (SPBP), CerP (Cer1P)",
      "S1P is a potent extracellular signal (S1P receptors: immune-cell trafficking, vascular barrier); CerP activates cytosolic PLA2 and inflammation."),
    c("Car", "#16A085", "Carnitine", "&#8211;O&#8211;carnitine (ester)", "zwitterion", "CAR (acylcarnitines)",
      "Shuttles long-chain fatty acids into mitochondria for beta-oxidation (CPT1 / CPT2); acylcarnitine levels reflect fatty-acid oxidation and mitochondrial function."),
    c("&#8211;", "#BDC3C7", "No polar head", "&#8211;", "neutral", "TG, DG, MG, CE / SE, WE",
      "Neutral lipids: TG and CE are stored in lipid droplets as energy and cholesterol reserves; DG is also a second messenger that activates PKC."))
  cards <- vapply(hg, function(x) sprintf(paste0(
    "<div style='border:1px solid #e3e3e3;border-radius:6px;padding:8px 10px;background:#fff;display:flex;gap:10px'>",
    "<div>%s</div><div style='font-size:0.92em'><div style='font-weight:700;font-size:1.05em'>%s</div>",
    "<div style='color:#555'>%s &nbsp;&middot;&nbsp; <i>%s</i></div><div><b>Classes:</b> %s</div><div style='margin-top:4px'>%s</div></div></div>"),
    .svg_wrap(56, 56, .svg_head(28, 28, x[1], r = 25, fill = x[2])), x[3], x[4], x[5], x[6], x[7]), character(1))
  paste0("<p>The head group sits on the phosphate (glycerophospholipids, SM) or directly on the backbone (sugars, carnitine), faces the water and sets the class, charge and shape of the lipid -- and so its place in the membrane and its function.</p>",
         "<div style='display:grid;grid-template-columns:repeat(auto-fill,minmax(420px,1fr));gap:10px'>", paste(cards, collapse = ""), "</div>")
}
