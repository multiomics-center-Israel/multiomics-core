# R/modules/lipidomics/01_mod_rt_model.R
#
# Retention-time model check for the lipidomics QC-only run (2026-10-08):
#   mod_lipid_rt_model()        -- parse the raw lipid table, fit RT per family
#   mod_lipid_rt_model_files()  -- table + data file without the automatic flags
#   lipid_rt_widget_html()      -- interactive viewer for the QC review report
#
# Model and flagging rules: R/domain/lipidomics/01d_rt_model.R. The viewer lets
# the user inspect every family, mark / unmark lipids and download the data file
# without the marked lipids (it becomes the input of the full run).
#
# Config (all optional), modes$lipidomics$qc$rt_model:
#   enabled: true | false          (default true in the QC-only run)
#   tolerance_min: 0.4             minimal deviation (min) to flag
#   k: 3                           ... and k robust SDs
#   min_family_size: 5             smaller families are shown, not modelled
#   by_polarity: true              fit each family per polarity
#   rt_column / polarity_column    override auto-detection


#' @return NULL (disabled / no RT column) or list(model, data, data_file, has_src)
mod_lipid_rt_model <- function(inputs, config) {
    cfg <- config$modes$lipidomics
    rtc <- cfg$qc$rt_model %||% list()
    if (identical(rtc$enabled, FALSE)) return(NULL)
    format <- inputs$format %||% cfg$input$format %||% "lipidsearch"
    parsed <- tryCatch(
        switch(format,
               lipidsearch    = parse_lipidsearch(inputs$data, cfg, inputs$metadata),
               translated_csv = parse_translated_csv(inputs$data, cfg, inputs$metadata),
               processed_wide = parse_lipid_processed_wide(inputs$data, cfg, inputs$metadata),
               NULL),
        error = function(e) { message("RT model: input could not be parsed: ", conditionMessage(e)); NULL })
    if (is.null(parsed)) return(NULL)
    rd <- parsed$row_data
    if (is.null(rd$Name)) rd$Name <- rd$feature_id
    if (is.null(rd$lipid_class)) rd$lipid_class <- parse_lipid_class(rd$Name)
    feats <- lipid_rt_features(rd, rt_col = rtc$rt_column, pol_col = rtc$polarity_column)
    if (is.null(feats)) {
        message("RT model: no retention-time column found in the data -- RT check skipped")
        return(NULL)
    }
    model <- lipid_rt_model(feats,
                            tol_min = rtc$tolerance_min %||% 0.4, k = rtc$k %||% 3,
                            min_fit = as.integer(rtc$min_family_size %||% 5L),
                            by_polarity = isTRUE(rtc$by_polarity %||% TRUE))
    tb <- model$table
    message(sprintf("RT model: %d lipids in %d families, %d flagged",
                    nrow(tb), length(unique(tb$group)), sum(tb$flag)))
    list(model = model, data = inputs$data,
         data_file = tools::file_path_sans_ext(basename(cfg$files$data %||% "lipidomics_data")),
         has_src = "source_row" %in% colnames(rd) && identical(format, "translated_csv"))
}


#' Write rt_model_table.tsv and (translated_csv input) the data file without the
#' automatically flagged lipids; returns the file paths.
mod_lipid_rt_model_files <- function(rt, out_dir, config) {
    if (is.null(rt)) return(character(0))
    d <- file.path(out_dir, "qc", "rt_model"); ensure_dir(d)
    tb <- rt$model$table
    f1 <- file.path(d, "rt_model_table.tsv")
    utils::write.table(tb, f1, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
    files <- f1
    if (isTRUE(rt$has_src)) {
        drop <- tb$src[tb$flag & !is.na(tb$src)]
        keep <- setdiff(seq_len(nrow(rt$data)), drop)
        f2 <- file.path(d, paste0(rt$data_file, "_RT_filtered_automatic.csv"))
        utils::write.csv(rt$data[keep, , drop = FALSE], f2, row.names = FALSE, na = "",
                         fileEncoding = "UTF-8")
        files <- c(files, f2)
    }
    files
}


.rt_widget_css <- function() paste(
    "<style>",
    "#rtm-root{margin:10px 0 24px 0}",
    "#rtm-root .rtm-bar{display:flex;flex-wrap:wrap;align-items:center;gap:10px;margin:8px 0}",
    "#rtm-root .rtm-sep{flex:1 1 auto}",
    "#rtm-root select{max-width:100%;padding:3px 6px}",
    "#rtm-root button{padding:4px 10px;border:1px solid #888;border-radius:4px;background:#f4f4f4;cursor:pointer}",
    "#rtm-root button.rtm-primary{background:#2e7d32;color:#fff;border-color:#2e7d32}",
    "#rtm-root .rtm-note{font-size:.9em;color:#555;margin:4px 0}",
    "#rtm-root .rtm-tablewrap{max-height:420px;overflow:auto;border:1px solid #ddd}",
    "#rtm-root .rtm-table{border-collapse:collapse;width:100%;font-size:.88em}",
    "#rtm-root .rtm-table th{position:sticky;top:0;background:#eee;text-align:left;padding:4px 8px}",
    "#rtm-root .rtm-table td{padding:3px 8px;border-top:1px solid #eee}",
    "#rtm-root .rtm-table tr{cursor:pointer}",
    "#rtm-root .rtm-table tr.rtm-marked{background:#fdeaea}",
    "#rtm-root .rtm-table tr.rtm-sel{outline:2px solid #1f77b4;outline-offset:-2px}",
    "#rtm-root .rtm-badge{background:#ff7f0e;color:#fff;border-radius:3px;padding:1px 6px;font-size:.85em}",
    "</style>", sep = "\n")


#' Interactive RT-model viewer (HTML string for the QC review report)
lipid_rt_widget_html <- function(rt) {
    if (is.null(rt)) return("")
    if (!requireNamespace("jsonlite", quietly = TRUE)) return("")
    tb <- rt$model$table
    tb$.i <- seq_len(nrow(tb))
    # families, flagged-first
    cnt <- stats::aggregate(cbind(n = 1, fl = flag) ~ group, tb, sum)
    cnt <- cnt[order(-cnt$fl, -cnt$n, cnt$group), , drop = FALSE]
    groups <- lapply(seq_len(nrow(cnt)), function(gi) {
        g  <- cnt$group[gi]
        i  <- which(tb$group == g)
        st <- unique(tb$status[i]); st <- if ("fitted" %in% st) "fitted" else st[1]
        ln <- rt$model$lines
        ln <- if (!is.null(ln)) ln[ln$group == g, , drop = FALSE] else NULL
        lines <- if (!is.null(ln) && nrow(ln)) lapply(split(ln, ln$db), function(l)
            list(db = l$db[1], x = I(l$rt), y = I(l$carbons + l$db))) else list()
        list(label = g, status = st, idx = I(tb$.i[i] - 1L), lines = unname(lines))
    })
    gidx <- stats::setNames(seq_along(groups) - 1L, cnt$group)
    col <- function(x) { x[is.nan(x)] <- NA; x }
    f <- lapply(list(name = tb$name, c = tb$carbons, d = tb$db, rt = col(tb$rt),
                     fit = col(tb$fit_rt), dev = col(tb$deviation), flag = tb$flag,
                     pol = ifelse(is.na(tb$polarity), "", tb$polarity),
                     src = if ("src" %in% colnames(tb)) tb$src else rep(NA_integer_, nrow(tb)),
                     g = unname(gidx[tb$group])), I)
    data <- NULL
    if (isTRUE(rt$has_src) && !is.null(rt$data)) {
        df <- as.data.frame(rt$data, stringsAsFactors = FALSE, check.names = FALSE)
        data <- list(cols = I(colnames(df)), rows = lapply(as.list(df), I))
    }
    p <- rt$model$params
    payload <- list(key = sprintf("%d_%d_%.2f", nrow(tb), length(groups), sum(tb$rt, na.rm = TRUE)),
                    file = rt$data_file, groups = groups, f = f, data = data,
                    params = list(tol = p$tol_min, k = p$k, min_fit = p$min_fit))
    js <- as.character(jsonlite::toJSON(payload, auto_unbox = TRUE, na = "null", digits = NA,
                                        null = "null"))
    b64 <- jsonlite::base64_enc(charToRaw(enc2utf8(js)))
    code <- paste(readLines(file.path("R", "modules", "lipidomics", "assets", "rt_model_widget.js"),
                            warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    paste0(.rt_widget_css(), "\n<div id=\"rtm-root\"></div>\n",
           "<script type=\"text/plain\" id=\"rtm-payload\">", b64, "</script>\n",
           "<script>", code, "</script>\n")
}
