# R/domain/lipidomics/05b_class_stats.R
#
# Lipid Class Analysis v2 (2026-09-30, Ifat review):
#   * one shorthand chain parser (acyl / ether O- / plasmalogen P- / sphingoid base)
#   * per-sample category totals from SAMPLE-NORMALISED linear intensities
#   * statistics per configured CONTRAST (limma on log2 totals, BH per plot)
#   * bar plots: mean +/- SE per group, brackets for significant contrasts
#
# Replaces for the report: stacked % class composition, lipid-level saturation
# (total double bonds), "chain length" from summed carbons, 2-group-only tests.
#
# Plain ASCII on purpose (sourced in the native codepage on Windows).


# ==== Chain parsing ===========================================================

# Classes whose shorthand carries a single fatty chain (a lone "C:DB" is the
# resolved chain, not a sum composition).
.single_chain_classes <- c("FA", "CAR", "LPC", "LPE", "LPG", "LPI", "LPS", "LPA",
                           "MG", "SPB", "CE", "SE", "NAE", "WE", "LPC O", "LPE O",
                           "LPC P", "LPE P", "FAHFA", "ST", "HexSPB",
                           # sphingoid bases / lyso-sphingolipids (base only)
                           "SPBP", "S1P", "Sph", "SphP", "dhSph", "dhSPB", "dhSPBP",
                           "LSM", "LysoSM", "SPBPC", "HexSph")
# Classes whose first ";O" chain is the sphingoid base
.sphingo_classes <- c("Cer", "SM", "HexCer", "Hex2Cer", "Hex3Cer", "GM3", "SPB", "S1P",
                      "CerP", "Cer1P", "dhCer", "dhSM", "SHexCer", "SPBP", "Sph", "SphP",
                      "dhSph", "dhSPB", "dhSPBP", "LSM", "LysoSM", "SPBPC", "HexSph",
                      "GlcCer", "GalCer", "LacCer", "PE-Cer", "phSM", "SulfoHexCer")

#' Parse individual chains from a LIPID MAPS shorthand name
#'
#' Examples: "PC 16:0_18:1" -> 16:0, 18:1 (acyl); "PE O-18:1/20:4" -> ether 18:1 +
#' acyl 20:4; "PE P-18:0/22:6" -> plasmalogen + acyl; "Cer 18:1;O2/16:0" ->
#' sphingoid base 18:1;O2 + acyl 16:0; "TG 16:0_18:1_18:2" -> 3 acyl;
#' "CAR 20:5" -> 20:5; "PC 34:1" -> sum composition only (resolved = FALSE).
#'
#' @param name Character scalar (shorthand).
#' @param lipid_class Class of the lipid (to tell single-chain classes apart).
#' @return data.frame(chain, carbons, db, type) (0 rows if none) with
#'   attr(, "resolved") = TRUE/FALSE.
parse_shorthand_chains <- function(name, lipid_class = NULL) {
    empty <- data.frame(chain = character(0), carbons = integer(0),
                        db = integer(0), type = character(0), mod = character(0),
                        stringsAsFactors = FALSE)
    attr(empty, "resolved") <- FALSE
    if (is.na(name) || !nzchar(name)) return(empty)
    body <- sub("^\\S+\\s+", "", trimws(name))          # drop class prefix
    if (identical(body, trimws(name))) return(empty)     # no "CLASS chains" form
    body <- sub("_[0-9]+$", "", body)                    # make.unique suffix
    parts <- unlist(strsplit(body, "[_/]"))
    parts <- parts[nzchar(parts)]
    # old sphingoid-base notation: m18:0 / d18:1 / t18:0 = ;O1 / ;O2 / ;O3
    parts <- sub("^m([0-9]+:[0-9]+)$", "\\1;O1", parts)
    parts <- sub("^d([0-9]+:[0-9]+)$", "\\1;O2", parts)
    parts <- sub("^t([0-9]+:[0-9]+)$", "\\1;O3", parts)
    rx <- "^([OP]-)?([0-9]+):([0-9]+)(;.*)?$"
    ok <- grepl(rx, parts)
    if (!any(ok)) return(empty)
    parts <- parts[ok]
    cls <- lipid_class %||% sub("\\s.*", "", name)
    multi_chain <- !(cls %in% .single_chain_classes)
    # a single C:DB part in a multi-chain class = sum composition, not resolved
    if (multi_chain && length(parts) == 1) {
        out <- empty; attr(out, "sum_composition") <- parts; return(out)
    }
    pre  <- sub(rx, "\\1", parts)
    carb <- as.integer(sub(rx, "\\2", parts))
    dbs  <- as.integer(sub(rx, "\\3", parts))
    mod  <- sub(rx, "\\4", parts)
    type <- ifelse(pre == "O-", "ether (O-)", ifelse(pre == "P-", "plasmalogen (P-)", "acyl"))
    # Sphingolipids: first part with ;O / ;O1 (1-deoxy) / ;O2 / ;O3 is the
    # sphingoid base (mod keeps the hydroxyl count, e.g. ";O2")
    sph <- grepl("^;O[123]?$", mod) & seq_along(parts) == 1 &
           (cls %in% .sphingo_classes | grepl("Cer$", cls))
    type[sph] <- "sphingoid base"
    # Sterols (2026-10-01): "ST 27:1;O" (free cholesterol; LipidSearch "Ch") and
    # the first part of "SE 27:1/18:1" (cholesteryl ester) are the sterol
    # skeleton, not a fatty chain -- they were counted as a 27:1 acyl chain.
    if (cls %in% c("ST", "Ch", "Chol")) type[seq_along(type)] <- "sterol"
    if (cls %in% c("SE", "ASG") && length(type) > 1) type[1] <- "sterol"
    out <- data.frame(chain = paste0(carb, ":", dbs), carbons = carb, db = dbs,
                      type = type, mod = mod, stringsAsFactors = FALSE)
    attr(out, "resolved") <- TRUE
    out
}

#' Long table of all parsed chains: one row per (feature, chain)
lipid_chain_table <- function(row_data) {
    ids <- as.character(row_data$feature_id)
    nms <- as.character(row_data$Name %||% row_data$feature_id)
    cls <- as.character(row_data$lipid_class)
    rows <- lapply(seq_along(ids), function(i) {
        ch <- parse_shorthand_chains(nms[i], cls[i])
        if (nrow(ch) == 0) return(NULL)
        cbind(feature_id = ids[i], lipid_class = cls[i], ch, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) out <- data.frame(feature_id = character(0), lipid_class = character(0),
                                        chain = character(0), carbons = integer(0),
                                        db = integer(0), type = character(0), mod = character(0))
    attr(out, "n_lipids") <- length(ids)
    attr(out, "n_resolved") <- length(unique(out$feature_id))
    out
}

#' Standard fatty-acid length category of a chain
chain_length_category <- function(carbons) {
    ifelse(is.na(carbons), NA_character_,
    ifelse(carbons <= 5,  "SCFA (<=5 C)",
    ifelse(carbons <= 12, "MCFA (6-12 C)",
    ifelse(carbons <= 21, "LCFA (13-21 C)", "VLCFA (>=22 C)"))))
}
.chain_length_levels <- c("SCFA (<=5 C)", "MCFA (6-12 C)", "LCFA (13-21 C)", "VLCFA (>=22 C)")

#' Saturation category of a chain
chain_saturation_category <- function(db) {
    ifelse(is.na(db), NA_character_,
    ifelse(db == 0, "SFA (0 DB)", ifelse(db == 1, "MUFA (1 DB)", "PUFA (>=2 DB)")))
}
.chain_sat_levels <- c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)")


# ==== Data + statistics ======================================================

#' Biological-sample context shared by all class analyses
#'
#' @return list(mat = normalised linear matrix (bio samples), condition,
#'   groups, contrasts = data.frame(label, num, den), sample_col, cond_col)
lipid_class_context <- function(pre, config) {
    cfg <- config$modes$lipidomics
    cond_col   <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"
    mat  <- pre$expr_norm_lin %||% pre$expr_filt
    meta <- pre$meta[match(colnames(mat), pre$meta[[sample_col]]), , drop = FALSE]
    keep <- if (exists("identify_biological_samples", mode = "function"))
        lipid_identify_biological_samples(meta, cond_col, sample_col) else rep(TRUE, ncol(mat))
    keep[is.na(keep)] <- FALSE
    mat  <- mat[, keep, drop = FALSE]
    meta <- meta[keep, , drop = FALSE]
    condition <- as.character(meta[[cond_col]])
    ctrs <- unlist(cfg$de$contrasts)
    ctr_df <- do.call(rbind, lapply(ctrs, function(ct) {
        p <- trimws(strsplit(ct, " - ", fixed = TRUE)[[1]])
        if (length(p) != 2 || !all(p %in% condition)) return(NULL)
        data.frame(label = ct, num = p[1], den = p[2], stringsAsFactors = FALSE)
    }))
    list(mat = mat, condition = condition, groups = unique(condition),
         contrasts = ctr_df, sample_col = sample_col, cond_col = cond_col)
}

#' Sum features into categories per sample
#'
#' @param mat       features x samples (linear).
#' @param membership data.frame(feature_id, category) -- a feature may appear in
#'   several rows (e.g. one per chain); each row adds that feature's intensity.
#' @return categories x samples matrix of totals.
category_totals <- function(mat, membership) {
    membership <- membership[membership$feature_id %in% rownames(mat) &
                             !is.na(membership$category), , drop = FALSE]
    cats <- unique(membership$category)
    out <- t(vapply(cats, function(ct) {
        ids <- membership$feature_id[membership$category == ct]
        colSums(mat[ids, , drop = FALSE], na.rm = TRUE)
    }, numeric(ncol(mat))))
    if (length(cats) == 1) out <- matrix(out, nrow = 1)
    dimnames(out) <- list(cats, colnames(mat))
    out
}

#' Per-contrast statistics on category totals (limma on log2(total + 1))
#'
#' Same engine as the lipid DE (moderated t, eBayes); BH within each contrast
#' across the categories of one analysis.
#' @return data.frame(category, contrast, log2FC, p_value, fdr)
category_contrast_stats <- function(tot, condition, contrasts) {
    if (is.null(contrasts) || nrow(contrasts) == 0 || nrow(tot) == 0) return(NULL)
    y <- log2(pmax(tot, 0) + 1)
    y <- y[apply(y, 1, function(r) stats::sd(r, na.rm = TRUE) > 0), , drop = FALSE]
    if (nrow(y) == 0) return(NULL)
    lev  <- unique(condition)
    safe <- make.names(lev)
    f <- factor(make.names(condition), levels = safe)
    design <- stats::model.matrix(~ 0 + f); colnames(design) <- safe
    fit <- limma::lmFit(y, design)
    res <- lapply(seq_len(nrow(contrasts)), function(i) {
        cm <- limma::makeContrasts(contrasts = paste0(make.names(contrasts$num[i]), " - ",
                                                      make.names(contrasts$den[i])),
                                   levels = design)
        f2 <- limma::eBayes(limma::contrasts.fit(fit, cm), robust = FALSE)
        tt <- limma::topTable(f2, coef = 1, number = Inf, sort.by = "none")
        data.frame(category = rownames(tt), contrast = contrasts$label[i],
                   num = contrasts$num[i], den = contrasts$den[i],
                   log2FC = tt$logFC, p_value = tt$P.Value,
                   fdr = stats::p.adjust(tt$P.Value, "BH"), stringsAsFactors = FALSE)
    })
    do.call(rbind, res)
}

#' Long per-sample table for plotting
category_long <- function(tot, condition, facet = NULL) {
    data.frame(category = rep(rownames(tot), ncol(tot)),
               sample   = rep(colnames(tot), each = nrow(tot)),
               group    = rep(condition, each = nrow(tot)),
               value    = as.vector(tot), stringsAsFactors = FALSE)
}


# ==== Plot ===================================================================

.p_stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))

#' Grouped bar plot (mean +/- SE per group) with significance brackets
#'
#' @param long   data.frame(category, group, value[, panel]) per sample.
#' @param stats  output of category_contrast_stats() (category, num, den, p_value, fdr).
#' @param x_is_category TRUE: x = category, fill = group (dodged bars).
#'                      FALSE: one facet per category, x = group.
#' @param p_use  "p_value" or "fdr" for the brackets.
plot_group_bars_stats <- function(long, stats, title, y_lab, x_is_category = TRUE,
                                  cat_levels = NULL, p_use = "p_value", colors = NULL,
                                  facet_ncol = 4, x_lab = NULL, log_y = FALSE) {
    grp_levels <- unique(long$group)
    has_panel  <- "panel" %in% names(long)
    keys <- c("category", "group", if (has_panel) "panel")
    agg <- stats::aggregate(value ~ ., data = long[, c(keys, "value")],
                            FUN = function(v) c(m = mean(v), se = stats::sd(v) / sqrt(length(v))))
    agg <- do.call(data.frame, agg)
    names(agg)[names(agg) == "value.m"] <- "mean"; names(agg)[names(agg) == "value.se"] <- "se"
    agg$se[is.na(agg$se)] <- 0
    # keep the caller's panel order (e.g. "all chain types" first)
    if (has_panel) agg$panel <- factor(agg$panel, levels = if (is.factor(long$panel)) levels(long$panel) else unique(long$panel))
    # log axis: error bar lower end must stay > 0
    agg$lo <- if (log_y) pmax(agg$mean - agg$se, agg$mean * 0.5) else agg$mean - agg$se
    if (is.null(cat_levels)) cat_levels <- unique(long$category)
    agg$category <- factor(agg$category, levels = cat_levels)
    agg$group    <- factor(agg$group, levels = grp_levels)

    dodge <- 0.8
    ng <- length(grp_levels)
    gx <- function(g) (match(g, grp_levels) - (ng + 1) / 2) * dodge / ng   # dodge offset

    if (x_is_category && log_y) {
        # log axis: bars would start at an arbitrary baseline (no zero on a log
        # scale), so their length would mean nothing -> points + error bars
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = category, y = mean, fill = group)) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = mean + se, colour = group),
                                   position = ggplot2::position_dodge(width = dodge), width = 0.3) +
            ggplot2::geom_point(position = ggplot2::position_dodge(width = dodge), shape = 21,
                                size = 2.6, colour = "black", stroke = 0.3) +
            ggplot2::guides(colour = "none")
    } else if (x_is_category) {
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = category, y = mean, fill = group)) +
            ggplot2::geom_col(position = ggplot2::position_dodge(width = dodge), width = dodge * 0.92) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = mean + se),
                                   position = ggplot2::position_dodge(width = dodge), width = 0.2)
    } else {
        p <- ggplot2::ggplot(agg, ggplot2::aes(x = group, y = mean, fill = group)) +
            ggplot2::geom_col(width = 0.7) +
            ggplot2::geom_errorbar(ggplot2::aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
            ggplot2::facet_wrap(~ category, scales = "free_y", ncol = facet_ncol)
    }
    # fixed x positions across panels (free y only), so bracket x = category index
    if (has_panel && x_is_category) p <- p + ggplot2::facet_wrap(~ panel, scales = "free_y", ncol = 1)

    # ---- brackets for significant contrasts ----
    if (!is.null(stats) && nrow(stats) > 0) {
        sig <- stats[!is.na(stats[[p_use]]) & stats[[p_use]] < 0.05, , drop = FALSE]
        if (nrow(sig) > 0 && !has_panel) sig$panel <- "all"
        # only brackets whose bars exist in the plot
        sig <- sig[sig$category %in% cat_levels, , drop = FALSE]
        if (nrow(sig) > 0) {
            agg_p <- if (has_panel) agg$panel else rep("all", nrow(agg))
            br <- do.call(rbind, lapply(split(sig, paste(sig$panel, sig$category)), function(s) {
                in_cat   <- agg$category == s$category[1] & agg_p == s$panel[1]
                in_panel <- agg_p == s$panel[1]
                t0 <- max((agg$mean + agg$se)[in_cat], na.rm = TRUE)
                step <- if (x_is_category) max((agg$mean + agg$se)[in_panel], na.rm = TRUE) * 0.07 else t0 * 0.09
                s <- s[order(abs(match(s$num, grp_levels) - match(s$den, grp_levels))), , drop = FALSE]
                # log axis: multiplicative steps right above each category's own bars
                s$y <- if (log_y) t0 * 1.3^seq_len(nrow(s)) else t0 + step * seq_len(nrow(s))
                s
            }))
            # same panel levels as the bars, otherwise ggplot merges the layers'
            # panel values and sorts them alphabetically
            if (!has_panel) br$panel <- NULL else br$panel <- factor(br$panel, levels = levels(agg$panel))
            br$cx <- if (x_is_category) as.numeric(factor(br$category, levels = cat_levels)) else 0
            br$xmin <- if (x_is_category) br$cx + gx(br$num) else match(br$num, grp_levels)
            br$xmax <- if (x_is_category) br$cx + gx(br$den) else match(br$den, grp_levels)
            br$lab  <- .p_stars(br[[p_use]])
            br$category <- factor(br$category, levels = cat_levels)
            p <- p +
                ggplot2::geom_segment(data = br, ggplot2::aes(x = xmin, xend = xmax, y = y, yend = y),
                                      inherit.aes = FALSE, linewidth = 0.35) +
                ggplot2::geom_text(data = br, ggplot2::aes(x = (xmin + xmax) / 2, y = y, label = lab),
                                   inherit.aes = FALSE, vjust = -0.2, size = 3.6)
        }
    }
    # colours by group NAME (same colour for a group in every plot, 2026-11-14)
    cmap <- resolve_group_colors(grp_levels, colors)
    p <- p + ggplot2::scale_fill_manual(values = cmap, breaks = grp_levels) +
        ggplot2::scale_colour_manual(values = cmap, breaks = grp_levels)
    # category names also ABOVE the plot (and above each panel), so the reader
    # sees what the bar groups are before scrolling to the bottom axis
    if (x_is_category) p <- p + ggplot2::guides(x.sec = ggplot2::guide_axis())
    # headroom so the top bracket's stars are not clipped at the panel edge
    p <- p + if (log_y) ggplot2::scale_y_log10(expand = ggplot2::expansion(mult = c(0.02, 0.1))) else
        ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.1)))
    p + ggplot2::labs(title = title, x = x_lab, y = y_lab, fill = "Group") +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
                       axis.text.x = ggplot2::element_text(angle = if (x_is_category) 35 else 45,
                                                           hjust = 1, size = 9),
                       axis.text.x.top = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 0,
                                                               face = "bold", size = 11),
                       strip.text = ggplot2::element_text(face = "bold"),
                       legend.position = "right")   # colour legend also for the per-family panels (2026-11-14)
}


# ==== Analyses ===============================================================

#' Class abundance per family (replaces the stacked % composition)
class_abundance_analysis <- function(ctx, row_data) {
    memb <- data.frame(feature_id = row_data$feature_id, category = row_data$lipid_class,
                       stringsAsFactors = FALSE)
    tot <- category_totals(ctx$mat, memb)
    st  <- category_contrast_stats(tot, ctx$condition, ctx$contrasts)
    list(totals = tot, stats = st, long = category_long(tot, ctx$condition),
         n_lipids = table(memb$category[memb$feature_id %in% rownames(ctx$mat)]))
}

#' Chain saturation (per resolved CHAIN; each chain contributes its lipid's
#' intensity), split by chain type
chain_saturation_analysis <- function(ctx, chains) {
    ch <- chains[!chains$type %in% c("sphingoid base", "sterol"), , drop = FALSE]
    if (nrow(ch) == 0) return(NULL)
    sat_cat <- chain_saturation_category(ch$db)
    ch$category <- paste(ch$type, sat_cat, sep = " | ")
    # plus the overall total over all chain types (shown as the first row);
    # only added when there is more than one chain type, otherwise identical
    memb <- ch[, c("feature_id", "category")]
    if (length(unique(ch$type)) > 1) {
        memb <- rbind(data.frame(feature_id = ch$feature_id,
                                 category = paste("all chain types", sat_cat, sep = " | "),
                                 stringsAsFactors = FALSE), memb)
    }
    tot <- category_totals(ctx$mat, memb)
    st  <- category_contrast_stats(tot, ctx$condition, ctx$contrasts)
    long <- category_long(tot, ctx$condition)
    long$panel <- sub(" \\| .*", "", long$category)
    pan_lev <- unique(c("all chain types", "acyl", "ether (O-)", "plasmalogen (P-)", long$panel))
    long$panel <- factor(long$panel, levels = intersect(pan_lev, unique(long$panel)))
    long$category <- sub(".* \\| ", "", long$category)
    if (!is.null(st)) { st$panel <- sub(" \\| .*", "", st$category); st$category <- sub(".* \\| ", "", st$category) }
    list(totals = tot, stats = st, long = long)
}

#' Chain length (standard FA categories per resolved chain)
chain_length_analysis <- function(ctx, chains) {
    ch <- chains[!chains$type %in% c("sphingoid base", "sterol"), , drop = FALSE]
    if (nrow(ch) == 0) return(NULL)
    ch$category <- chain_length_category(ch$carbons)
    tot <- category_totals(ctx$mat, ch[, c("feature_id", "category")])
    st  <- category_contrast_stats(tot, ctx$condition, ctx$contrasts)
    # also the exact carbon-number distribution (C14, C16, ...)
    ch$category <- paste0("C", ch$carbons)
    tot_c <- category_totals(ctx$mat, ch[, c("feature_id", "category")])
    ord <- order(as.integer(sub("C", "", rownames(tot_c))))
    tot_c <- tot_c[ord, , drop = FALSE]
    st_c <- category_contrast_stats(tot_c, ctx$condition, ctx$contrasts)
    list(totals = tot, stats = st, long = category_long(tot, ctx$condition),
         totals_c = tot_c, stats_c = st_c, long_c = category_long(tot_c, ctx$condition))
}

#' Per-class chain profiles (chains within each class), with contrast stats
per_class_chain_analysis <- function(ctx, chains, min_chains = 1) {
    ch <- chains[!chains$type %in% c("sphingoid base", "sterol"), , drop = FALSE]
    out <- list()
    for (cl in sort(unique(ch$lipid_class))) {
        sub <- ch[ch$lipid_class == cl, , drop = FALSE]
        sub$category <- sub$chain
        tot <- category_totals(ctx$mat, sub[, c("feature_id", "category")])
        if (nrow(tot) < min_chains) next
        parts <- do.call(rbind, strsplit(rownames(tot), ":"))
        tot <- tot[order(as.integer(parts[, 1]), as.integer(parts[, 2])), , drop = FALSE]
        out[[cl]] <- list(totals = tot,
                          stats = category_contrast_stats(tot, ctx$condition, ctx$contrasts),
                          long = category_long(tot, ctx$condition))
    }
    out
}

#' Lipid class over-representation per contrast and direction
#'
#' For each contrast: are the lipids that changed (UP, and separately DOWN)
#' over-represented in a class compared with all tested lipids? One-sided
#' Fisher exact test per class, BH across classes within contrast+direction.
#' "Changed" = the pipeline's own DE pass flag for that contrast
#' (adj. p <= p_cutoff and |FC| >= linear_fc_cutoff).
lipid_class_ora_by_contrast <- function(de_res, row_data, contrasts, min_class = 3) {
    sdf <- de_res$summary_df
    if (is.null(sdf) || is.null(contrasts) || nrow(contrasts) == 0) return(NULL)
    cls <- stats::setNames(as.character(row_data$lipid_class), row_data$feature_id)[sdf$feature_id]
    res <- list()
    for (i in seq_len(nrow(contrasts))) {
        lab <- gsub(" ", "", contrasts$label[i])
        pass <- sdf[[paste0("pass.", lab)]]; fc <- sdf[[paste0("linearFC.", lab)]]
        if (is.null(pass) || is.null(fc)) next
        tested <- !is.na(pass) & !is.na(fc) & !is.na(cls)
        for (dir in c("Up", "Down")) {
            hit <- tested & pass == 1 & (if (dir == "Up") fc > 0 else fc < 0)
            n_hit <- sum(hit)
            for (cl in sort(unique(cls[tested]))) {
                inc <- tested & cls == cl
                if (sum(inc) < min_class) next
                a <- sum(hit & inc); b <- sum(hit & !inc)
                c0 <- sum(!hit & inc & tested); d <- sum(!hit & !inc & tested)
                ft <- stats::fisher.test(matrix(c(a, c0, b, d), nrow = 2), alternative = "greater")
                res[[length(res) + 1]] <- data.frame(
                    contrast = contrasts$label[i], direction = dir, lipid_class = cl,
                    n_class = sum(inc), n_changed = a, n_changed_total = n_hit,
                    pct_class_changed = round(100 * a / sum(inc), 1),
                    expected = round(n_hit * sum(inc) / sum(tested), 2),
                    odds_ratio = unname(round(ft$estimate, 3)), p_value = ft$p.value,
                    stringsAsFactors = FALSE)
            }
        }
    }
    if (length(res) == 0) return(NULL)
    out <- do.call(rbind, res)
    out$fdr <- stats::ave(out$p_value, out$contrast, out$direction, FUN = function(p) stats::p.adjust(p, "BH"))
    out[order(out$contrast, out$direction, out$p_value), ]
}

#' Dot plot of class ORA for one contrast (Up / Down panels)
plot_class_ora_contrast <- function(ora_ctr, title) {
    if (is.null(ora_ctr) || nrow(ora_ctr) == 0) return(NULL)
    ora_ctr$neglog10 <- -log10(pmax(ora_ctr$p_value, 1e-300))
    ora_ctr$sig <- ifelse(ora_ctr$fdr < 0.05, "FDR < 0.05", ifelse(ora_ctr$p_value < 0.05, "p < 0.05", "n.s."))
    ord <- stats::aggregate(neglog10 ~ lipid_class, ora_ctr, max)
    ora_ctr$lipid_class <- factor(ora_ctr$lipid_class, levels = ord$lipid_class[order(ord$neglog10)])
    ggplot2::ggplot(ora_ctr, ggplot2::aes(x = neglog10, y = lipid_class, size = n_changed, colour = sig)) +
        ggplot2::geom_point(alpha = 0.85) +
        ggplot2::geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey50") +
        ggplot2::facet_wrap(~ direction) +
        ggplot2::scale_colour_manual(values = c("FDR < 0.05" = "#c0392b", "p < 0.05" = "#e67e22", "n.s." = "grey60")) +
        ggplot2::scale_size_continuous(range = c(1.5, 8)) +
        ggplot2::labs(title = title, x = "-log10(p, one-sided Fisher)", y = NULL,
                      size = "# changed lipids", colour = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 13, hjust = 0.5),
                       strip.text = ggplot2::element_text(face = "bold"))
}


# ==== Structural map of DE lipids (replaces the single mixed bubble plot) ====

#' Per-class structure map of one contrast
#'
#' One panel per lipid family (families with >= 3 lipids and >= 1 changed
#' lipid): x = total carbons, y = total double bonds of each lipid (summed over
#' its chains), fill = log2 fold change (blue = lower, red = higher in the first
#' group of the contrast). Changed lipids (pipeline DE thresholds) are large
#' with a black outline; unchanged lipids are small and faded, so the shape of
#' the whole family stays visible. Lipids sharing the same total C:DB (isomers,
#' different chain combinations) are slightly jittered.
#'
#' @param de_tbl   per-contrast table (feature_id, logFC, P.Value, adj.P.Val).
#' @param row_data annotations with total_carbons, total_double_bonds, lipid_class.
#' @return ggplot or NULL; attr "n_panels".
plot_lipid_structure_map <- function(de_tbl, row_data, sig_cutoff = 0.05, logfc_cutoff = 0,
                                     p_col = "adj.P.Val", title = NULL, max_classes = 24) {
    need <- c("feature_id", "total_carbons", "total_double_bonds", "lipid_class")
    if (is.null(de_tbl) || is.null(row_data) || !all(need %in% colnames(row_data))) return(NULL)
    if (!p_col %in% colnames(de_tbl)) p_col <- "P.Value"
    df <- merge(de_tbl[, c("feature_id", "logFC", p_col)], row_data[, need], by = "feature_id")
    df <- df[!is.na(df$total_carbons) & !is.na(df$total_double_bonds) & !is.na(df$logFC), , drop = FALSE]
    if (nrow(df) == 0) return(NULL)
    df$changed <- !is.na(df[[p_col]]) & df[[p_col]] <= sig_cutoff & abs(df$logFC) >= logfc_cutoff
    cls_n   <- table(df$lipid_class)
    cls_sig <- tapply(df$changed, df$lipid_class, sum)
    keep <- names(cls_n)[cls_n >= 3 & cls_sig[names(cls_n)] >= 1]
    if (length(keep) == 0) return(NULL)
    keep <- utils::head(keep[order(-cls_sig[keep])], max_classes)
    df <- df[df$lipid_class %in% keep, , drop = FALSE]
    df$lipid_class <- factor(df$lipid_class, levels = sort(keep))
    lim <- stats::quantile(abs(df$logFC), 0.98, na.rm = TRUE); if (!is.finite(lim) || lim == 0) lim <- 1
    df$fc_clip <- pmax(pmin(df$logFC, lim), -lim)
    df <- df[order(df$changed), ]                       # changed lipids drawn on top
    p <- ggplot2::ggplot(df, ggplot2::aes(x = total_carbons, y = total_double_bonds)) +
        ggplot2::geom_point(data = df[!df$changed, ], ggplot2::aes(fill = fc_clip), shape = 21,
                            # colour = NA would make ggplot drop these points
                            size = 1.8, alpha = 0.45, colour = "grey55", stroke = 0.15,
                            position = ggplot2::position_jitter(width = 0.15, height = 0.15, seed = 1)) +
        ggplot2::geom_point(data = df[df$changed, ], ggplot2::aes(fill = fc_clip), shape = 21,
                            size = 3.2, colour = "black", stroke = 0.35,
                            position = ggplot2::position_jitter(width = 0.15, height = 0.15, seed = 1)) +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                                      limits = c(-lim, lim), name = "log2FC") +
        ggplot2::facet_wrap(~ lipid_class, scales = "free", ncol = min(4, length(keep))) +
        ggplot2::labs(title = title, x = "Total carbon atoms (all chains)", y = "Total double bonds (all chains)") +
        ggplot2::theme_bw() +
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12, hjust = 0.5),
                       strip.text = ggplot2::element_text(face = "bold"))
    attr(p, "n_panels") <- length(keep)
    p
}
