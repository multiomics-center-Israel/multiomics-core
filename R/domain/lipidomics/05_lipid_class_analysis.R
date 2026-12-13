# R/domain/lipidomics/05_lipid_class_analysis.R
#
# Lipid class analysis: totals and statistics.
#   1. lipid_class_context()          - samples, groups and contrasts
#   2. category_totals()              - per-sample sums of a set of lipids
#   3. category_contrast_stats()      - limma on log2 totals, BH per contrast
#                                       (paired study: 05c_lipid_class_paired.R)
#   4. class / saturation / length / per-class chain analyses
#   5. lipid_class_ora_by_contrast()  - directional class over-representation
#   6. lipid_structure_map_data()     - lipids placed by carbons x double bonds
#
# Plots are in 05b_lipid_class_plots.R; the chain parser in 05a_lipid_chains.R.
#
# Every total is summed from sample-normalized linear intensities of the
# biological samples (ADR 0007): the caller passes lipid_biological_pre().
#
# Methods from the reference implementation (PR #496).


#' Samples, groups and contrasts shared by the class analyses
#'
#' The contrasts are the configured ones, under the labels differential
#' analysis gave them (\code{make_contrast_label()}), so that a class statistic
#' and a DE column carrying the same label describe the same comparison.
#'
#' @param pre    Biological-samples view of the preprocessed data
#'   (\code{lipid_biological_pre()}).
#' @param config Full pipeline config.
#' @param de_res DE result, or NULL. When it holds DE tables, every configured
#'   contrast must be one of them.
#' @return list(mat, condition, groups, contrasts): \code{mat} is the
#'   normalized linear matrix, \code{condition} its per-column group,
#'   \code{contrasts} a data.frame(label, expression, num, den), with no rows
#'   when no contrast is configured. A paired study adds \code{pairing}
#'   (\code{lipid_class_pairing()}); an unpaired context has no such element.
lipid_class_context <- function(pre, config, de_res = NULL) {
    cfg        <- config$modes$lipidomics
    cond_col   <- cfg$de$condition_column %||% cfg$effects$color %||% "sample_type"
    sample_col <- cfg$effects$samples %||% "sample_id"

    mat  <- lipid_abundance_matrix(pre)
    meta <- pre$meta[match(colnames(mat), pre$meta[[sample_col]]), , drop = FALSE]
    condition <- as.character(meta[[cond_col]])
    if (length(condition) != ncol(mat) || anyNA(condition)) {
        stop("lipid class analysis: every sample needs a value in the condition column '",
             cond_col, "'.", call. = FALSE)
    }

    expressions <- as.character(unlist(cfg$de$contrasts))
    parsed <- lapply(expressions, parse_metab_contrast)
    contrasts <- data.frame(
        label      = vapply(expressions, make_contrast_label, character(1), USE.NAMES = FALSE),
        expression = expressions,
        num        = vapply(parsed, function(x) x$numerator, character(1)),
        den        = vapply(parsed, function(x) x$denominator, character(1)),
        stringsAsFactors = FALSE)
    for (i in seq_len(nrow(contrasts))) {
        absent <- setdiff(c(contrasts$num[i], contrasts$den[i]), condition)
        if (length(absent) > 0) {
            stop("lipid class analysis: contrast '", contrasts$expression[i],
                 "' names group(s) not found among the biological samples: ",
                 paste(absent, collapse = ", "), ". Groups present: ",
                 paste(unique(condition), collapse = ", "), ".", call. = FALSE)
        }
    }
    # A disabled differential analysis returns no tables: there is then nothing
    # to match, and the class statistics still follow the configured contrasts.
    if (!is.null(de_res$de_tables)) {
        unknown <- setdiff(contrasts$label, names(de_res$de_tables))
        if (length(unknown) > 0) {
            stop("lipid class analysis: contrast(s) without a differential-analysis ",
                 "table: ", paste(unknown, collapse = ", "), ". Tables present: ",
                 paste(names(de_res$de_tables), collapse = ", "),
                 ". Rebuild lipid_de_res with the current contrasts.", call. = FALSE)
        }
    }

    ctx <- list(mat = mat, condition = condition, groups = unique(condition),
                contrasts = contrasts)
    pairing <- lipid_class_pairing(cfg, meta, pre$info$normalization$transform)
    if (!is.null(pairing)) ctx$pairing <- pairing
    ctx
}


#' Sum lipids into categories, per sample
#'
#' @param mat        Features x samples, linear scale.
#' @param membership data.frame(feature_id, category). A feature may appear in
#'   several rows, also within one category (one row per chain): each row adds
#'   that feature's intensity once.
#' @return Categories x samples matrix of totals, categories in order of first
#'   appearance; zero rows when no membership row matches \code{mat}.
#' @examples
#' mat <- matrix(1:4, nrow = 2, dimnames = list(c("a", "b"), c("s1", "s2")))
#' category_totals(mat, data.frame(feature_id = c("a", "a", "b"),
#'                                 category = c("x", "x", "y")))
category_totals <- function(mat, membership) {
    membership <- membership[membership$feature_id %in% rownames(mat) &
                             !is.na(membership$category), , drop = FALSE]
    categories <- unique(as.character(membership$category))
    out <- matrix(0, nrow = length(categories), ncol = ncol(mat),
                  dimnames = list(categories, colnames(mat)))
    for (category in categories) {
        ids <- membership$feature_id[membership$category == category]
        out[category, ] <- colSums(mat[ids, , drop = FALSE], na.rm = TRUE)
    }
    out
}


#' Per-contrast statistics on category totals
#'
#' limma (moderated t, the engine of the lipid differential analysis) on
#' \code{log2(total + 1)}, one design over all groups, each contrast fitted on
#' it. Benjamini-Hochberg within each contrast, across the categories passed in
#' one call: that set is the testing family. Categories without any variation
#' are not tested. Without replication (no residual degrees of freedom) nothing
#' is tested: NULL is returned with a warning.
#'
#' With \code{pairing}, the same totals on the same scale go to the paired
#' engine instead (\code{category_paired_stats()}).
#'
#' @param totals    Categories x samples matrix from \code{category_totals()}.
#' @param condition Group of each column of \code{totals}.
#' @param contrasts data.frame(label, expression, num, den) from
#'   \code{lipid_class_context()}.
#' @param pairing   NULL (unpaired, the default), or the pairing of a paired
#'   study from \code{lipid_class_pairing()}.
#' @return data.frame(category, contrast, expression, num, den, log2FC,
#'   p_value, fdr), or NULL when there is no contrast, nothing to test or no
#'   replication.
category_contrast_stats <- function(totals, condition, contrasts, pairing = NULL) {
    if (is.null(contrasts) || nrow(contrasts) == 0 || nrow(totals) == 0) return(NULL)
    y <- log2(pmax(totals, 0) + 1)
    varies <- apply(y, 1, function(r) isTRUE(stats::sd(r, na.rm = TRUE) > 0))
    y <- y[varies, , drop = FALSE]
    if (nrow(y) == 0) return(NULL)
    if (!is.null(pairing)) {
        return(category_paired_stats(y, totals[varies, , drop = FALSE], condition,
                                     contrasts, pairing))
    }

    # One syntactic design name per group. unique = TRUE keeps groups apart
    # whose names differ only in characters make.names() replaces ("A-B" and
    # "A.B"); the contrasts go through the same mapping.
    groups <- unique(condition)
    safe   <- stats::setNames(make.names(groups, unique = TRUE), groups)
    group  <- factor(safe[condition], levels = unname(safe))
    design <- stats::model.matrix(~ 0 + group)
    colnames(design) <- unname(safe)
    # limma cannot estimate a variance without replication: with one sample per
    # group there is no residual degree of freedom and eBayes() fails.
    if (ncol(y) <= ncol(design)) {
        warning("lipid class statistics: no residual degrees of freedom (",
                ncol(y), " samples in ", ncol(design), " groups), so the totals are ",
                "reported without tests.", call. = FALSE)
        return(NULL)
    }
    fit <- limma::lmFit(y, design)

    res <- lapply(seq_len(nrow(contrasts)), function(i) {
        formula <- paste0(safe[[contrasts$num[i]]], " - ", safe[[contrasts$den[i]]])
        cm   <- limma::makeContrasts(contrasts = formula, levels = design)
        fit2 <- limma::eBayes(limma::contrasts.fit(fit, cm), robust = FALSE)
        tt   <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "none")
        # Rows are in the order of y (sort.by = "none"). The category comes from
        # y, not from topTable(): for a one-row fit topTable() names the row "1".
        data.frame(category = rownames(y), contrast = contrasts$label[i],
                   expression = contrasts$expression[i],
                   num = contrasts$num[i], den = contrasts$den[i],
                   log2FC = tt$logFC, p_value = tt$P.Value,
                   fdr = stats::p.adjust(tt$P.Value, method = "BH"),
                   stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, res)
    rownames(out) <- NULL
    out
}


#' Per-sample long table of category totals
#'
#' @param totals    Categories x samples matrix.
#' @param condition Group of each column.
#' @return data.frame(category, sample, group, value).
category_long <- function(totals, condition) {
    data.frame(category = rep(rownames(totals), ncol(totals)),
               sample   = rep(colnames(totals), each = nrow(totals)),
               group    = rep(condition, each = nrow(totals)),
               value    = as.vector(totals), stringsAsFactors = FALSE)
}


#' Class abundance: summed intensity of each lipid class
#'
#' A class total compares one class with itself across samples. It does not
#' compare one class with another: response factors differ between classes.
#'
#' @param ctx        Context from \code{lipid_class_context()}.
#' @param annotation data.frame(feature_id, lipid_class) from
#'   \code{lipid_annotation()}.
#' @return list(totals, stats, long, n_lipids): \code{totals} classes x samples
#'   in alphabetical class order, \code{n_lipids} a data.frame(lipid_class,
#'   n_lipids).
class_abundance_analysis <- function(ctx, annotation) {
    membership <- data.frame(feature_id = annotation$feature_id,
                             category = annotation$lipid_class,
                             stringsAsFactors = FALSE)
    membership <- membership[order(membership$category), , drop = FALSE]
    totals <- category_totals(ctx$mat, membership)
    counted <- membership$category[membership$feature_id %in% rownames(ctx$mat) &
                                   !is.na(membership$category)]
    n_lipids <- as.data.frame(table(lipid_class = counted), responseName = "n_lipids",
                              stringsAsFactors = FALSE)
    list(totals = totals,
         stats  = category_contrast_stats(totals, ctx$condition, ctx$contrasts,
                                           ctx$pairing),
         long   = category_long(totals, ctx$condition),
         n_lipids = n_lipids)
}


#' Chain saturation, per fatty chain, split by chain type
#'
#' Each fatty chain adds its lipid's intensity to SFA, MUFA or PUFA. With more
#' than one chain type an "all chain types" panel is added; it is tested in the
#' same family as the per-type panels.
#'
#' @param ctx    Context from \code{lipid_class_context()}.
#' @param chains Chain table from \code{lipid_chain_table()}.
#' @return list(totals, stats, long), \code{stats} and \code{long} carrying a
#'   \code{panel} column (chain type); NULL without fatty chains.
chain_saturation_analysis <- function(ctx, chains) {
    ch <- chains[chains$fatty, , drop = FALSE]
    if (nrow(ch) == 0) return(NULL)
    saturation <- chain_saturation_category(ch$db)
    membership <- data.frame(feature_id = ch$feature_id,
                             category = paste(ch$type, saturation, sep = " | "),
                             stringsAsFactors = FALSE)
    if (length(unique(ch$type)) > 1) {
        membership <- rbind(
            data.frame(feature_id = ch$feature_id,
                       category = paste("all chain types", saturation, sep = " | "),
                       stringsAsFactors = FALSE),
            membership)
    }
    totals <- category_totals(ctx$mat, membership)
    stats  <- category_contrast_stats(totals, ctx$condition, ctx$contrasts,
                                           ctx$pairing)
    long   <- category_long(totals, ctx$condition)

    panel_order <- c("all chain types", "acyl", "ether (O-)", "plasmalogen (P-)")
    split_panel <- function(df) {
        df$panel    <- sub(" \\| .*", "", df$category)
        df$category <- sub(".* \\| ", "", df$category)
        df$panel <- factor(df$panel, levels = intersect(
            unique(c(panel_order, df$panel)), unique(df$panel)))
        df
    }
    long <- split_panel(long)
    if (!is.null(stats)) {
        stats <- split_panel(stats)
        stats$panel <- as.character(stats$panel)
    }
    list(totals = totals, stats = stats, long = long)
}


#' Chain length, per fatty chain
#'
#' Two views of the same chains, each its own testing family: the standard
#' fatty-acid length categories, and the exact carbon number.
#'
#' @param ctx    Context from \code{lipid_class_context()}.
#' @param chains Chain table from \code{lipid_chain_table()}.
#' @return list(totals, stats, long, totals_c, stats_c, long_c), the \code{_c}
#'   elements by carbon number ("C16", ...) in increasing order; NULL without
#'   fatty chains.
chain_length_analysis <- function(ctx, chains) {
    ch <- chains[chains$fatty, , drop = FALSE]
    if (nrow(ch) == 0) return(NULL)

    totals <- category_totals(ctx$mat, data.frame(
        feature_id = ch$feature_id, category = chain_length_category(ch$carbons),
        stringsAsFactors = FALSE))

    ch <- ch[order(ch$carbons), , drop = FALSE]
    totals_c <- category_totals(ctx$mat, data.frame(
        feature_id = ch$feature_id, category = paste0("C", ch$carbons),
        stringsAsFactors = FALSE))

    list(totals   = totals,
         stats    = category_contrast_stats(totals, ctx$condition, ctx$contrasts,
                                           ctx$pairing),
         long     = category_long(totals, ctx$condition),
         totals_c = totals_c,
         stats_c  = category_contrast_stats(totals_c, ctx$condition, ctx$contrasts,
                                           ctx$pairing),
         long_c   = category_long(totals_c, ctx$condition))
}


#' Chain profile of each lipid class
#'
#' Within a class, the summed intensity of the lipids carrying each fatty
#' chain. Each class is fitted and BH-adjusted on its own: the testing family
#' is the chains of that class.
#'
#' @param ctx    Context from \code{lipid_class_context()}.
#' @param chains Chain table from \code{lipid_chain_table()}.
#' @return Named list by class, each list(totals, stats, long) with chains
#'   ordered by carbons, then double bonds; empty without fatty chains.
per_class_chain_analysis <- function(ctx, chains) {
    ch <- chains[chains$fatty, , drop = FALSE]
    ch <- ch[order(ch$carbons, ch$db), , drop = FALSE]
    out <- list()
    for (cl in sort(unique(ch$lipid_class))) {
        in_class <- ch[ch$lipid_class == cl, , drop = FALSE]
        totals <- category_totals(ctx$mat, data.frame(
            feature_id = in_class$feature_id, category = in_class$chain,
            stringsAsFactors = FALSE))
        if (nrow(totals) == 0) next
        out[[cl]] <- list(totals = totals,
                          stats  = category_contrast_stats(totals, ctx$condition, ctx$contrasts,
                                           ctx$pairing),
                          long   = category_long(totals, ctx$condition))
    }
    out
}


#' Lipid class over-representation, per contrast and direction
#'
#' For each contrast: are the lipids that went up (and, separately, down)
#' over-represented in a class, against all tested lipids? One-sided Fisher
#' exact test per class of at least \code{min_class} lipids, Benjamini-Hochberg
#' across classes within a contrast and direction.
#'
#' "Changed" is not decided here. It is the pass flag differential analysis
#' wrote for that contrast (\code{pass.<label>}), with the direction from the
#' sign of \code{linearFC.<label>}.
#'
#' @param de_res     DE result with \code{summary_df}.
#' @param annotation data.frame(feature_id, lipid_class).
#' @param contrasts  data.frame(label, expression, num, den).
#' @param min_class  Smallest class tested.
#' @return data.frame(contrast, expression, direction, lipid_class, n_class,
#'   n_changed, n_changed_total, pct_class_changed, expected, odds_ratio,
#'   p_value, fdr), ordered by contrast, direction, p-value; NULL when there is
#'   no contrast or no class is large enough.
lipid_class_ora_by_contrast <- function(de_res, annotation, contrasts, min_class = 3) {
    if (is.null(contrasts) || nrow(contrasts) == 0) return(NULL)
    sdf <- de_res$summary_df
    classes <- annotation$lipid_class[match(sdf$feature_id, annotation$feature_id)]
    res <- list()
    for (i in seq_len(nrow(contrasts))) {
        label <- contrasts$label[i]
        pass  <- sdf[[paste0("pass.", label)]]
        fc    <- sdf[[paste0("linearFC.", label)]]
        if (is.null(pass) || is.null(fc)) {
            stop("lipid class ORA: the DE summary has no pass / linearFC column for ",
                 "contrast '", label, "'.", call. = FALSE)
        }
        tested <- !is.na(pass) & !is.na(fc) & !is.na(classes)
        for (direction in c("Up", "Down")) {
            hit <- tested & pass == 1 & (if (direction == "Up") fc > 0 else fc < 0)
            for (cl in sort(unique(classes[tested]))) {
                in_class <- tested & classes == cl
                if (sum(in_class) < min_class) next
                a <- sum(hit & in_class)
                b <- sum(hit & !in_class)
                c0 <- sum(!hit & in_class)
                d <- sum(!hit & !in_class & tested)
                ft <- stats::fisher.test(matrix(c(a, c0, b, d), nrow = 2),
                                         alternative = "greater")
                res[[length(res) + 1]] <- data.frame(
                    contrast = label, expression = contrasts$expression[i],
                    direction = direction, lipid_class = cl,
                    n_class = sum(in_class), n_changed = a, n_changed_total = sum(hit),
                    pct_class_changed = round(100 * a / sum(in_class), 1),
                    expected = round(sum(hit) * sum(in_class) / sum(tested), 2),
                    odds_ratio = unname(round(ft$estimate, 3)), p_value = ft$p.value,
                    stringsAsFactors = FALSE)
            }
        }
    }
    if (length(res) == 0) return(NULL)
    out <- do.call(rbind, res)
    out$fdr <- stats::ave(out$p_value, out$contrast, out$direction,
                          FUN = function(p) stats::p.adjust(p, method = "BH"))
    out <- out[order(match(out$contrast, contrasts$label), out$direction, out$p_value), ]
    rownames(out) <- NULL
    out
}


#' Lipids of one contrast placed by total carbons and double bonds
#'
#' Classes with at least \code{min_class} placed lipids and at least one
#' changed lipid are kept, the \code{max_classes} with most changed lipids when
#' there are more.
#'
#' Two things are read from differential analysis, each from where it is kept
#' exactly, and joined by \code{feature_id} rather than by row position: the
#' log2 fold change from the contrast's DE table (the summary only holds a
#' linear fold change rounded to three significant digits), and "changed" from
#' the pass flag of the summary, as in \code{lipid_class_ora_by_contrast()}.
#'
#' @param de_res     DE result with \code{de_tables} and \code{summary_df}.
#' @param label      Contrast label (a name of \code{de_res$de_tables}).
#' @param row_data   Feature annotations with feature_id, total_carbons,
#'   total_double_bonds (summed over all chains of the lipid).
#' @param annotation data.frame(feature_id, lipid_class).
#' @param min_class,max_classes Panel selection, see above.
#' @return data.frame(feature_id, lipid_class, total_carbons,
#'   total_double_bonds, logFC, changed), or NULL when no class qualifies.
lipid_structure_map_data <- function(de_res, label, row_data, annotation,
                                     min_class = 3, max_classes = 24) {
    need <- c("feature_id", "total_carbons", "total_double_bonds")
    if (is.null(row_data) || !all(need %in% colnames(row_data))) return(NULL)
    sdf  <- de_res$summary_df
    pass <- sdf[[paste0("pass.", label)]]
    tbl  <- de_res$de_tables[[label]]
    if (is.null(pass) || is.null(tbl) || !all(c("feature_id", "logFC") %in% colnames(tbl))) {
        stop("lipid structure map: differential analysis has no pass flag or no DE table ",
             "(feature_id, logFC) for contrast '", label, "'.", call. = FALSE)
    }
    ids <- as.character(tbl$feature_id)
    pass <- pass[match(ids, as.character(sdf$feature_id))]
    in_row_data <- match(ids, as.character(row_data$feature_id))
    df <- data.frame(
        feature_id         = ids,
        lipid_class        = annotation$lipid_class[match(ids, annotation$feature_id)],
        total_carbons      = row_data$total_carbons[in_row_data],
        total_double_bonds = row_data$total_double_bonds[in_row_data],
        logFC              = tbl$logFC,
        changed            = !is.na(pass) & pass == 1,
        stringsAsFactors   = FALSE)
    df <- df[!is.na(df$total_carbons) & !is.na(df$total_double_bonds) &
             !is.na(df$logFC) & !is.na(df$lipid_class), , drop = FALSE]
    if (nrow(df) == 0) return(NULL)

    n_class   <- table(df$lipid_class)
    n_changed <- tapply(df$changed, df$lipid_class, sum)[names(n_class)]
    keep <- names(n_class)[n_class >= min_class & n_changed >= 1]
    if (length(keep) == 0) return(NULL)
    keep <- utils::head(keep[order(-n_changed[keep])], max_classes)
    df <- df[df$lipid_class %in% keep, , drop = FALSE]
    rownames(df) <- NULL
    df
}
