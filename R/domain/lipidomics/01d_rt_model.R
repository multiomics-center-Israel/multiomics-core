# R/domain/lipidomics/01d_rt_model.R
#
# Retention-time model per lipid family (QC-only run, 2026-10-08).
#
# In reversed-phase LC the retention time of the members of a lipid family
# follows their acyl composition: RT rises with the total number of carbons and
# falls with every additional double bond, i.e. within one family the lipids
# lie on parallel lines, one line per number of double bonds
#     RT = a + b * carbons + offset(double bonds).
# A lipid that is far from the line of its family is chromatographically
# inconsistent with its annotation (wrong class / chain assignment, carry-over,
# a contaminant that only resembles a lipid) and is proposed for removal.
# Idea after the "Lipid Class RT Model" of LipiDex 2 (Degreaser module); this is
# an independent implementation (the LipiDex 2 source/licence are not public).
#
# Which lipids define the line? None are picked by hand: every lipid of the
# family takes part, and outliers are removed one at a time (worst leave-one-out
# error first, scale = robust MAD with a floor) until none is left; the final
# line is fitted to the remaining lipids and every lipid gets its deviation from
# that line.
#
# Plain ASCII.


#' Family key: lipid class + sub-class marker that shifts the retention time
#' (ether O- / plasmalogen P- prefix, sphingoid base d/t/m, oxidised ";O").
lipid_rt_family <- function(name, lipid_class) {
    nm <- as.character(name)
    sub_marker <- ifelse(grepl("(^|[ _/])P-[0-9]", nm), "P-",
                  ifelse(grepl("(^|[ _/])O-[0-9]", nm), "O-", ""))
    base <- ifelse(grepl("(^|[ _/])t[0-9]+:", nm), "t",
            ifelse(grepl("(^|[ _/])d[0-9]+:", nm), "d",
            ifelse(grepl("(^|[ _/])m[0-9]+:", nm), "m", "")))
    ox <- ifelse(grepl(";O[0-9]*(/|_|$)", nm) & base == "", "ox", "")
    mark <- paste0(sub_marker, base, ox)
    ifelse(nzchar(mark), paste0(lipid_class, " [", mark, "]"), as.character(lipid_class))
}


#' Table for the RT model from row_data (feature_id, Name, lipid_class, RT, ...)
#'
#' @param rt_col name of the retention-time column (auto: "RT [min]", "RT", ...).
#' @param pol_col name of the polarity column (auto: "Polarity", "Ionization_Mode").
#' @return data.frame(feature_id, name, family, carbons, db, rt, polarity) or NULL
#'   when no RT column exists.
lipid_rt_features <- function(row_data, rt_col = NULL, pol_col = NULL) {
    cn <- colnames(row_data)
    rt_col <- rt_col %||% intersect(c("RT [min]", "RT", "Average Measured Retention Time",
                                      "Retention Time", "rt"), cn)[1]
    if (is.na(rt_col) || !rt_col %in% cn) return(NULL)
    pol_col <- pol_col %||% intersect(c("Polarity", "Ionization_Mode", "polarity"), cn)[1]
    ch <- parse_lipid_chains(as.character(row_data$Name))
    cls <- if ("lipid_class" %in% cn) row_data$lipid_class else parse_lipid_class(row_data$Name)
    data.frame(
        feature_id = as.character(row_data$feature_id),
        name       = as.character(row_data$Name),
        family     = lipid_rt_family(row_data$Name, cls),
        carbons    = ch$total_carbons,
        db         = ch$total_double_bonds,
        rt         = suppressWarnings(as.numeric(row_data[[rt_col]])),
        polarity   = if (!is.na(pol_col)) as.character(row_data[[pol_col]]) else NA_character_,
        src        = if ("source_row" %in% cn) as.integer(row_data$source_row) else NA_integer_,
        stringsAsFactors = FALSE
    )
}


# Design matrix: RT ~ carbons + double bonds. One offset per number of double
# bonds ("parallel lines") when every level has on average >= 3 lipids; otherwise
# a linear (n < 15: linear, else quadratic) double-bond term.
.rt_design <- function(d, mode) {
    if (length(unique(d$db)) < 2) return(stats::model.matrix(~ carbons, d))
    switch(mode,
           factor = stats::model.matrix(~ carbons + factor(db), d),
           quad   = stats::model.matrix(~ carbons + db + I(db^2), d),
           stats::model.matrix(~ carbons + db, d))
}


#' Fit one family; returns a data.frame (same rows as d) with fit, deviation, flag
#'
#' @param tol_min  minimal absolute deviation (min) to flag a lipid.
#' @param k        deviation must also exceed k robust standard deviations.
#' @param scale_floor floor for the robust standard deviation (min).
#' @param min_fit  smallest family that is fitted (fewer: shown, not judged).
#' @param max_drop_frac at most this share of the family may be flagged.
lipid_rt_fit_family <- function(d, tol_min = 0.4, k = 3, scale_floor = 0.1,
                                min_fit = 5L, max_drop_frac = 0.4) {
    n <- nrow(d)
    out <- data.frame(fit_rt = rep(NA_real_, n), deviation = NA_real_, flag = FALSE,
                      status = "too few", stringsAsFactors = FALSE)
    ok <- is.finite(d$rt) & is.finite(d$carbons) & is.finite(d$db)
    if (sum(ok) < min_fit) return(out)
    n_db <- length(unique(d$db[ok]))
    mode <- if (n_db > 1 && sum(ok) / n_db >= 3 && sum(ok) >= (2 + (n_db - 1)) + 3) "factor"
            else if (n_db > 2 && sum(ok) >= 15) "quad" else "linear"
    X_all <- .rt_design(d[ok, , drop = FALSE], mode)
    y_all <- d$rt[ok]
    keep <- rep(TRUE, sum(ok))
    max_drop <- floor(max_drop_frac * sum(ok))
    p <- ncol(X_all)
    dropped <- 0L
    repeat {
        if (sum(keep) <= p + 1L || dropped >= max_drop) break
        Xk <- X_all[keep, , drop = FALSE]; yk <- y_all[keep]
        fit <- tryCatch(stats::lm.fit(Xk, yk), error = function(e) NULL)
        if (is.null(fit) || any(is.na(fit$coefficients))) break
        h <- rowSums((Xk %*% solve(crossprod(Xk))) * Xk)
        loo <- fit$residuals / pmax(1 - h, 1e-6)          # leave-one-out errors
        s <- max(1.4826 * stats::median(abs(loo - stats::median(loo))), scale_floor)
        w <- which.max(abs(loo))
        if (abs(loo[w]) > max(k * s, tol_min)) {
            keep[which(keep)[w]] <- FALSE; dropped <- dropped + 1L
        } else break
    }
    beta <- tryCatch(stats::lm.fit(X_all[keep, , drop = FALSE], y_all[keep])$coefficients,
                     error = function(e) NULL)
    if (is.null(beta) || any(is.na(beta))) return(out)
    pred <- as.numeric(X_all %*% beta)
    dev  <- y_all - pred
    inl_res <- dev[keep]
    s_fin <- max(1.4826 * stats::median(abs(inl_res - stats::median(inl_res))), scale_floor)
    flag  <- !keep | abs(dev) > max(k * s_fin, tol_min)
    out$fit_rt[ok]    <- pred
    out$deviation[ok] <- dev
    out$flag[ok]      <- flag
    out$status[ok]    <- if (sum(ok) < 8L) "low confidence (n<8)" else "fitted"
    # fitted line of every double-bond level (2 points each; x = RT, y = carbons + db in the plot)
    dbs <- sort(unique(d$db[ok])); cr <- range(d$carbons[ok])
    newd <- data.frame(carbons = rep(cr, times = length(dbs)), db = rep(dbs, each = 2))
    ln <- data.frame(db = newd$db, carbons = newd$carbons,
                     rt = as.numeric(.rt_design(newd, mode) %*% beta))
    attr(out, "lines") <- ln
    attr(out, "db_model") <- mode
    out
}


#' RT model for all families
#'
#' @param feats result of lipid_rt_features().
#' @param by_polarity fit separately per polarity (default: only when RTs differ).
#' @return list(table = feats + fit columns + group, params)
lipid_rt_model <- function(feats, tol_min = 0.4, k = 3, scale_floor = 0.1,
                           min_fit = 5L, by_polarity = TRUE) {
    if (is.null(feats) || nrow(feats) == 0) return(NULL)
    feats$group <- if (by_polarity && !all(is.na(feats$polarity)))
        paste0(feats$family, " (", feats$polarity, ")") else feats$family
    res <- vector("list", length(unique(feats$group))); names(res) <- unique(feats$group)
    out <- feats
    out$fit_rt <- NA_real_; out$deviation <- NA_real_; out$flag <- FALSE; out$status <- "too few"
    lines <- list()
    for (g in names(res)) {
        i <- which(feats$group == g)
        f <- lipid_rt_fit_family(feats[i, , drop = FALSE], tol_min, k, scale_floor, min_fit)
        out[i, c("fit_rt", "deviation", "flag", "status")] <- f
        ln <- attr(f, "lines")
        if (!is.null(ln)) lines[[g]] <- cbind(group = g, ln, stringsAsFactors = FALSE)
    }
    list(table = out, lines = if (length(lines)) do.call(rbind, lines) else NULL,
         params = list(tol_min = tol_min, k = k, scale_floor = scale_floor,
                                    min_fit = min_fit, by_polarity = by_polarity))
}
