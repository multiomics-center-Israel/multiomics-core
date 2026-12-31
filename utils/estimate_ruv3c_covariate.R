#!/usr/bin/env Rscript
#' Estimate the RUV-III-C unwanted factor W as a sample covariate for limma
#'
#' Runs RUV-III-C (\code{RUVIIIC::RUVIII_C}) on a protein matrix, recovers the
#' unwanted factor W it removed, and writes it into a copy of the sample sheet
#' as columns \code{ruv3c_W1..ruv3c_Wk}. The pipeline then fits W next to the
#' groups, on the uncorrected values:
#'
#'   modes.proteomics.de.covariates: [ruv3c_W1]
#'
#' Fitting W as a covariate, rather than running limma on the RUV-corrected
#' matrix, lets limma estimate each protein's W coefficient and charge its
#' degree of freedom. On the corrected matrix those are treated as free, which
#' makes the calls overconfident when W overlaps the groups.
#'
#' This runs by hand, outside {targets}: the pipeline never loads RUVIIIC, and
#' choosing the negative-control proteins is a per-project decision that stays
#' with the analyst (pass them as a file).
#'
#' Why W is rebuilt. RUVIII_C returns only the corrected matrix. For a protein
#' observed in every sample, RUVIII_C's correction is Y - W alpha with
#'   Y0 = Y with missing values set to 0,
#'   P  = I - M (M'M)^-1 M'           (removes the group means),
#'   Uk = top-k eigenvectors of P Y0 Y0' P (all proteins, not just controls),
#'   W  = Y_ctl a' (a a')^-1 with a = Uk' Y_ctl,
#'   alpha = Uk' Y.
#' This script rebuilds W that way and stops unless Y - W alpha reproduces
#' RUVIII_C's output on the fully observed proteins, so the W it writes is the
#' one RUVIII_C used, not an approximation of it.
#'
#' Usage:
#'   Rscript utils/estimate_ruv3c_covariate.R \
#'     --matrix <pg_matrix.tsv> \
#'     --metadata <samples.csv> \
#'     --controls <control_protein_groups.txt> \
#'     --output <samples_with_ruv3c.csv>
#'
#' Options (defaults in brackets):
#'   --id-col <name>       protein id column of the matrix [Protein.Group]
#'   --sample-col <name>   sample id column of the sample sheet [SampleID]
#'   --group-col <name>    replicate group column (RUV-III's M) [group]
#'   --k <int>             number of unwanted factors [1]
#'   --scale-in <linear|log2>  scale of the matrix values [linear]
#'   --min-obs <int>       keep proteins observed in >= this many samples [3]
#'   --compare-cols <a,b>  numeric sample-sheet columns to correlate with W,
#'                         e.g. depth measures [none]
#'   --tol <num>           largest allowed difference in the W check [1e-6]
#'   --no-scale            write W unscaled (scaling does not change limma
#'                         results; it only makes the coefficient readable)
#'
#' The controls file holds one protein id per line; a first line equal to
#' --id-col is read as a header. Controls must be observed in every sample.
#'
#' Besides the sample sheet, writes <output stem>_check.tsv: for each factor,
#' the reconstruction check, R^2 of W on the groups (how much of W the design
#' already explains), and Pearson and Spearman correlations with
#' --compare-cols.
#'
#' Needs RUVIIIC, which is not in renv.lock; install it into your own library
#' (CRAN: install.packages("RUVIIIC")). Run from a folder outside the repo,
#' renv is not activated, so a copy installed in the renv library is found only
#' with R_LIBS pointing at it. The sign of each eigenvector is
#' arbitrary; it is fixed here so the largest |W| entry is positive.
#'
#' @examples
#' # From R:
#' source("utils/estimate_ruv3c_covariate.R")
#' Y <- prepare_ruv3c_matrix(read_ruv3c_matrix("pg_matrix.tsv", samples = c("S1", "S2")))

# ==============================================================================
# INPUTS
# ==============================================================================

#' Read a protein-by-sample intensity table
#'
#' @param path Tab-separated table with one row per protein.
#' @param samples Sample columns to keep, in this order.
#' @param id_col Column holding the protein ids.
#' @return Numeric matrix, proteins x samples, rownames = protein ids. Values
#'   that do not parse as numbers become NA.
read_ruv3c_matrix <- function(path, samples, id_col = "Protein.Group") {
    raw <- utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    if (!id_col %in% names(raw)) {
        stop("Column '", id_col, "' is not in ", path,
             ". Pass the protein id column with --id-col.", call. = FALSE)
    }
    missing <- setdiff(samples, names(raw))
    if (length(missing) > 0) {
        stop(length(missing), " sample(s) of the sample sheet have no column in ",
             path, ": ", paste(utils::head(missing, 5), collapse = ", "),
             if (length(missing) > 5) ", ...", call. = FALSE)
    }
    if (anyDuplicated(raw[[id_col]])) {
        stop("Protein ids in '", id_col, "' are not unique in ", path, call. = FALSE)
    }
    x <- vapply(raw[samples], function(v) suppressWarnings(as.numeric(v)),
                numeric(nrow(raw)))
    x <- matrix(x, nrow = nrow(raw), dimnames = list(raw[[id_col]], samples))
    x
}

#' Turn an intensity matrix into RUV-III-C's input
#'
#' @param x Numeric matrix, proteins x samples.
#' @param scale_in "linear" (values are log2-transformed; zero, negative and
#'   non-finite values become NA, as DIA-NN writes 0 for not observed) or
#'   "log2" (values used as given; non-finite become NA).
#' @param min_obs Keep proteins observed in at least this many samples.
#' @return Numeric matrix, samples x proteins, log2 scale, the orientation
#'   RUVIII_C expects.
prepare_ruv3c_matrix <- function(x, scale_in = c("linear", "log2"), min_obs = 3L) {
    scale_in <- match.arg(scale_in)
    if (scale_in == "linear") {
        x[!is.finite(x) | x <= 0] <- NA_real_
        x <- log2(x)
    } else {
        x[!is.finite(x)] <- NA_real_
    }
    Y <- t(x)
    keep <- colSums(!is.na(Y)) >= min_obs
    if (!any(keep)) {
        stop("No protein is observed in at least ", min_obs, " samples.", call. = FALSE)
    }
    Y[, keep, drop = FALSE]
}

#' Build RUV-III's replicate matrix M from the sample sheet
#'
#' @param meta Sample sheet (data frame).
#' @param samples Sample ids, in the row order of Y.
#' @param sample_col Column of \code{meta} holding the sample ids.
#' @param group_col Column of \code{meta} holding the replicate groups.
#' @return 0/1 matrix, samples x groups, rownames = \code{samples}.
ruv3c_design <- function(meta, samples, sample_col = "SampleID", group_col = "group") {
    for (col in c(sample_col, group_col)) {
        if (!col %in% names(meta)) {
            stop("Column '", col, "' is not in the sample sheet.", call. = FALSE)
        }
    }
    idx <- match(samples, as.character(meta[[sample_col]]))
    if (anyNA(idx)) {
        stop("Sample(s) missing from the sample sheet: ",
             paste(samples[is.na(idx)], collapse = ", "), call. = FALSE)
    }
    g <- factor(meta[[group_col]][idx])
    if (anyNA(g)) stop("Column '", group_col, "' has missing values.", call. = FALSE)
    M <- stats::model.matrix(~ 0 + g)
    dimnames(M) <- list(samples, levels(g))
    attr(M, "assign") <- NULL
    attr(M, "contrasts") <- NULL
    M
}

#' Read the negative-control protein ids
#'
#' @param path Text file, one id per line.
#' @param id_col A first line equal to this is treated as a header.
#' @return Character vector of ids.
read_ruv3c_controls <- function(path, id_col = "Protein.Group") {
    ids <- trimws(readLines(path, warn = FALSE))
    if (length(ids) > 0 && ids[1] == id_col) ids <- ids[-1]
    unique(ids[nzchar(ids)])
}

# ==============================================================================
# ESTIMATION
# ==============================================================================

#' Rebuild the W that RUVIII_C uses for fully observed proteins
#'
#' @param Y Numeric matrix, samples x proteins, may contain NA.
#' @param M Replicate matrix from \code{ruv3c_design()}.
#' @param k Number of unwanted factors.
#' @param controls Control protein ids; columns of Y, fully observed.
#' @return List with \code{W} (samples x k) and \code{Uk} (samples x k).
rebuild_ruv3c_w <- function(Y, M, k, controls) {
    Y0 <- Y
    Y0[is.na(Y0)] <- 0
    P <- diag(nrow(M)) - M %*% solve(crossprod(M)) %*% t(M)
    Uk <- eigen(P %*% tcrossprod(Y0) %*% t(P), symmetric = TRUE)$vectors[, seq_len(k), drop = FALSE]
    Yc <- Y[, controls, drop = FALSE]
    ac <- t(Uk) %*% Yc
    W <- Yc %*% t(ac) %*% solve(ac %*% t(ac))
    dimnames(W) <- list(rownames(Y), paste0("ruv3c_W", seq_len(k)))
    list(W = W, Uk = Uk)
}

#' Run RUV-III-C and return its unwanted factor W
#'
#' @param Y Numeric matrix, samples x proteins, log2, may contain NA.
#' @param M Replicate matrix from \code{ruv3c_design()}, rows in Y's order.
#' @param k Number of unwanted factors.
#' @param controls Control protein ids. Ids not in Y are dropped with a
#'   message; the rest must be fully observed.
#' @param tol Largest allowed absolute difference between Y - W alpha and
#'   RUVIII_C's corrected values on the fully observed proteins.
#' @return List with \code{W} (samples x k, sign fixed so each column's
#'   largest absolute entry is positive), \code{corrected} (RUVIII_C's
#'   output) and \code{check} (one-row data frame: n_controls,
#'   n_full_proteins, max_abs_diff, median_abs_diff).
estimate_ruv3c_w <- function(Y, M, k = 1L, controls, tol = 1e-6) {
    if (!identical(rownames(Y), rownames(M))) {
        stop("Rows of Y and M are not the same samples in the same order.", call. = FALSE)
    }
    k <- as.integer(k)
    if (is.na(k) || k < 1L || k > nrow(Y) - ncol(M)) {
        stop("k = ", k, " is out of range: it must be between 1 and samples minus ",
             "groups (", nrow(Y) - ncol(M), ").", call. = FALSE)
    }

    absent <- setdiff(controls, colnames(Y))
    if (length(absent) > 0) {
        message("  ", length(absent), " control id(s) not in the filtered matrix, dropped.")
    }
    controls <- intersect(controls, colnames(Y))
    if (length(controls) <= k) {
        stop("Only ", length(controls), " control protein(s) are in the matrix; ",
             "RUV-III-C needs more than k = ", k, ".", call. = FALSE)
    }
    partial <- controls[colSums(is.na(Y[, controls, drop = FALSE])) > 0]
    if (length(partial) > 0) {
        stop(length(partial), " control protein(s) are missing in some samples, e.g. ",
             paste(utils::head(partial, 3), collapse = ", "),
             ". RUV-III-C needs controls observed in every sample; ",
             "drop them from the controls file.", call. = FALSE)
    }

    if (!requireNamespace("RUVIIIC", quietly = TRUE)) {
        stop("This utility needs the RUVIIIC package, which is not in renv.lock. ",
             "Install it into your own library (install.packages(\"RUVIIIC\")) ",
             "and run again.", call. = FALSE)
    }

    corrected <- RUVIIIC::RUVIII_C(k = k, Y = Y, M = M, toCorrect = colnames(Y),
                                   controls = controls, progress = FALSE)
    corrected <- corrected[rownames(Y), colnames(Y), drop = FALSE]

    rb <- rebuild_ruv3c_w(Y, M, k, controls)
    full <- colnames(Y)[colSums(is.na(Y)) == 0]
    if (length(full) == 0) {
        stop("No protein is observed in every sample, so W cannot be checked ",
             "against RUVIII_C.", call. = FALSE)
    }
    Yf <- Y[, full, drop = FALSE]
    gap <- abs((Yf - rb$W %*% (t(rb$Uk) %*% Yf)) - corrected[, full, drop = FALSE])
    check <- data.frame(n_controls = length(controls), n_full_proteins = length(full),
                        max_abs_diff = max(gap), median_abs_diff = stats::median(gap))
    if (!is.finite(check$max_abs_diff) || check$max_abs_diff > tol) {
        stop("The rebuilt W does not reproduce RUVIII_C's correction (largest ",
             "difference ", signif(check$max_abs_diff, 3), ", allowed ", tol, "). ",
             "The RUVIIIC version may compute W differently; the W written would ",
             "not be the one RUVIII_C used, so nothing was written.", call. = FALSE)
    }

    W <- rb$W
    for (j in seq_len(ncol(W))) {
        if (W[which.max(abs(W[, j])), j] < 0) W[, j] <- -W[, j]
    }
    list(W = W, corrected = corrected, check = check)
}

# ==============================================================================
# OUTPUTS
# ==============================================================================

#' Describe each W column against the design and chosen sample variables
#'
#' @param W Matrix, samples x k, from \code{estimate_ruv3c_w()}.
#' @param meta Sample sheet.
#' @param sample_col,group_col Sample id and group columns of \code{meta}.
#' @param compare_cols Numeric columns of \code{meta} to correlate with W.
#' @return Data frame, one row per W column and variable: factor, variable,
#'   n, r_squared (group rows only), pearson_r, pearson_p, spearman_rho,
#'   spearman_p.
describe_ruv3c_w <- function(W, meta, sample_col = "SampleID", group_col = "group",
                             compare_cols = character(0)) {
    m <- meta[match(rownames(W), as.character(meta[[sample_col]])), , drop = FALSE]
    rows <- list()
    for (j in colnames(W)) {
        w <- W[, j]
        fit <- stats::lm(w ~ factor(m[[group_col]]))
        rows[[length(rows) + 1]] <- data.frame(
            factor = j, variable = group_col, n = length(w),
            r_squared = summary(fit)$r.squared,
            pearson_r = NA_real_, pearson_p = NA_real_,
            spearman_rho = NA_real_, spearman_p = NA_real_)
        for (v in compare_cols) {
            if (!v %in% names(m)) {
                stop("--compare-cols: '", v, "' is not in the sample sheet.", call. = FALSE)
            }
            x <- suppressWarnings(as.numeric(m[[v]]))
            ok <- is.finite(x) & is.finite(w)
            out <- data.frame(factor = j, variable = v, n = sum(ok), r_squared = NA_real_,
                              pearson_r = NA_real_, pearson_p = NA_real_,
                              spearman_rho = NA_real_, spearman_p = NA_real_)
            if (sum(ok) >= 3) {
                pr <- stats::cor.test(w[ok], x[ok])
                sr <- suppressWarnings(stats::cor.test(w[ok], x[ok], method = "spearman",
                                                       exact = FALSE))
                out$pearson_r <- unname(pr$estimate)
                out$pearson_p <- pr$p.value
                out$spearman_rho <- unname(sr$estimate)
                out$spearman_p <- sr$p.value
            }
            rows[[length(rows) + 1]] <- out
        }
    }
    do.call(rbind, rows)
}

#' Add W columns to the sample sheet
#'
#' @param meta Sample sheet.
#' @param W Matrix, samples x k, rownames = sample ids.
#' @param sample_col Sample id column of \code{meta}.
#' @param scale Centre and scale each W column (limma results do not change).
#' @return \code{meta} with one column per W column, matched by sample id;
#'   samples of \code{meta} not in W get NA. Existing columns of the same
#'   name are replaced.
add_ruv3c_covariates <- function(meta, W, sample_col = "SampleID", scale = TRUE) {
    if (scale) W <- base::scale(W)
    idx <- match(as.character(meta[[sample_col]]), rownames(W))
    for (j in colnames(W)) meta[[j]] <- unname(W[idx, j])
    meta
}

#' Read the matrix, sample sheet and controls, estimate W and write the outputs
#'
#' @param matrix_path,metadata_path,controls_path,output_path File paths.
#' @param id_col,sample_col,group_col Column names (see the usage block).
#' @param k Number of unwanted factors.
#' @param scale_in "linear" or "log2".
#' @param min_obs Minimum number of samples a protein must be observed in.
#' @param compare_cols Sample-sheet columns to correlate with W.
#' @param tol Tolerance of the W check.
#' @param scale Scale the written W columns.
#' @return Invisibly, the list from \code{estimate_ruv3c_w()} plus
#'   \code{describe} (the check table) and \code{meta} (the written sheet).
run_ruv3c_covariate <- function(matrix_path, metadata_path, controls_path, output_path,
                                id_col = "Protein.Group", sample_col = "SampleID",
                                group_col = "group", k = 1L, scale_in = "linear",
                                min_obs = 3L, compare_cols = character(0),
                                tol = 1e-6, scale = TRUE) {
    is_csv <- grepl("\\.csv$", metadata_path, ignore.case = TRUE)
    meta <- if (is_csv) {
        utils::read.csv(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
    } else {
        utils::read.delim(metadata_path, check.names = FALSE, stringsAsFactors = FALSE)
    }
    if (!sample_col %in% names(meta)) {
        stop("Column '", sample_col, "' is not in ", metadata_path,
             ". Pass the sample id column with --sample-col.", call. = FALSE)
    }
    samples <- as.character(meta[[sample_col]])

    Y <- prepare_ruv3c_matrix(read_ruv3c_matrix(matrix_path, samples, id_col),
                              scale_in = scale_in, min_obs = min_obs)
    M <- ruv3c_design(meta, rownames(Y), sample_col, group_col)
    controls <- read_ruv3c_controls(controls_path, id_col)
    message("RUV-III-C: ", nrow(Y), " samples, ", ncol(Y), " proteins, ",
            ncol(M), " groups, ", length(controls), " control ids, k = ", k)

    res <- estimate_ruv3c_w(Y, M, k, controls, tol)
    desc <- describe_ruv3c_w(res$W, meta, sample_col, group_col, compare_cols)
    res$describe <- cbind(desc, res$check[rep(1, nrow(desc)), ], row.names = NULL)
    res$meta <- add_ruv3c_covariates(meta, res$W, sample_col, scale)

    if (grepl("\\.csv$", output_path, ignore.case = TRUE)) {
        utils::write.csv(res$meta, output_path, row.names = FALSE)
    } else {
        utils::write.table(res$meta, output_path, sep = "\t", quote = FALSE, row.names = FALSE)
    }
    check_path <- paste0(tools::file_path_sans_ext(output_path), "_check.tsv")
    utils::write.table(res$describe, check_path, sep = "\t", quote = FALSE, row.names = FALSE)
    message("Wrote ", output_path, " (columns ", paste(colnames(res$W), collapse = ", "),
            ") and ", check_path)
    invisible(res)
}

# ==============================================================================
# CLI
# ==============================================================================

# sys.nframe() == 0 only at the top level of an Rscript call, so `source()`ing
# this file (from a test, or from an R session) gets the functions without
# running anything.
if (!interactive() && sys.nframe() == 0) {
    args <- commandArgs(trailingOnly = TRUE)
    get_arg <- function(flag, default = NULL) {
        i <- match(flag, args)
        if (is.na(i) || i == length(args)) default else args[i + 1L]
    }
    required <- function(flag) {
        v <- get_arg(flag)
        if (is.null(v)) {
            stop(flag, " is required. See the usage block at the top of this file.",
                 call. = FALSE)
        }
        v
    }
    compare <- get_arg("--compare-cols")
    run_ruv3c_covariate(
        matrix_path   = required("--matrix"),
        metadata_path = required("--metadata"),
        controls_path = required("--controls"),
        output_path   = required("--output"),
        id_col        = get_arg("--id-col", "Protein.Group"),
        sample_col    = get_arg("--sample-col", "SampleID"),
        group_col     = get_arg("--group-col", "group"),
        k             = as.integer(get_arg("--k", "1")),
        scale_in      = get_arg("--scale-in", "linear"),
        min_obs       = as.integer(get_arg("--min-obs", "3")),
        compare_cols  = if (is.null(compare)) character(0) else
                            strsplit(compare, ",", fixed = TRUE)[[1]],
        tol           = as.numeric(get_arg("--tol", "1e-6")),
        scale         = !"--no-scale" %in% args
    )
}
