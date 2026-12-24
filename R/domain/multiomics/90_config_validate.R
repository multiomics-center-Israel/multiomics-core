#' Resolve the multi-omics condition column
#'
#' The one reading of which metadata column holds the sample condition, shared
#' by every multi-omics step so that all of them use the same column:
#' \code{modes$multiomics$condition_column}, then
#' \code{design$condition_column}, then \code{"condition"}.
#'
#' @param config Full pipeline config.
#' @return The condition column name (a single string).
#' @examples
#' resolve_multiomics_condition_column(list(design = list(condition_column = "group")))
resolve_multiomics_condition_column <- function(config) {
    config$modes$multiomics$condition_column %||%
        config$design$condition_column %||%
        "condition"
}

#' Validate multi-omics configuration
#'
#' Checks that multi-omics config contains all required fields and that
#' at least 2 omics modes are configured.
#'
#' @param multiomics_cfg Config object at config$modes$multiomics
#' @return Invisibly returns the validated multiomics config section, with
#'   defaults applied; the caller assigns it back to config$modes$multiomics.
#'   Stops on error.
validate_multiomics_config <- function(multiomics_cfg) {

    if (is.null(multiomics_cfg)) {
        stop("config$modes$multiomics is NULL", call. = FALSE)
    }

    # Bundle mode reads finished omics bundles and runs the data-driven engines
    # only. Its rules are its own (validate_multiomics_bundle_config()); no
    # legacy default is written into its config -- an absent
    # integration$methods means all three engines, not DIABLO and SNF.
    if (!is.null(multiomics_cfg$bundles)) {
        validate_multiomics_bundle_config(multiomics_cfg)
        return(invisible(multiomics_cfg))
    }

    # Check for required integration config
    if (is.null(multiomics_cfg$integration)) {
        stop(
            "config$modes$multiomics$integration is required. ",
            "Must specify integration methods (e.g., DIABLO, SNF)",
            call. = FALSE
        )
    }

    # Check that at least one integration method is enabled
    methods <- multiomics_cfg$integration$methods
    if (is.null(methods) || length(methods) == 0) {
        warning(
            "No integration methods specified in config$modes$multiomics$integration$methods. ",
            "Defaulting to: DIABLO, SNF"
        )
        multiomics_cfg$integration$methods <- c("DIABLO", "SNF")
    }

    # Validate method names
    valid_methods <- c("DIABLO", "SNF", "MOFA2")  # MOFA2 deferred for now
    invalid_methods <- setdiff(methods, valid_methods)
    if (length(invalid_methods) > 0) {
        stop(
            "Invalid integration method(s): ", paste(invalid_methods, collapse = ", "), "\n",
            "Valid methods: ", paste(valid_methods, collapse = ", "),
            call. = FALSE
        )
    }

    # Validate DIABLO config if specified
    if ("DIABLO" %in% methods) {
        diablo_cfg <- multiomics_cfg$integration$diablo %||% list()

        if (is.null(diablo_cfg$ncomp)) {
            message("  DIABLO ncomp not specified, defaulting to 2")
            multiomics_cfg$integration$diablo$ncomp <- 2
            diablo_cfg$ncomp <- 2
        }

        if (diablo_cfg$ncomp < 1 || diablo_cfg$ncomp > 10) {
            warning("DIABLO ncomp should be between 1 and 10; got ", diablo_cfg$ncomp)
        }
    }

    # Validate SNF config if specified
    if ("SNF" %in% methods) {
        snf_cfg <- multiomics_cfg$integration$snf %||% list()

        if (is.null(snf_cfg$K)) {
            message("  SNF K (neighbors) not specified, defaulting to 20")
            multiomics_cfg$integration$snf$K <- 20
        }

        if (is.null(snf_cfg$n_clusters)) {
            message("  SNF n_clusters not specified, defaulting to 2")
            multiomics_cfg$integration$snf$n_clusters <- 2
        }
    }

    # Validate MOFA2 config if specified
    if ("MOFA2" %in% methods) {
        mofa2_cfg <- multiomics_cfg$integration$mofa2 %||% list()

        if (is.null(mofa2_cfg$num_factors)) {
            message("  MOFA2 num_factors not specified, defaulting to 10")
            multiomics_cfg$integration$mofa2$num_factors <- 10
        } else if (mofa2_cfg$num_factors < 1 || mofa2_cfg$num_factors > 50) {
            warning("MOFA2 num_factors should be between 1 and 50; got ", mofa2_cfg$num_factors)
        }

        valid_conv_modes <- c("fast", "medium", "slow")
        if (!is.null(mofa2_cfg$convergence_mode) &&
            !(mofa2_cfg$convergence_mode %in% valid_conv_modes)) {
            stop("MOFA2 convergence_mode must be one of: ", paste(valid_conv_modes, collapse = ", "))
        }

        if (is.null(mofa2_cfg$seed)) {
            multiomics_cfg$integration$mofa2$seed <- 42
        }
    }

    # Validate foundational config
    found_cfg <- multiomics_cfg$foundational %||% list()
    if (is.null(found_cfg$run_foundational)) {
        multiomics_cfg$foundational$run_foundational <- TRUE
    }
    if (is.null(found_cfg$correlation_method)) {
        multiomics_cfg$foundational$correlation_method <- "spearman"
    }
    if (is.null(found_cfg$top_variable_features)) {
        multiomics_cfg$foundational$top_variable_features <- 500
    }

    # Validate consensus config
    cons_cfg <- multiomics_cfg$consensus %||% list()
    if (is.null(cons_cfg$compare_methods)) {
        multiomics_cfg$consensus$compare_methods <- TRUE
    }

    # Validate stability config
    stab_cfg <- multiomics_cfg$stability %||% list()
    if (is.null(stab_cfg$run_stability)) {
        multiomics_cfg$stability$run_stability <- FALSE
    }
    if (is.null(stab_cfg$n_bootstrap)) {
        multiomics_cfg$stability$n_bootstrap <- 100
    }

    # Validate enrichment multigsea config
    enrich_cfg <- multiomics_cfg$enrichment %||% list()
    mg_cfg <- enrich_cfg$multigsea %||% list()
    if (is.null(mg_cfg$run_multigsea)) {
        multiomics_cfg$enrichment$multigsea$run_multigsea <- TRUE
    }
    if (is.null(mg_cfg$pvalue_threshold)) {
        multiomics_cfg$enrichment$multigsea$pvalue_threshold <- 0.05
    }

    # Validate cross-omics lookup config: each layer's top pathways read in the
    # other layers. Off by default (exploratory); see .cross_lookup_config().
    lk_cfg <- enrich_cfg$cross_lookup %||% list()
    if (is.null(lk_cfg$enabled)) {
        multiomics_cfg$enrichment$cross_lookup$enabled <- FALSE
    }
    if (is.null(lk_cfg$top_n)) {
        multiomics_cfg$enrichment$cross_lookup$top_n <- 15
    }

    # Validate loadings enrichment config: GSEA over the signed DIABLO loadings
    # and MOFA2 weights unless a project asks for the top-feature ORA.
    ld_cfg <- enrich_cfg$loadings %||% list()
    ld_method <- tolower(as.character(ld_cfg$method %||% "gsea")[1])
    if (!ld_method %in% c("gsea", "ora")) {
        stop("modes.multiomics.enrichment.loadings.method must be \"gsea\" ",
             "(rank every feature by its signed loading) or \"ora\" (top features ",
             "by absolute loading), not \"", ld_cfg$method, "\".", call. = FALSE)
    }
    multiomics_cfg$enrichment$loadings$method <- ld_method
    if (is.null(ld_cfg$min_size)) {
        multiomics_cfg$enrichment$loadings$min_size <- 10
    }
    if (is.null(ld_cfg$max_size)) {
        multiomics_cfg$enrichment$loadings$max_size <- 500
    }
    # A bad bound would otherwise become NA downstream, error inside the
    # per-integration tryCatch, and read as "no pathways scored".
    ld_min <- multiomics_cfg$enrichment$loadings$min_size
    ld_max <- multiomics_cfg$enrichment$loadings$max_size
    is_size <- function(x) {
        is.numeric(x) && length(x) == 1 && is.finite(x) && x >= 1 && x == round(x)
    }
    if (!is_size(ld_min) || !is_size(ld_max)) {
        stop("modes.multiomics.enrichment.loadings.min_size and max_size must be ",
             "positive whole numbers, got min_size = ", format(ld_min),
             ", max_size = ", format(ld_max), ".", call. = FALSE)
    }
    if (ld_min > ld_max) {
        stop("modes.multiomics.enrichment.loadings.min_size (", ld_min, ") is larger ",
             "than max_size (", ld_max, "); no gene set could be tested.",
             call. = FALSE)
    }

    # Validate the enzyme-metabolite pair table: which measured metabolites the
    # changed enzymes could act on, by KEGG annotation. Off by default, since it
    # reaches KEGG; the section is skipped, not failed, when KEGG cannot be
    # reached. Every flag must be a real TRUE/FALSE: "no" or "false" as a string
    # would otherwise be read as switched on.
    em_cfg <- enrich_cfg$enzyme_metabolite %||% list()
    em_defaults <- c(enabled = FALSE, enzyme_hits_only = TRUE,
                     require_shared_pathway = TRUE,
                     drop_currency_metabolites = TRUE, list_unpaired_enzymes = TRUE)
    # A misspelt switch would otherwise be ignored and its default used.
    em_unknown <- setdiff(names(em_cfg), names(em_defaults))
    if (length(em_unknown) > 0) {
        stop("Unknown key(s) in modes.multiomics.enrichment.enzyme_metabolite: ",
             paste(em_unknown, collapse = ", "), ". Known keys: ",
             paste(names(em_defaults), collapse = ", "), ".", call. = FALSE)
    }
    for (key in names(em_defaults)) {
        val <- em_cfg[[key]]
        if (is.null(val)) {
            multiomics_cfg$enrichment$enzyme_metabolite[[key]] <- em_defaults[[key]]
        } else if (!(is.logical(val) && length(val) == 1 && !is.na(val))) {
            stop("modes.multiomics.enrichment.enzyme_metabolite.", key,
                 " must be true or false, not ",
                 paste(format(unlist(val)), collapse = ", "), ".", call. = FALSE)
        }
    }

    # Validate pathview config
    pv_cfg <- enrich_cfg$pathview %||% list()
    if (is.null(pv_cfg$run_pathview)) {
        multiomics_cfg$enrichment$pathview$run_pathview <- TRUE
    }
    if (is.null(pv_cfg$top_n)) {
        multiomics_cfg$enrichment$pathview$top_n <- 5
    }

    # Validate the GO hierarchy figure: the GO sub-graph above each gene-based
    # layer's significant GO fgsea terms. Off by default. A key it does not know
    # would otherwise be ignored and its default used.
    gh_cfg <- multiomics_cfg$go_hierarchy %||% list()
    gh_defaults <- list(enabled = FALSE, ontologies = list("GO_BP"), fdr = 0.05,
                        max_seed_terms = 30L, max_nodes = 120L,
                        ancestors = "shortest_path")
    gh_unknown <- setdiff(names(gh_cfg), names(gh_defaults))
    if (length(gh_unknown) > 0) {
        stop("Unknown key(s) in modes.multiomics.go_hierarchy: ",
             paste(gh_unknown, collapse = ", "), ". Known keys: ",
             paste(names(gh_defaults), collapse = ", "), ".", call. = FALSE)
    }
    for (key in names(gh_defaults)) {
        if (is.null(gh_cfg[[key]])) {
            multiomics_cfg$go_hierarchy[[key]] <- gh_defaults[[key]]
        }
    }
    gh_cfg <- multiomics_cfg$go_hierarchy
    if (!(is.logical(gh_cfg$enabled) && length(gh_cfg$enabled) == 1 &&
          !is.na(gh_cfg$enabled))) {
        stop("modes.multiomics.go_hierarchy.enabled must be true or false, not ",
             paste(format(unlist(gh_cfg$enabled)), collapse = ", "), ".", call. = FALSE)
    }
    gh_onts <- as.character(unlist(gh_cfg$ontologies, use.names = FALSE))
    if (length(gh_onts) == 0 || !all(gh_onts %in% c("GO_BP", "GO_MF", "GO_CC"))) {
        stop("modes.multiomics.go_hierarchy.ontologies must list one or more of ",
             "GO_BP, GO_MF, GO_CC, got: ", paste(gh_onts, collapse = ", "), ".",
             call. = FALSE)
    }
    gh_fdr <- gh_cfg$fdr
    if (!(is.numeric(gh_fdr) && length(gh_fdr) == 1 && is.finite(gh_fdr) &&
          gh_fdr > 0 && gh_fdr <= 1)) {
        stop("modes.multiomics.go_hierarchy.fdr must be a number in (0, 1], got ",
             format(gh_fdr), ".", call. = FALSE)
    }
    for (key in c("max_seed_terms", "max_nodes")) {
        if (!is_size(gh_cfg[[key]])) {
            stop("modes.multiomics.go_hierarchy.", key, " must be a positive whole ",
                 "number, got ", format(gh_cfg[[key]]), ".", call. = FALSE)
        }
    }
    if (!(is.character(gh_cfg$ancestors) && length(gh_cfg$ancestors) == 1 &&
          gh_cfg$ancestors %in% c("shortest_path", "all"))) {
        stop("modes.multiomics.go_hierarchy.ancestors must be \"shortest_path\" or ",
             "\"all\", got ", paste(format(unlist(gh_cfg$ancestors)), collapse = ", "),
             ".", call. = FALSE)
    }

    # Validate feature selection config
    feat_cfg <- multiomics_cfg$feature_selection %||% list()
    if (is.null(feat_cfg$method)) {
        message("  Feature selection method not specified, defaulting to 'variance'")
        multiomics_cfg$feature_selection$method <- "variance"
    }

    if (is.null(feat_cfg$top_n)) {
        message("  Feature selection top_n not specified, defaulting to 500")
        multiomics_cfg$feature_selection$top_n <- 500
    }

    # Validate per-omics feature counts (if provided)
    if (!is.null(feat_cfg$per_omics)) {
        if (!is.list(feat_cfg$per_omics)) {
            stop("feature_selection$per_omics must be a named list (omics_name: count)", call. = FALSE)
        }
        for (nm in names(feat_cfg$per_omics)) {
            val <- feat_cfg$per_omics[[nm]]
            if (!is.numeric(val) || val < 1) {
                stop(sprintf("feature_selection$per_omics$%s must be a positive number, got: %s", nm, val),
                     call. = FALSE)
            }
        }
        message(sprintf("  Per-omics feature counts: %s",
                paste(sprintf("%s=%d", names(feat_cfg$per_omics),
                              unlist(feat_cfg$per_omics)), collapse = ", ")))
    }

    # Check for condition column (needed for supervised methods like DIABLO)
    if ("DIABLO" %in% methods && is.null(multiomics_cfg$condition_column)) {
        warning(
            "DIABLO requires config$modes$multiomics$condition_column. ",
            "Will attempt to use config$design$condition_column as fallback."
        )
    }

    message("Multi-omics config validation passed")
    # The caller (validate_config) assigns this back onto
    # config$modes$multiomics, so the defaults applied above must be returned —
    # returning TRUE replaced the whole multiomics section with a logical.
    invisible(multiomics_cfg)
}


#' Validate the bundle-mode keys of the multi-omics config
#'
#' Shape only; whether the bundles exist and agree is checked when they are
#' loaded (\code{R/domain/multiomics/00b_bundle_inputs.R}). The engines:
#' \code{integration$methods} names known engines or is left out (all three
#' run), and \code{feature_selection$method} can only be \code{variance}, so
#' features are selected without the sample labels.
#'
#' @param multiomics_cfg \code{config$modes$multiomics}.
#' @return TRUE (invisibly); stops on the first problem.
validate_multiomics_bundle_config <- function(multiomics_cfg) {
    omics_names <- c("rnaseq", "proteomics", "metabolomics", "lipidomics")
    one_string <- function(x) is.character(x) && length(x) == 1 && !is.na(x) && nzchar(x)
    fail <- function(...) stop("config$modes$multiomics$", ..., call. = FALSE)

    b <- multiomics_cfg$bundles
    if (!is.list(b) || is.null(names(b)) || any(!nzchar(names(b)))) {
        fail("bundles must map an omics name (", paste(omics_names, collapse = ", "),
             ") to a bundle directory.")
    }
    bad <- setdiff(names(b), omics_names)
    if (length(bad) > 0) fail("bundles has unknown omics name(s): ", paste(bad, collapse = ", "), ".")
    if (anyDuplicated(names(b))) fail("bundles names an omics more than once.")
    if (length(b) < 2) fail("bundles must select at least two bundles, one per omics.")
    not_path <- names(b)[!vapply(b, one_string, logical(1))]
    if (length(not_path) > 0) {
        fail("bundles entries must each be one bundle directory (problem: ",
             paste(not_path, collapse = ", "), "). A bundle is selected by its path; ",
             "the latest one is never picked automatically.")
    }
    selected <- names(b)

    s <- multiomics_cfg$samples
    if (!is.null(s)) {
        if (!is.list(s)) fail("samples must be a map.")
        if (!is.null(s$file) && !one_string(s$file)) fail("samples$file must be one path.")
        bio <- s$biological
        if (!is.null(bio)) {
            if (!is.list(bio) || is.null(names(bio))) {
                fail("samples$biological must map each variable to {<omics>: <column>}.")
            }
            for (v in names(bio)) {
                cols <- bio[[v]]
                if (!is.list(cols) || is.null(names(cols)) ||
                    !all(vapply(cols, one_string, logical(1)))) {
                    fail("samples$biological$", v, " must map omics names to one column each.")
                }
                extra <- setdiff(names(cols), selected)
                if (length(extra) > 0) {
                    fail("samples$biological$", v, " names omics not in bundles: ",
                         paste(extra, collapse = ", "), ".")
                }
                # A layer left out would go unchecked and the canonical value
                # would come from the others only.
                absent <- setdiff(selected, names(cols))
                if (length(absent) > 0) {
                    fail("samples$biological$", v, " must name a column for every selected ",
                         "omics; missing: ", paste(absent, collapse = ", "), ".")
                }
            }
        }
    }

    ctr <- multiomics_cfg$contrasts
    if (!is.null(ctr)) {
        if (!is.list(ctr) || is.null(names(ctr)) || any(!nzchar(names(ctr)))) {
            fail("contrasts must map each canonical contrast to {<omics>: <label>}.")
        }
        for (k in names(ctr)) {
            entry <- ctr[[k]]
            if (!is.list(entry) || is.null(names(entry)) || length(entry) == 0) {
                fail("contrasts$", k, " must map omics names to a label.")
            }
            extra <- setdiff(names(entry), selected)
            if (length(extra) > 0) {
                fail("contrasts$", k, " names omics not in bundles: ",
                     paste(extra, collapse = ", "), ".")
            }
            for (om in names(entry)) {
                e <- entry[[om]]
                if (one_string(e)) next
                if (!is.list(e) || !one_string(e$label)) {
                    fail("contrasts$", k, "$", om, " must be a label, or {label, numerator, ",
                         "denominator}.")
                }
                has_num <- !is.null(e$numerator)
                has_den <- !is.null(e$denominator)
                if (has_num != has_den ||
                    (has_num && !(one_string(e$numerator) && one_string(e$denominator)))) {
                    fail("contrasts$", k, "$", om, " must give both numerator and ",
                         "denominator as single levels, or neither.")
                }
            }
        }
    }

    integ <- multiomics_cfg$integration
    if (!is.null(integ)) {
        if (!is.list(integ)) fail("integration must be a map.")
        m <- integ$methods
        if (!is.null(m)) {
            m <- unlist(m)
            if (!is.character(m) || length(m) == 0) {
                fail("integration$methods must list engines (MOFA2, DIABLO, SNF), or be ",
                     "left out to run all three.")
            }
            bad_m <- setdiff(m, c("MOFA2", "DIABLO", "SNF"))
            if (length(bad_m) > 0) {
                fail("integration$methods has unknown engine(s): ", paste(bad_m, collapse = ", "),
                     ". Valid: MOFA2, DIABLO, SNF.")
            }
        }
        conv <- integ$mofa2$convergence_mode
        if (!is.null(conv) && !conv %in% c("fast", "medium", "slow")) {
            fail("integration$mofa2$convergence_mode must be one of: fast, medium, slow.")
        }
        k <- integ$snf$n_clusters
        if (!is.null(k) && !(is.numeric(k) && length(k) == 1 && !is.na(k) && k >= 2 &&
                             k == round(k))) {
            fail("integration$snf$n_clusters must be one whole number >= 2 (SNF needs at ",
                 "least two clusters).")
        }
    }
    fs <- multiomics_cfg$feature_selection
    if (!is.null(fs) && !is.list(fs)) fail("feature_selection must be a map.")
    fs_method <- fs$method
    if (!is.null(fs_method) && !identical(fs_method, "variance")) {
        fail("feature_selection$method must be 'variance' in bundle mode: integration ",
             "features are selected without the sample labels (got '", fs_method, "').")
    }
    count <- function(x) is.numeric(x) && length(x) == 1 && !is.na(x) && x >= 1 && x == round(x)
    if (!is.null(fs$top_n) && !count(fs$top_n)) {
        fail("feature_selection$top_n must be one whole number >= 1.")
    }
    pct <- fs$min_var_percentile
    if (!is.null(pct) && !(is.numeric(pct) && length(pct) == 1 && !is.na(pct) &&
                           pct >= 0 && pct <= 100)) {
        fail("feature_selection$min_var_percentile must be one number from 0 to 100.")
    }
    po <- fs$per_omics
    if (!is.null(po)) {
        # Keyed by assay, as select_features_for_integration() reads it; an
        # unknown key would be ignored silently, so it is refused.
        assays <- unname(.BUNDLE_ASSAY[selected])
        if (!is.list(po) || is.null(names(po)) || any(!nzchar(names(po)))) {
            fail("feature_selection$per_omics must map an assay (",
                 paste(assays, collapse = ", "), ") to a feature count.")
        }
        unknown <- setdiff(names(po), assays)
        if (length(unknown) > 0) {
            fail("feature_selection$per_omics names unknown assay(s): ",
                 paste(unknown, collapse = ", "), ". Use: ", paste(assays, collapse = ", "), ".")
        }
        bad_n <- names(po)[!vapply(po, count, logical(1))]
        if (length(bad_n) > 0) {
            fail("feature_selection$per_omics must give one whole number >= 1 per assay ",
                 "(problem: ", paste(bad_n, collapse = ", "), ").")
        }
    }

    if (!is.null(multiomics_cfg$organism) && !one_string(multiomics_cfg$organism)) {
        fail("organism must be one name.")
    }
    invisible(TRUE)
}
