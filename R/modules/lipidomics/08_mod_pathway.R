# R/modules/lipidomics/08_mod_pathway.R
#
# Lipidomics pathway and network analysis module.
# Wraps lipid pathway scoring, enzyme prediction, and STRING network.


#' Lipidomics pathway and network analysis module
#'
#' @param pre     List from preprocess_lipidomics().
#' @param de_res  List from mod_lipidomics_de().
#' @param config  Full config.
#' @param out_dir Output directory for this mode.
#' @return list(pathway_scores, enzyme_predictions, string_network, plots, files)
.lipid_pathway_once <- function(pre, de_res, config, out_dir, sfx = "") {
    assert_pre_contract(pre, stage = "lipidomics")

    cfg <- config$modes$lipidomics
    pw_cfg <- cfg$pathway %||% list()

    if (identical(pw_cfg$enabled, FALSE)) {
        message("lipidomics pathway: disabled in config -- skipping")
        return(NULL)
    }

    dirs   <- create_legacy_output_dirs(out_dir)
    out_qc <- dirs$diagnostic_plots
    out_ds <- dirs$datasets

    plots <- list()
    files <- character(0)

    p_threshold <- pw_cfg$p_threshold %||% 0.05
    organism    <- pw_cfg$organism    %||% "human"

    # ---- Lipid pathway scoring: BioPAN-style engine (09b_biopan.R) ----
    # Class level (same column layout as before, so the network / barplot /
    # enzyme prediction / STRING below are unchanged) + species level, fatty-
    # acid level and multi-step pathways. Falls back to the old class-level
    # scoring if the new engine fails.
    biopan <- tryCatch(run_biopan(pre, config, organism = organism),
                       error = function(e) { warning("BioPAN analysis failed: ", e$message); NULL })
    pathway_scores <- if (!is.null(biopan$class)) {
        ps <- biopan$class[order(biopan$class$p_value), , drop = FALSE]
        ps$contrast <- NULL
        rownames(ps) <- NULL
        ps
    } else tryCatch(
        compute_lipid_pathway_scores(pre, config, de_res = de_res,
                                     organism = organism),
        error = function(e) {
            warning("Lipid pathway scoring failed: ", e$message)
            NULL
        }
    )
    if (!is.null(biopan)) {
        for (nm in c("species", "fatty_acid", "pathways")) {
            if (!is.null(biopan[[nm]]) && nrow(biopan[[nm]]) > 0)
                files <- c(files, save_tsv(biopan[[nm]], out_ds, paste0("biopan_", nm, sfx, ".tsv")))
        }
    }

    if (!is.null(pathway_scores) && nrow(pathway_scores) > 0) {
        f_pw <- save_tsv(pathway_scores, out_ds, paste0("lipid_pathway_scores", sfx, ".tsv"))
        files <- c(files, f_pw)

        # Pathway interaction table
        pw_table <- format_pathway_table(pathway_scores)
        f_pw_table <- save_tsv(pw_table, out_ds, paste0("lipid_pathway_interactions", sfx, ".tsv"))
        files <- c(files, f_pw_table)

        # Pathway network plot
        f_net <- file.path(out_qc, paste0("lipid_pathway_network", sfx, ".png"))
        p_net <- tryCatch({
            pn <- plot_lipid_pathway_network(pathway_scores,
                                              p_threshold = p_threshold)
            ggsave_png_svg(f_net, pn, width = 10, height = 9, dpi = 300)
            pn
        }, error = function(e) {
            warning("Pathway network plot failed: ", e$message)
            NULL
        })
        if (!is.null(p_net)) {
            files <- c(files, f_net)
            plots$pathway_network <- p_net
        }

        # Pathway barplot
        f_bar <- file.path(out_qc, paste0("lipid_pathway_barplot", sfx, ".png"))
        p_bar <- tryCatch({
            pb <- plot_lipid_pathway_barplot(pathway_scores,
                                              p_threshold = p_threshold)
            ggsave_png_svg(f_bar, pb, width = 9, height = 7, dpi = 300)
            pb
        }, error = function(e) {
            warning("Pathway barplot failed: ", e$message)
            NULL
        })
        if (!is.null(p_bar)) {
            files <- c(files, f_bar)
            plots$pathway_barplot <- p_bar
        }
    }

    # ---- Enzyme prediction ----
    enzyme_predictions <- NULL
    if (!is.null(pathway_scores)) {
        enzyme_predictions <- tryCatch(
            predict_lipid_enzymes(pathway_scores, p_threshold = p_threshold),
            error = function(e) {
                warning("Enzyme prediction failed: ", e$message)
                NULL
            }
        )

        if (!is.null(enzyme_predictions) && nrow(enzyme_predictions) > 0) {
            f_enz <- save_tsv(enzyme_predictions, out_ds,
                              paste0("lipid_predicted_enzymes", sfx, ".tsv"))
            files <- c(files, f_enz)
        }
    }

    # ---- STRING network (optional) ----
    string_network <- NULL
    if (!is.null(enzyme_predictions) &&
        nrow(enzyme_predictions) > 0 &&
        !identical(pw_cfg$string_network, FALSE)) {

        # STRING taxonomy id: explicit config value, else from the organism's
        # KEGG entry (any organism; 09c_lipid_enzymes.R), else human.
        default_taxid <- tryCatch(kegg_org_taxid(resolve_kegg_org(organism)), error = function(e) NA)
        if (is.na(default_taxid)) default_taxid <- 9606L
        string_organism <- pw_cfg$string_organism %||% default_taxid
        score_threshold <- pw_cfg$string_score    %||% 400

        # gene labels may list several genes ("DGAT1, DGAT2 | x [alt. route]")
        enz_syms <- unlist(strsplit(gsub("\\[alt\\. route\\]|\\[by EC\\]|\\(.*?\\)", "", enzyme_predictions$gene_symbol), "[,|]"))
        enz_syms <- unique(trimws(enz_syms))
        enz_syms <- enz_syms[nzchar(enz_syms) & enz_syms != "..." & !grepl("^no annotated", enz_syms)]

        string_network <- tryCatch(
            run_enzyme_string_network(
                enzyme_list     = enz_syms,
                organism        = string_organism,
                score_threshold = score_threshold
            ),
            error = function(e) {
                warning("STRING network failed: ", e$message)
                NULL
            }
        )

        if (!is.null(string_network)) {
            if (!is.null(string_network$network_df) &&
                nrow(string_network$network_df) > 0) {
                f_str_net <- save_tsv(string_network$network_df, out_ds,
                                      paste0("string_protein_interactions", sfx, ".tsv"))
                files <- c(files, f_str_net)
            }
            if (!is.null(string_network$enrichment_df) &&
                nrow(string_network$enrichment_df) > 0) {
                f_str_enr <- save_tsv(string_network$enrichment_df, out_ds,
                                      paste0("string_protein_enrichment", sfx, ".tsv"))
                files <- c(files, f_str_enr)
            }

            # Enzyme network plot
            f_enz_net <- file.path(out_qc, paste0("enzyme_interaction_network", sfx, ".png"))
            p_enz_net <- tryCatch({
                pe <- plot_enzyme_network(string_network, enzyme_predictions)
                ggsave_png_svg(f_enz_net, pe, width = 10, height = 9, dpi = 300)
                pe
            }, error = function(e) {
                warning("Enzyme network plot failed: ", e$message)
                NULL
            })
            if (!is.null(p_enz_net)) {
                files <- c(files, f_enz_net)
                plots$enzyme_network <- p_enz_net
            }
        }
    }

    list(
        biopan             = biopan[c("species", "fatty_acid", "pathways", "links")],
        pathway_scores     = pathway_scores,
        enzyme_predictions = enzyme_predictions,
        string_network     = string_network,
        plots              = plots,
        files              = unique(files)
    )
}


#' Lipidomics pathway analysis: one run per configured contrast (2026-09-30)
#'
#' The analyses need exactly two groups, so with several groups they used to
#' be skipped entirely. Each contrast now gets its own run on that contrast's
#' two groups (lipid_subset_pre_for_contrast(), mode "lipidomics"); files carry a
#' "_<contrast>" suffix. Returns the first contrast's result at the top level
#' (PPTX / summary compatibility) plus $by_contrast (named by contrast).
mod_lipidomics_pathway <- function(pre, de_res, config, out_dir) {
    assert_pre_contract(pre, stage = "lipidomics")
    cfg <- config$modes$lipidomics
    if (identical((cfg$pathway %||% list())$enabled, FALSE)) {
        message("lipidomics pathway: disabled in config -- skipping")
        return(NULL)
    }
    contrasts <- unlist(cfg$de$contrasts)
    runs <- list()
    for (ctr in contrasts) {
        parts <- trimws(strsplit(ctr, " - ", fixed = TRUE)[[1]])
        if (length(parts) != 2) next
        pre_ctr <- tryCatch(lipid_subset_pre_for_contrast(pre, config, parts[1], parts[2], mode = "lipidomics"),
                            error = function(e) NULL)
        if (is.null(pre_ctr) || ncol(pre_ctr$expr_work) < 4) {
            message("lipidomics pathway (", ctr, "): too few samples -- skipping")
            next
        }
        r <- tryCatch(.lipid_pathway_once(pre_ctr, de_res, config, out_dir,
                             sfx = paste0("_", lipid_make_contrast_label(ctr))),
                      error = function(e) { warning("lipidomics pathway (", ctr, ") failed: ", conditionMessage(e)); NULL })
        if (!is.null(r)) runs[[ctr]] <- r
    }
    if (length(runs) == 0) {
        # no usable contrast: previous behaviour (whole data set, needs 2 groups)
        return(.lipid_pathway_once(pre, de_res, config, out_dir, sfx = ""))
    }
    out <- runs[[1]]
    out$by_contrast <- runs
    out$files <- unique(unlist(lapply(runs, `[[`, "files")))
    out
}
