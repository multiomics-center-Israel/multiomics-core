# tests/testthat/helper-multiomics-bundles.R
#
# Synthetic omics bundles for the bundle-mode tests: the parts of one bundle per
# omics, written with write_omics_bundle() into temporary directories. All data
# are synthetic.

mo_prov <- function() {
    list(created_at_utc = "2026-01-31T09:30:00Z", git_commit = "abc", git_dirty = FALSE,
         r_version = "4.5.1", renv_lock_sha256 = "x", packages = list(base = "4.5.1"))
}

mo_matrix <- function(features, ids, seed) {
    m <- withr::with_seed(seed, matrix(stats::rnorm(length(features) * length(ids), 10),
                                       nrow = length(features)))
    dimnames(m) <- list(features, ids)
    m
}

# --- per-omics parts ---------------------------------------------------------

rna_parts <- function(ids = sprintf("S%d", 1:6), cond = rep(c("A", "B"), each = 3),
                      contrasts = data.frame(Contrast_name = "B_vs_A", Factor = "condition",
                                             Numerator = "B", Denominator = "A"),
                      organism = "Homo sapiens") {
    genes <- sprintf("G%02d", 1:8)
    tables <- lapply(stats::setNames(contrasts$Contrast_name, contrasts$Contrast_name),
                     function(cn) data.frame(FeatureID = genes, log2FoldChange = seq(-1, 1, length.out = 8),
                                             pvalue = seq(0.01, 0.8, length.out = 8),
                                             padj = seq(0.02, 0.9, length.out = 8)))
    list(pre = list(expr_work = mo_matrix(genes, ids, 1),
                    meta = data.frame(SampleID = ids, condition = cond,
                                      batch = rep("b1", length(ids))),
                    row_data = data.frame(gene_id = genes, row.names = genes)),
         de = list(tables = tables, contrasts = contrasts),
         config = list(project = list(name = "R"), modes = list(rna = list(
             effects = list(samples = "SampleID"),
             annotation = list(organism = organism)))))
}

prot_parts <- function(ids = sprintf("S%d", 1:6), cond = rep(c("A", "B"), each = 3),
                       label = "B_vs_A", num = "B", den = "A", organism = "Homo sapiens",
                       contrasts = TRUE, numeric_ids = FALSE, annot = TRUE,
                       with_log2 = TRUE, method = "limma") {
    prots <- sprintf("P%02d", 1:8)
    sfx <- normalize_contrast_name(label)
    sdf <- data.frame(FeatureID = if (numeric_ids) rev(seq_along(prots)) else prots)
    if (annot) sdf$Genes <- paste0("gene", if (numeric_ids) rev(seq_along(prots)) else seq_along(prots))
    sdf[[paste0("padj.imputs.", sfx)]] <- seq(0.02, 0.9, length.out = 8)
    sdf[[paste0("pvalue.imputs.", sfx)]] <- seq(0.01, 0.8, length.out = 8)
    lfc <- seq(-1.23456, 1.23456, length.out = 8)
    if (with_log2) sdf[[paste0("log2FC.imputs.", sfx)]] <- lfc
    # Rounded like build_de_summary(); bundle mode must not read it.
    sdf[[paste0("linearFC.imputs.", sfx)]] <- signif(ifelse(lfc >= 0, 2^lfc, -(2^abs(lfc))), 3)
    rows <- stats::setNames(list(data.frame(FeatureID = prots)), label)
    list(pre = list(expr_work = mo_matrix(prots, ids, 2),
                    meta = data.frame(SampleName = ids, Group = cond,
                                      batch = rep("b2", length(ids))),
                    row_data = data.frame(Protein.Group = prots, Genes = paste0("gene", seq_along(prots)),
                                          row.names = prots)),
         de = list(method = method, summary_df = sdf, runs_de_tables = list(rows),
                   contrasts = if (contrasts) data.frame(Contrast_name = label, Factor = "Group",
                                                         Numerator = num, Denominator = den)),
         config = list(project = list(name = "P"), modes = list(proteomics = list(
             effects = list(samples = "SampleName"),
             annotation = list(organism = organism)))))
}

metab_parts <- function(ids = sprintf("S%d", 1:6), cond = rep(c("A", "B"), each = 3),
                        expression = "B - A", label = "B_vs_A", organism = "Homo sapiens",
                        de_input = TRUE) {
    all_ids <- c(ids, "QC1", "QC2")
    feats <- sprintf("M%02d", 1:8)
    list(pre = list(expr_work = mo_matrix(feats, all_ids, 3),
                    meta = data.frame(sample_id = all_ids, condition = c(cond, "QC", "QC")),
                    row_data = data.frame(feature_id = feats, row.names = feats)),
         de = list(method = "limma",
                   de_tables = stats::setNames(list(data.frame(
                       feature_id = feats, logFC = seq(-1, 1, length.out = 8),
                       P.Value = seq(0.01, 0.8, length.out = 8),
                       adj.P.Val = seq(0.02, 0.9, length.out = 8),
                       statistic = seq(-2, 2, length.out = 8))), label),
                   contrasts = data.frame(label = label, expression = expression,
                                          condition_column = "condition"),
                   de_input = if (de_input) list(matrix = "expr_unscaled", samples = ids,
                                                 fold_change_from = "expr_unscaled")),
         config = list(project = list(name = "M"), modes = list(metabolomics = list(
             effects = list(samples = "sample_id", color = "condition"),
             de = list(condition_column = "condition"),
             organism = organism))))
}

# Shaped like a WP2d lipidomics bundle (build_lipidomics_bundle_parts()): pre is
# the biological-samples view (the pools are only named in info), row_data
# holds the feature IDs in feature_id while its row names are those of the
# input table, one value is missing in the matrix and one class annotation is
# missing, one lipid was not tested, and the pathway module names an organism
# that must never be read as the data's.
lipid_parts <- function(ids = sprintf("S%d", 1:6), cond = rep(c("A", "B"), each = 3),
                        expression = "B - A", label = "B_vs_A", method = "limma",
                        pathway_organism = "Mus musculus") {
    feats <- c("PC 34:1", "PC 36:2", "TG 52:2", "LPC 16:0", "SM d18:1/16:0",
               "Cer d18:1/24:0", "PE 38:4", "CE 18:2")
    expr <- mo_matrix(feats, ids, 4)
    expr[2, 1] <- NA
    tbl <- data.frame(feature_id = feats, logFC = seq(-1.5, 1.5, length.out = 8),
                      AveExpr = 10, statistic = seq(-3, 3, length.out = 8),
                      P.Value = c(seq(0.001, 0.6, length.out = 7), NA),
                      adj.P.Val = c(seq(0.01, 0.7, length.out = 7), NA))
    list(pre = list(expr_work = expr,
                    meta = data.frame(sample_id = ids, condition = cond),
                    row_data = data.frame(
                        feature_id = feats, Name = paste("Lipid", feats),
                        lipid_class = c("PC", "PC", "TG", "LPC", "SM", NA, "PE", "CE"),
                        row.names = as.character(c(3, 5, 8, 13, 21, 34, 55, 89))),
                    info = list(technical_samples = c("Pool1", "Pool2"))),
         de = list(method = method, de_tables = stats::setNames(list(tbl), label),
                   fold_change_from = "limma_model",
                   contrasts = data.frame(label = label, expression = expression,
                                          condition_column = "condition"),
                   de_input = list(matrix = "expr_log", samples = ids)),
         config = list(project = list(name = "L"), modes = list(lipidomics = list(
             effects = list(samples = "sample_id", color = "condition"),
             de = list(method = method, condition_column = "condition"),
             pathway = list(enabled = FALSE, organism = pathway_organism)))))
}

# Writes one bundle into its own temporary root; returns its directory.
write_bundle <- function(omics, parts, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    write_omics_bundle(parts, list(omics = omics, project = "Demo",
                                   analysis_round = paste0("R_", omics), run_name = "Demo"),
                       root, mo_prov())
}

bundle_config <- function(bundles, ..., env = parent.frame()) {
    proj <- withr::local_tempdir(.local_envir = env)
    list(project = list(dir = proj, name = "Integ", analysis_round = "R1"),
         paths = list(raw = "data", out = "outputs"), params = list(seed = 1),
         modes = list(multiomics = c(list(bundles = as.list(bundles)), list(...))))
}

loaded_and_linked <- function(cfg) {
    loaded <- suppressMessages(load_selected_bundles(cfg))
    list(loaded = loaded, linked = suppressMessages(link_bundle_samples(loaded, cfg)))
}


# --- a bundle-mode run for the report tests ------------------------------------

# Bundle-mode inputs with incomplete overlap: ten canonical samples; each layer
# after the first misses one of them. `layers` picks how many omics.
report_inputs <- function(layers = 4, ..., env = parent.frame()) {
    ids <- sprintf("S%02d", 1:10)
    cond <- rep(c("Ctl", "Trt_x"), each = 5)
    parts <- list(rnaseq = rna_parts, proteomics = prot_parts, metabolomics = metab_parts,
                  lipidomics = lipid_parts)[seq_len(layers)]
    drop <- c(rnaseq = 0, proteomics = 1, metabolomics = 6, lipidomics = 10)
    paths <- vapply(names(parts), function(om) {
        keep <- setdiff(seq_along(ids), drop[[om]])
        write_bundle(om, parts[[om]](ids = ids[keep], cond = cond[keep]), env = env)
    }, character(1))
    cfg <- bundle_config(paths, organism = "Homo sapiens",
                         feature_selection = list(min_var_percentile = 0), ..., env = env)
    x <- loaded_and_linked(cfg)
    list(cfg = cfg, loaded = x$loaded, linked = x$linked,
         contrasts = suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg)),
         mae = build_mae_from_bundles(x$linked, x$loaded))
}

stub_fn <- function(name, fn, env) {
    old <- get(name, envir = globalenv())
    assign(name, fn, envir = globalenv())
    withr::defer(assign(name, old, envir = globalenv()), envir = env)
}

# Result tables of MOFA2's real shape, three factors (or `n`), without training
# a model; the plots create_mofa_plots() writes for that many are empty files.
fake_mofa <- function(mae, config, out_dir, keep_missing, hdf5_path, ..., n = 3) {
    ids <- rownames(MultiAssayExperiment::colData(mae))
    f <- paste0("Factor", seq_len(n))
    file.create(file.path(out_dir, c(
        "mofa_variance_heatmap.png", paste0("mofa_top_weights_", names(mae), ".png"),
        if (n >= 2) c("mofa_factors_1_2.png", "mofa_factors_1_2_labeled.png"),
        if (n >= 3) "mofa_factors_1_3.png")))
    writeLines("model", hdf5_path)
    ex <- MultiAssayExperiment::experiments(mae)
    w <- lapply(ex, function(se) matrix(seq_len(n * nrow(se)) / 10, ncol = n,
                                        dimnames = list(rownames(se), f)))
    scores <- matrix(seq_len(n * length(ids)) / 10, ncol = n, dimnames = list(NULL, f))
    list(factors = data.frame(sample_id = ids, scores, condition = "x"), weights = w,
         # As extract_mofa_results() builds it: factors in rows, headed "view".
         variance_explained = data.frame(view = f, matrix(seq_len(n * length(ex)), n,
                                                          dimnames = list(NULL, names(ex)))),
         top_features = extract_top_mofa_features(w, 5))
}

# Runs the three engines into <run>/integration; returns the run directory.
run_engines <- function(x, env = parent.frame(), missing_software = character(0), n_factors = 3) {
    run <- withr::local_tempdir(.local_envir = env)
    integ <- file.path(run, "integration")
    stub_fn("run_mofa2_integration", function(...) fake_mofa(..., n = n_factors), env)
    files <- lapply(names(.ENGINE_DIR), function(e) {
        sw <- list(problem = if (e %in% missing_software) paste("package for", e, "is not installed"),
                   version = "9.9.9")
        tryCatch(suppressWarnings(suppressMessages(mod_multiomics_engine(
            e, x$mae, multiomics_engine_config(x$cfg, e), integ, sw))),
            error = function(err) NULL)
    })
    try(summarize_engine_status(unlist(files), integ), silent = TRUE)
    run
}

facts_of <- function(x, run) {
    integ <- file.path(run, "integration")
    records <- read_engine_records(integ)
    seeds <- lapply(stats::setNames(records$engine, records$engine), function(e) {
        multiomics_engine_config(x$cfg, e)$modes$multiomics$engine$seed
    })
    bundle_report_facts(x$loaded, x$linked, x$contrasts, x$mae, records, x$cfg, integ, seeds,
                        code = list(git_commit = "c0de", git_dirty = FALSE, r_version = "4.5.1"))
}

need_engines <- function() {
    skip_if_not_installed("mixOmics")
    skip_if_not_installed("SNFtool")
}

# Leaves in a two-layer, two-factor run what an older run with four layers and
# three factors would have written.
add_stale_files <- function(run) {
    at <- function(...) file.path(run, "integration", ...)
    file.create(at("mofa", c("mofa_factors_1_3.png", "mofa_top_weights_lipidomics.png",
                             "mofa_top_weights_metabolomics_genesymbol.png")))
    writeLines("x", at("mofa", "mofa_weights_lipidomics.csv"))
    # Sorts before the current layers' files, and has a third component.
    utils::write.csv(data.frame(comp1 = 1, comp2 = 2, comp3 = 3, row.names = "OLD1"),
                     at("diablo", "diablo_scores_lipidomics.csv"))
    utils::write.csv(data.frame(feature = "OLDFEATURE", loading = 1, abs_loading = 1, component = "comp1"),
                     at("diablo", "diablo_top_features_lipidomics.csv"), row.names = FALSE)
}
