# Multi-omics input from omics bundles (MVP WP3):
# R/domain/multiomics/00b_bundle_inputs.R, the bundle-mode config keys and the
# proteomics extractor's bundle-mode arguments.
#
# Bundles are synthetic and written with write_omics_bundle() into temporary
# directories. All data are synthetic.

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

err_msg <- function(expr) tryCatch({ expr; NA_character_ }, error = conditionMessage)


# --- configuration -------------------------------------------------------------

test_that("a bundle-only config validates without single-omics modes or integration", {
    cfg <- bundle_config(c(rnaseq = "/b/r", proteomics = "/b/p"))
    expect_error(validate_config(cfg), NA)
    cfg$modes$multiomics$integration <- list(methods = "SNF")
    expect_error(validate_config(cfg), NA)

    legacy <- cfg
    legacy$modes$multiomics <- list(foundational = list())
    expect_error(validate_config(legacy), "integration is required")
})

test_that("bundle-mode keys are checked for shape", {
    bad <- function(mo) {
        cfg <- bundle_config(c(rnaseq = "/b/r", proteomics = "/b/p"))
        cfg$modes$multiomics[names(mo)] <- mo          # replace, not merge
        expect_error(validate_config(cfg))
    }
    bad(list(bundles = list(rnaseq = "/b/r")))                          # one bundle
    bad(list(bundles = list(rnaseq = "/b/r", lipids = "/b/l")))         # unknown omics
    bad(list(bundles = list(rnaseq = "/b/r", proteomics = c("/a", "/b"))))
    bad(list(contrasts = list(B_vs_A = list(proteomics = list(label = "x", numerator = "B")))))
    bad(list(samples = list(biological = list(condition = list(lipids = "c")))))
    bad(list(samples = list(biological = list(condition = list(rnaseq = "c")))))  # not every omics
    bad(list(organism = c("a", "b")))
    # Engines (WP4a): known names, label-free selection.
    bad(list(integration = list(methods = c("SNF", "PCA"))))
    bad(list(integration = list(methods = list())))
    bad(list(integration = list(mofa2 = list(convergence_mode = "quick"))))
    bad(list(integration = list(snf = list(n_clusters = 1))))
    bad(list(integration = list(snf = list(n_clusters = 2.5))))
    bad(list(integration = list(snf = list(n_clusters = "3"))))
    bad(list(feature_selection = list(method = "de")))
    bad(list(feature_selection = list(method = "combined")))
    bad(list(feature_selection = list(top_n = 0)))
    bad(list(feature_selection = list(min_var_percentile = 150)))
    bad(list(feature_selection = list(per_omics = 100)))                       # not a map
    bad(list(feature_selection = list(per_omics = list(rnaseq = 100))))        # not an assay
    bad(list(feature_selection = list(per_omics = list(proteomics = -5))))
    bad(list(feature_selection = list(per_omics = list(transcriptomics = 2.5))))
    expect_error(validate_config(bundle_config(c(rnaseq = "/b/r", proteomics = "/b/p"),
                                               integration = list(snf = list(n_clusters = 3)))),
                 NA)
    ok <- bundle_config(c(rnaseq = "/b/r", proteomics = "/b/p"),
                        feature_selection = list(top_n = 200, per_omics = list(
                            transcriptomics = 300, proteomics = 100)))
    expect_error(validate_config(ok), NA)
})

test_that("bundle mode writes no legacy defaults: no methods means all three engines", {
    cfg <- bundle_config(c(rnaseq = "/b/r", proteomics = "/b/p"))
    cfg$modes$multiomics$integration <- list(snf = list(K = 5))
    v <- validate_multiomics_config(cfg$modes$multiomics)
    expect_identical(v, cfg$modes$multiomics)
    expect_true(multiomics_engine_config(cfg, "MOFA2")$modes$multiomics$engine$requested)
    cfg$modes$multiomics$feature_selection <- list(method = "variance", top_n = 100)
    expect_error(validate_multiomics_config(cfg$modes$multiomics), NA)
})


# --- loading and validating bundles -----------------------------------------

test_that("explicitly selected bundles load; a wrong, missing or tampered one stops", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts())
    loaded <- load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p)))
    expect_named(loaded$bundles, c("rnaseq", "proteomics"))
    expect_identical(loaded$provenance$bundle_id, basename(c(r, p)))
    expect_named(loaded$bundles$rnaseq, c("manifest", "path", "pre", "de", "config"))

    expect_error(load_selected_bundles(bundle_config(c(rnaseq = p, proteomics = r))),
                 "points to a proteomics bundle")
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = file.path(p, "x")))),
                 "does not exist")

    part <- file.path(p, "parts", "pre.rds")
    Sys.chmod(part, "644")
    saveRDS(list(changed = TRUE), part)
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p))),
                 "does not match its checksum")
})

test_that("every bundle file is tracked, including each part", {
    r <- write_bundle("rnaseq", rna_parts())
    files <- omics_bundle_files(r)
    expect_true(all(c("manifest.json", "checksums.sha256") %in% basename(files)))
    expect_true(all(file.path(r, "parts", c("config.rds", "de.rds", "pre.rds")) %in% files))
    p <- write_bundle("proteomics", prot_parts())
    cfg <- bundle_config(c(rnaseq = r, proteomics = p))
    expect_setequal(bundle_input_files(cfg), c(files, omics_bundle_files(p)))
})

test_that("organisms must agree, and an unknown one must be declared", {
    r <- write_bundle("rnaseq", rna_parts(organism = "Homo sapiens"))
    p_mouse <- write_bundle("proteomics", prot_parts(organism = "Mus musculus"))
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p_mouse))),
                 "different organisms")

    p_auto <- write_bundle("proteomics", prot_parts(organism = "auto"))
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p_auto))),
                 "No organism is recorded")
    ok <- load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p_auto),
                                              organism = "homo  Sapiens"))
    expect_identical(ok$organism$organism, "homo sapiens")
    expect_identical(ok$organism$per_omics$source, c("recorded", "declared"))
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, proteomics = p_auto),
                                                     organism = "Mus musculus")),
                 "contradicts")
})


# --- samples ---------------------------------------------------------------------

test_that("identical IDs link without a map; different IDs only through one", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts(ids = sprintf("P_S%d", 1:6)))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p))
    l <- loaded_and_linked(cfg)$linked
    expect_length(intersect(l$links$canonical_id[l$links$omics == "rnaseq"],
                            l$links$canonical_id[l$links$omics == "proteomics"]), 0L)

    map <- file.path(cfg$project$dir, "data", "map.tsv")
    dir.create(dirname(map), recursive = TRUE)
    utils::write.table(data.frame(omics = rep(c("rnaseq", "proteomics"), each = 6),
                                  sample_id = c(sprintf("S%d", 1:6), sprintf("P_S%d", 1:6)),
                                  canonical_id = rep(sprintf("X%d", 1:6), 2)),
                       map, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\r\n")
    cfg$modes$multiomics$samples <- list(file = "map.tsv")
    cfg$paths$raw <- "data"
    l2 <- loaded_and_linked(cfg)$linked
    expect_setequal(unique(l2$links$canonical_id), sprintf("X%d", 1:6))
    expect_identical(l2$links$sample_id[l2$links$omics == "proteomics"], sprintf("P_S%d", 1:6))
    expect_true(map %in% bundle_input_files(cfg))
})

test_that("a mapping that is not one-to-one stops with counts, not IDs", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts())
    cfg <- bundle_config(c(rnaseq = r, proteomics = p), samples = list(file = "map.tsv"))
    map <- file.path(cfg$project$dir, "data", "map.tsv")
    dir.create(dirname(map), recursive = TRUE)
    good <- data.frame(omics = rep(c("rnaseq", "proteomics"), each = 6),
                       sample_id = rep(sprintf("S%d", 1:6), 2),
                       canonical_id = rep(sprintf("X%d", 1:6), 2))
    try_map <- function(m) {
        utils::write.table(m, map, sep = "\t", quote = FALSE, row.names = FALSE)
        err_msg(loaded_and_linked(cfg))
    }
    msgs <- c(
        dup_sample    = try_map(rbind(good, good[1, ])),
        dup_canonical = try_map(within(good, canonical_id[2] <- "X1")),
        unmapped      = try_map(good[-1, ]),
        not_in_bundle = try_map(rbind(good, data.frame(omics = "rnaseq", sample_id = "S99",
                                                       canonical_id = "X99"))))
    expect_match(msgs[["dup_sample"]], "duplicated_sample = 1")
    expect_match(msgs[["dup_canonical"]], "duplicated_canonical = 1")
    expect_match(msgs[["unmapped"]], "unmapped = 1")
    expect_match(msgs[["not_in_bundle"]], "not_in_bundle = 1")
    for (m in msgs) expect_false(grepl("S[0-9]|X[0-9]", m))
})

test_that("pre-computed metabolomics DE without a condition column stops, not keeps QC", {
    mp <- metab_parts(de_input = FALSE)
    mp$config$modes$metabolomics$de$condition_column <- NULL
    mp$config$modes$metabolomics$effects$color <- NULL      # falls back to 'sample_type'
    bio <- list(condition = list(rnaseq = "condition", metabolomics = "condition"))
    cfg <- bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts()),
                           metabolomics = write_bundle("metabolomics", mp)),
                         samples = list(biological = bio))
    expect_error(loaded_and_linked(cfg), "lacks the condition column 'sample_type'")
})

test_that("metabolomics QC samples are not analysis samples", {
    r <- write_bundle("rnaseq", rna_parts())
    m <- write_bundle("metabolomics", metab_parts())
    l <- loaded_and_linked(bundle_config(c(rnaseq = r, metabolomics = m)))$linked
    expect_identical(l$links$sample_id[l$links$omics == "metabolomics"], sprintf("S%d", 1:6))
    expect_identical(l$omics$metabolomics$rule, "de_tested")

    m2 <- write_bundle("metabolomics", metab_parts(de_input = FALSE))
    l2 <- suppressMessages(loaded_and_linked(bundle_config(c(rnaseq = r, metabolomics = m2))))$linked
    expect_identical(l2$links$sample_id[l2$links$omics == "metabolomics"], sprintf("S%d", 1:6))
    expect_identical(l2$omics$metabolomics$rule, "filter_to_biological")
})


test_that("pre-computed DE: recorded QC samples decide, not the bundle's QC config keys", {
    analysed <- function(mp) {
        res <- suppressMessages(bundle_analysis_samples(mp, "metabolomics"))
        expect_identical(res$rule, "filter_to_biological")
        res$samples
    }
    # Both QC keys were accepted before QC samples were named explicitly, so a
    # bundle of that time can carry them. Here they point at one biological
    # sample; read as the explicit rule, S1 would go and the QC samples stay.
    old_keys <- list(qc_flag_column = "sample_id", qc_flag_value = "S1")

    # Written before the record existed: the name-based rule of its time.
    mp_old <- metab_parts(de_input = FALSE)
    mp_old$config$modes$metabolomics$qc <- old_keys
    expect_identical(analysed(mp_old), sprintf("S%d", 1:6))

    # Written with the record: exactly the recorded samples are excluded, even
    # where the name-based rule would disagree (S2 is recorded, QC2 is not).
    mp_new <- mp_old
    mp_new$pre$info <- list(qc_samples = c("QC1", "S2"))
    expect_identical(analysed(mp_new), c("S1", "S3", "S4", "S5", "S6", "QC2"))

    # A recorded "no QC samples" keeps every sample.
    mp_none <- mp_old
    mp_none$pre$info <- list(qc_samples = character(0))
    expect_identical(analysed(mp_none), c(sprintf("S%d", 1:6), "QC1", "QC2"))
})


test_that("each bundle's sample column is resolved as its own pipeline resolved it", {
    # Metabolomics without effects.samples: its pipeline default is sample_id.
    mp <- metab_parts()
    mp$config$modes$metabolomics$effects$samples <- NULL
    # RNA reads id_columns.sample_col, not effects.samples.
    rp <- rna_parts()
    names(rp$pre$meta)[names(rp$pre$meta) == "SampleID"] <- "lib_id"
    rp$pre$meta$display <- paste0("D", seq_len(nrow(rp$pre$meta)))
    rp$config$modes$rna$id_columns <- list(sample_col = "lib_id")
    rp$config$modes$rna$effects$samples <- "display"
    l <- loaded_and_linked(bundle_config(c(rnaseq = write_bundle("rnaseq", rp),
                                           metabolomics = write_bundle("metabolomics", mp))))$linked
    expect_identical(l$omics$metabolomics$sample_col, "sample_id")
    expect_identical(l$omics$rnaseq$sample_col, "lib_id")
    expect_setequal(l$links$canonical_id[l$links$omics == "metabolomics"],
                    l$links$canonical_id[l$links$omics == "rnaseq"])
})


# --- biological metadata -------------------------------------------------------------

test_that("a condition conflict on a shared sample stops; technical variables do not", {
    r <- write_bundle("rnaseq", rna_parts())
    p_bad <- write_bundle("proteomics", prot_parts(cond = c("A", "A", "B", "B", "B", "B")))
    expect_error(loaded_and_linked(bundle_config(c(rnaseq = r, proteomics = p_bad))),
                 "'condition' disagrees across omics for 1 canonical sample")

    # Batch differs between the fixtures (b1 / b2) and is never compared.
    p <- write_bundle("proteomics", prot_parts())
    l <- loaded_and_linked(bundle_config(c(rnaseq = r, proteomics = p)))$linked
    expect_identical(l$metadata_check$n_missing_in_one_omics, 0L)
})

test_that("a declared timepoint is checked, and a value missing in one omics is counted", {
    rp <- rna_parts()
    rp$pre$meta$day <- c("d1", "d1", "d2", "d2", NA, "d2")
    pp <- prot_parts()
    pp$pre$meta$Day <- c("d1", "d1", "d2", "d2", "d2", "d2")
    bio <- list(condition = list(rnaseq = "condition", proteomics = "Group"),
                timepoint = list(rnaseq = "day", proteomics = "Day"))
    cfg <- bundle_config(c(rnaseq = write_bundle("rnaseq", rp),
                           proteomics = write_bundle("proteomics", pp)),
                         samples = list(biological = bio))
    l <- loaded_and_linked(cfg)$linked
    expect_identical(l$metadata_check$n_missing_in_one_omics[l$metadata_check$variable == "timepoint"], 1L)

    pp$pre$meta$Day[1] <- "d9"
    cfg$modes$multiomics$bundles$proteomics <- write_bundle("proteomics", pp)
    expect_error(loaded_and_linked(cfg), "'timepoint' disagrees")
})


# --- union MAE -------------------------------------------------------------------------

test_that("partially overlapping samples give the union, linked by sampleMap, unpadded", {
    skip_if_not_installed("MultiAssayExperiment")
    r <- write_bundle("rnaseq", rna_parts(ids = sprintf("S%d", 1:6)))
    # S4-S6 are shared and must agree with RNA (B); S7-S9 are proteomics only.
    p <- write_bundle("proteomics", prot_parts(ids = sprintf("S%d", 4:9),
                                               cond = c("B", "B", "B", "A", "A", "B")))
    x <- loaded_and_linked(bundle_config(c(rnaseq = r, proteomics = p)))
    mae <- build_mae_from_bundles(x$linked, x$loaded)

    expect_setequal(rownames(MultiAssayExperiment::colData(mae)), sprintf("S%d", 1:9))
    ex <- MultiAssayExperiment::experiments(mae)
    expect_identical(colnames(ex$transcriptomics), sprintf("S%d", 1:6))
    expect_identical(colnames(ex$proteomics), sprintf("S%d", 4:9))
    expect_false(anyNA(SummarizedExperiment::assay(ex$proteomics)))
    sm <- as.data.frame(MultiAssayExperiment::sampleMap(mae))
    expect_identical(nrow(sm), 12L)
    expect_true(all(sm$primary == sm$colname))
    md <- S4Vectors::metadata(mae)
    expect_identical(unname(md$matrix), c("expr_work", "expr_work"))
    expect_identical(md$overlap$n_samples[md$overlap$pattern == "transcriptomics+proteomics"], 3L)
    expect_identical(md$overlap$n_samples[md$overlap$pattern == "proteomics"], 3L)
    cd <- as.data.frame(MultiAssayExperiment::colData(mae))
    expect_identical(cd[sprintf("S%d", 1:9), "condition"],
                     c("A", "A", "A", "B", "B", "B", "A", "A", "B"))
    # Technical columns stay per omics, NA where the omics has no sample.
    expect_identical(cd[sprintf("S%d", 1:9), "proteomics_batch"], c(NA, NA, NA, rep("b2", 6)))
})

test_that("mapped samples keep their own column names; no shared sample is not an error", {
    skip_if_not_installed("MultiAssayExperiment")
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts(ids = sprintf("P_S%d", 1:6)))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p))
    x <- loaded_and_linked(cfg)
    mae <- build_mae_from_bundles(x$linked, x$loaded)
    expect_identical(S4Vectors::metadata(mae)$overlap$n_samples, c(6L, 6L))

    map <- file.path(cfg$project$dir, "data", "map.tsv")
    dir.create(dirname(map), recursive = TRUE)
    utils::write.table(data.frame(omics = rep(c("rnaseq", "proteomics"), each = 6),
                                  sample_id = c(sprintf("S%d", 1:6), sprintf("P_S%d", 1:6)),
                                  canonical_id = rep(sprintf("X%d", 1:6), 2)),
                       map, sep = "\t", quote = FALSE, row.names = FALSE)
    cfg$modes$multiomics$samples <- list(file = "map.tsv")
    x2 <- loaded_and_linked(cfg)
    mae2 <- build_mae_from_bundles(x2$linked, x2$loaded)
    sm <- as.data.frame(MultiAssayExperiment::sampleMap(mae2))
    prot <- sm[sm$assay == "proteomics", ]
    expect_identical(prot$primary[match(sprintf("P_S%d", 1:6), prot$colname)], sprintf("X%d", 1:6))
    expect_identical(colnames(MultiAssayExperiment::experiments(mae2)$proteomics), sprintf("P_S%d", 1:6))
})

test_that("an edited mapping file rebuilds the links and the MAE downstream", {
    skip_if_not_installed("MultiAssayExperiment")
    skip_if_not_installed("targets")
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts(ids = sprintf("P_S%d", 1:6)))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p), samples = list(file = "map.tsv"))
    proj <- cfg$project$dir
    dir.create(file.path(proj, "data"))
    map <- file.path(proj, "data", "map.tsv")
    write_map <- function(prefix) {
        utils::write.table(data.frame(omics = rep(c("rnaseq", "proteomics"), each = 6),
                                      sample_id = c(sprintf("S%d", 1:6), sprintf("P_S%d", 1:6)),
                                      canonical_id = rep(sprintf("%s%d", prefix, 1:6), 2)),
                           map, sep = "\t", quote = FALSE, row.names = FALSE)
    }
    write_map("X")
    saveRDS(cfg, file.path(proj, "cfg.rds"))
    writeLines(c(
        "library(targets)",
        sprintf("tar_source(%s)", deparse(file.path(repo, "R"))),
        # The WP3 inputs only; the engines (WP4a) have a test of their own below.
        "engines <- vapply(pipe_multiomics_bundle_engines(), function(t) t$settings$name, '')",
        "tgts <- pipe_multiomics_bundle_inputs()",
        "tgts <- tgts[!vapply(tgts, function(t) t$settings$name, '') %in% engines]",
        "c(list(tar_target(config, readRDS('cfg.rds'))), tgts)"
    ), file.path(proj, "_targets.R"))
    withr::defer(targets::tar_option_reset())

    primary <- function() {
        sm <- as.data.frame(MultiAssayExperiment::sampleMap(
            targets::tar_read(multiomics_mae, store = file.path(proj, "_targets"))))
        sort(unique(sm$primary))
    }
    withr::with_dir(proj, {
        suppressMessages(targets::tar_make(callr_function = NULL, reporter = "silent"))
        expect_identical(primary(), sprintf("X%d", 1:6))

        # Only the mapping changes; the bundles are untouched.
        write_map("Y")
        suppressMessages(targets::tar_make(callr_function = NULL, reporter = "silent"))
        expect_identical(primary(), sprintf("Y%d", 1:6))
        expect_length(targets::tar_outdated(callr_function = NULL), 0L)
    })
})

test_that("editing one engine's parameters reruns that engine alone", {
    skip_if_not_installed("MultiAssayExperiment")
    skip_if_not_installed("targets")
    repo <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = TRUE)
    cfg <- bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts()),
                           proteomics = write_bundle("proteomics", prot_parts())))
    proj <- cfg$project$dir
    save_cfg <- function(cfg) saveRDS(cfg, file.path(proj, "cfg.rds"))
    save_cfg(cfg)

    # The engines are stubs: each writes the parameters it saw, MOFA2 its model
    # file. Package checks pass; the test is about invalidation, not numbers.
    # The script defines them in the global environment, so they are restored.
    stubbed <- c("run_mofa2_integration", "run_diablo_integration", "run_snf_integration",
                 "write_mofa_results", "write_diablo_results", "write_snf_results",
                 "plot_diablo_feature_heatmap", ".engine_pkg_available",
                 ".mofa_configured_python", ".mofa_python_info")
    saved <- mget(stubbed, envir = globalenv())
    withr::defer(list2env(saved, envir = globalenv()))
    withr::defer(targets::tar_option_reset())
    writeLines(c(
        "library(targets)",
        sprintf("tar_source(%s)", deparse(file.path(repo, "R"))),
        ".engine_pkg_available <- function(pkg) !identical(getOption('stub_missing'), pkg)",
        # MOFA2's Python: a configured interpreter with a verified mofapy2.
        ".mofa_configured_python <- function() list(variable = 'RETICULATE_PYTHON', exists = TRUE)",
        ".mofa_python_info <- function() list(python = '3.12.16', mofapy2 = '0.7.5')",
        "stub_run <- function(key) function(mae, config, out_dir, ...) {",
        "    if (identical(getOption('stub_fail'), key)) stop('transient failure')",
        "    a <- list(...)",
        "    if (!is.null(a$hdf5_path)) writeLines('model', a$hdf5_path)",
        "    list(seen = deparse(config$modes$multiomics$integration[[key]]))",
        "}",
        "stub_write <- function(res, dir) writeLines(res$seen, file.path(dir, 'seen.txt'))",
        "run_mofa2_integration <- stub_run('mofa2')",
        "run_diablo_integration <- stub_run('diablo')",
        "run_snf_integration <- stub_run('snf')",
        "write_mofa_results <- write_diablo_results <- write_snf_results <- stub_write",
        "plot_diablo_feature_heatmap <- function(...) NULL",
        "list(tar_target(cfg_file, 'cfg.rds', format = 'file'),",
        "     tar_target(config, readRDS(cfg_file)),",
        "     tar_target(run_dir, file.path(getwd(), 'run')),",
        "     pipe_multiomics_bundle_inputs())"
    ), file.path(proj, "_targets.R"))
    engines <- c("multiomics_mofa", "multiomics_diablo", "multiomics_snf")
    make <- function() suppressWarnings(suppressMessages(
        targets::tar_make(callr_function = NULL, reporter = "silent")))
    rebuilt <- function() {
        p <- targets::tar_progress()
        intersect(engines, p$name[p$progress != "skipped"])
    }

    withr::with_dir(proj, {
        make()
        expect_identical(rebuilt(), engines)
        status <- utils::read.csv(targets::tar_read(multiomics_engine_status))
        expect_identical(status$status, rep("ok", 3))

        cfg$modes$multiomics$integration <- list(snf = list(K = 5))
        save_cfg(cfg); make()
        expect_identical(rebuilt(), "multiomics_snf")
        expect_identical(readLines(file.path("run", "multiomics", "integration", "snf",
                                             "seen.txt")), "list(K = 5)")

        cfg$modes$multiomics$integration$mofa2 <- list(num_factors = 3)
        save_cfg(cfg); make()
        expect_identical(rebuilt(), "multiomics_mofa")

        # Shared input: every engine reruns.
        cfg$modes$multiomics$feature_selection <- list(top_n = 3)
        save_cfg(cfg); make()
        expect_identical(rebuilt(), engines)

        # A deleted output, model file included, is rebuilt rather than cached.
        hdf5 <- file.path("run", "multiomics", "integration", "mofa", "mofa_model.hdf5")
        file.remove(hdf5)
        expect_true("multiomics_mofa" %in% targets::tar_outdated(callr_function = NULL))
        make()
        expect_true(file.exists(hdf5))

        # An explicitly requested engine without its software fails visibly:
        # its own target errors after recording why; the other engines still
        # complete, and no combined summary is left claiming otherwise.
        withr::local_options(stub_missing = "SNFtool")
        cfg$modes$multiomics$integration$methods <- c("MOFA2", "DIABLO", "SNF")
        save_cfg(cfg); make()
        expect_true("multiomics_snf" %in% targets::tar_errored())
        expect_match(targets::tar_meta(multiomics_snf, error)$error,
                     "SNF integration failed: package 'SNFtool' is not installed")
        snf_status <- file.path("run", "multiomics", "integration", "snf", "engine_status.csv")
        expect_identical(utils::read.csv(snf_status)$status, "failed")
        expect_true(file.exists(file.path("run", "multiomics", "integration", "diablo",
                                          "seen.txt")))
        # Whether or not {targets} still runs the summary after an upstream
        # error, no combined file may claim SNF succeeded: there is none, or
        # it records the failure (and the summary errored naming it).
        combined <- file.path("run", "multiomics", "integration", "engine_status.csv")
        if (file.exists(combined)) {
            tab <- utils::read.csv(combined, stringsAsFactors = FALSE)
            expect_identical(tab$status[tab$engine == "SNF"], "failed")
            expect_true("multiomics_engine_status" %in% targets::tar_errored())
        }

        # Installing the missing package reruns that engine alone, and the
        # failure clears.
        options(stub_missing = NULL); make()
        expect_identical(rebuilt(), "multiomics_snf")
        expect_identical(targets::tar_errored(), character(0))

        # A transient failure is retried on the next run, without
        # tar_invalidate() or a config change, and clears once it succeeds.
        options(stub_fail = "diablo")
        cfg$modes$multiomics$integration$diablo <- list(ncomp = 3)
        save_cfg(cfg); make()
        expect_identical(rebuilt(), "multiomics_diablo")
        expect_true("multiomics_diablo" %in% targets::tar_errored())
        options(stub_fail = NULL); make()
        expect_identical(rebuilt(), "multiomics_diablo")
        expect_identical(targets::tar_errored(), character(0))
        make()
        expect_identical(rebuilt(), character(0))     # nothing failed: nothing retried

        # The combined status file is tracked too.
        combined <- file.path("run", "multiomics", "integration", "engine_status.csv")
        file.remove(combined)
        make()
        expect_true(file.exists(combined))
    })
})


# --- contrasts -------------------------------------------------------------------------

resolved <- function(cfg) {
    x <- loaded_and_linked(cfg)
    suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg))
}

test_that("contrasts pair by key in the recorded direction, whatever their order", {
    two <- data.frame(Contrast_name = c("B_vs_A", "C_vs_A"), Factor = "condition",
                      Numerator = c("B", "C"), Denominator = "A")
    cond <- c("A", "A", "B", "B", "C", "C")
    rp <- rna_parts(cond = cond, contrasts = two)
    m <- metab_parts(cond = cond)
    m$de$de_tables <- m$de$de_tables[c(1, 1)]
    names(m$de$de_tables) <- c("C_vs_A", "B_vs_A")
    m$de$contrasts <- data.frame(label = c("C_vs_A", "B_vs_A"), expression = c("C - A", "B - A"),
                                 condition_column = "condition")
    out <- resolved(bundle_config(c(rnaseq = write_bundle("rnaseq", rp),
                                    metabolomics = write_bundle("metabolomics", m))))
    for (k in unique(out$canonical_key)) {
        r <- out[out$canonical_key == k, ]
        expect_length(unique(r$numerator), 1L)
        expect_identical(r$direction_source, c("recorded", "recorded"))
    }
    expect_setequal(out$label[out$omics == "metabolomics"], c("B_vs_A", "C_vs_A"))
})

test_that("a reversed direction stops and is never flipped", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts(label = "A_vs_B", num = "A", den = "B"))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p),
                         contrasts = list(B_vs_A = list(rnaseq = "B_vs_A", proteomics = "A_vs_B")))
    expect_error(resolved(cfg), "opposite directions")
})

test_that("an unknown direction must be declared, and a declaration must match a record", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts(contrasts = FALSE, method = "precomputed"))
    # No recorded contrasts means no recorded condition column either.
    bio <- list(condition = list(rnaseq = "condition", proteomics = "Group"))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p), samples = list(biological = bio))
    expect_error(resolved(cfg), "direction of contrast 'B_vs_A' of the proteomics bundle is unknown")

    cfg$modes$multiomics$contrasts <- list(B_vs_A = list(
        rnaseq = "B_vs_A", proteomics = list(label = "B_vs_A", numerator = "B", denominator = "A")))
    out <- resolved(cfg)
    expect_identical(out$direction_source[out$omics == "proteomics"], "declared")

    cfg$modes$multiomics$contrasts$B_vs_A$rnaseq <- list(label = "B_vs_A", numerator = "A",
                                                          denominator = "B")
    expect_error(resolved(cfg), "contradicts the one it recorded")
})

test_that("a metabolomics expression that is not a simple difference has unknown direction", {
    r <- write_bundle("rnaseq", rna_parts())
    m <- write_bundle("metabolomics", metab_parts(expression = "(B + C)/2 - A"))
    expect_error(resolved(bundle_config(c(rnaseq = r, metabolomics = m))), "is unknown")
})

test_that("unmatched contrasts stop unless an explicit map selects them", {
    two <- data.frame(Contrast_name = c("B_vs_A", "C_vs_A"), Factor = "condition",
                      Numerator = c("B", "C"), Denominator = "A")
    r <- write_bundle("rnaseq", rna_parts(cond = c("A", "A", "B", "B", "C", "C"), contrasts = two))
    p <- write_bundle("proteomics", prot_parts(cond = c("A", "A", "B", "B", "C", "C")))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p))
    expect_error(resolved(cfg), "do not hold the same contrasts")

    cfg$modes$multiomics$contrasts <- list(BvA = list(rnaseq = "B_vs_A", proteomics = "B_vs_A"))
    x <- loaded_and_linked(cfg)
    expect_message(out <- resolve_bundle_contrasts(x$loaded, x$linked, cfg), "leaves out 1")
    expect_identical(attr(out, "excluded")$label, "C_vs_A")
    expect_identical(unique(out$canonical_key), "BvA")
    expect_true(all(out$cross_omics))
    expect_null(attr(out, "absent"))
})

test_that("a contrast mapped for only some omics is kept, recorded and not cross-omics", {
    two <- data.frame(Contrast_name = c("B_vs_A", "C_vs_A"), Factor = "condition",
                      Numerator = c("B", "C"), Denominator = "A")
    cond <- c("A", "A", "B", "B", "C", "C")
    r <- write_bundle("rnaseq", rna_parts(cond = cond, contrasts = two))
    p <- write_bundle("proteomics", prot_parts(cond = cond))
    cfg <- bundle_config(c(rnaseq = r, proteomics = p),
                         contrasts = list(BvA = list(rnaseq = "B_vs_A", proteomics = "B_vs_A"),
                                          CvA = list(rnaseq = "C_vs_A")))
    x <- loaded_and_linked(cfg)
    msgs <- character(0)
    out <- withCallingHandlers(resolve_bundle_contrasts(x$loaded, x$linked, cfg),
                               message = function(m) {
                                   msgs <<- c(msgs, conditionMessage(m))
                                   invokeRestart("muffleMessage")
                               })
    expect_true(any(grepl("CvA lacks proteomics", msgs, fixed = TRUE)))
    expect_identical(attr(out, "absent"),
                     data.frame(canonical_key = "CvA", omics = "proteomics",
                                stringsAsFactors = FALSE))
    expect_null(attr(out, "excluded"))
    expect_identical(out$n_omics[out$canonical_key == "CvA"], 1L)
    expect_false(out$cross_omics[out$canonical_key == "CvA"])
    expect_true(all(out$cross_omics[out$canonical_key == "BvA"]))

    de <- standardize_bundle_de(x$loaded, out)
    expect_identical(names(de$CvA), "transcriptomics")
    expect_identical(attr(de, "cross_omics"), c(BvA = TRUE, CvA = FALSE))
})

test_that("different condition columns must be declared one variable", {
    r <- write_bundle("rnaseq", rna_parts())
    p <- write_bundle("proteomics", prot_parts())
    # Default: each omics' own DE column is 'condition' -> comparable.
    expect_error(resolved(bundle_config(c(rnaseq = r, proteomics = p))), NA)
    # A declared variable must cover every selected omics.
    cfg <- bundle_config(c(rnaseq = r, proteomics = p),
                         samples = list(biological = list(cond = list(rnaseq = "condition"))))
    expect_error(resolved(cfg), "must name a column for every selected omics")
    # Declared variables that agree but do not link condition and Group.
    pp <- prot_parts()
    pp$pre$meta$grp2 <- pp$pre$meta$Group
    cfg <- bundle_config(c(rnaseq = r, proteomics = write_bundle("proteomics", pp)),
                         samples = list(biological = list(
                             cond = list(rnaseq = "condition", proteomics = "grp2"))))
    expect_error(resolved(cfg), "Declare them as one variable")
})


# --- standardized DE -----------------------------------------------------------------

test_that("bundle mode reads proteomics log2FC.imputs, never the rounded linear ratio", {
    r <- write_bundle("rnaseq", rna_parts())
    pp <- prot_parts()
    p <- write_bundle("proteomics", pp)
    cfg <- bundle_config(c(rnaseq = r, proteomics = p))
    x <- loaded_and_linked(cfg)
    ct <- suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg))
    de <- standardize_bundle_de(x$loaded, ct)
    expect_named(de, normalize_contrast_key("B_vs_A"))
    expect_identical(de[[1]]$proteomics$log2fc, pp$de$summary_df$log2FC.imputs.B_vs_A)
    expect_identical(de[[1]]$transcriptomics,
                     extract_de_tables(x$loaded$bundles$rnaseq$de, "transcriptomics")[["B_vs_A"]])

    p_nolog <- write_bundle("proteomics", prot_parts(with_log2 = FALSE))
    cfg2 <- bundle_config(c(rnaseq = r, proteomics = p_nolog))
    x2 <- loaded_and_linked(cfg2)
    ct2 <- suppressMessages(resolve_bundle_contrasts(x2$loaded, x2$linked, cfg2))
    # The exact column name: a doubled "imputs." once let this pass for the wrong reason.
    expect_error(standardize_bundle_de(x2$loaded, ct2), "no 'log2FC.imputs.B_vs_A' or",
                 fixed = TRUE)
})

test_that("the legacy proteomics extractor still reads linearFC by default", {
    sdf <- prot_parts()$de$summary_df       # real build_de_summary() column names
    legacy <- extract_proteomics_de_tables(list(summary_df = sdf), harmonization_res = NULL)
    lin <- sdf$linearFC.imputs.B_vs_A
    expect_length(legacy, 1L)
    expect_identical(legacy[[1]]$feature_id, sdf$FeatureID)
    expect_equal(legacy[[1]]$log2fc, ifelse(lin >= 0, log2(abs(lin)), -log2(abs(lin))))
    # Rounded, so it differs from the unrounded column bundle mode reads.
    expect_false(isTRUE(all.equal(legacy[[1]]$log2fc, sdf$log2FC.imputs.B_vs_A)))
})

test_that("an unreadable proteomics summary stops instead of re-running limma", {
    sdf <- data.frame(FeatureID = "P01", other = 1)
    expect_error(extract_proteomics_de_tables(list(summary_df = sdf), NULL,
                                              fold_change = "log2FC.imputs", allow_recompute = FALSE),
                 "recomputing it is not allowed")
})

test_that("the legacy extractor still converts the rounded linear ratio", {
    pp <- prot_parts()
    t <- extract_proteomics_de_tables(pp$de, NULL)[[1]]
    lin <- pp$de$summary_df$linearFC.imputs.B_vs_A
    expect_identical(t$log2fc, ifelse(lin >= 0, log2(abs(lin)), -log2(abs(lin))))
    expect_identical(names(extract_proteomics_de_tables(pp$de, NULL)), "B_vs_A")
})

test_that("the proteomics ID column is the run's de_table.id_col", {
    r <- write_bundle("rnaseq", rna_parts())
    pp <- prot_parts()
    names(pp$de$summary_df)[names(pp$de$summary_df) == "FeatureID"] <- "Protein.Group"
    pp$config$modes$proteomics$de_table <- list(id_col = "Protein.Group")
    cfg <- bundle_config(c(rnaseq = r, proteomics = write_bundle("proteomics", pp)))
    x <- loaded_and_linked(cfg)
    ct <- suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg))
    de <- standardize_bundle_de(x$loaded, ct)
    expect_identical(de[[1]]$proteomics$feature_id, pp$de$summary_df$Protein.Group)

    pp$config$modes$proteomics$de_table <- list(id_col = "Nope")
    cfg2 <- bundle_config(c(rnaseq = r, proteomics = write_bundle("proteomics", pp)))
    x2 <- loaded_and_linked(cfg2)
    ct2 <- suppressMessages(resolve_bundle_contrasts(x2$loaded, x2$linked, cfg2))
    expect_error(standardize_bundle_de(x2$loaded, ct2), "no feature-ID column 'Nope'")
})

test_that("numeric proteomics IDs map by position only when annotations confirm it", {
    b <- list(manifest = list(bundle_id = "x"))
    pp <- prot_parts(numeric_ids = TRUE)
    b$pre <- pp$pre
    b$de <- pp$de
    map <- bundle_protein_id_map(b)
    expect_identical(unname(map[as.character(pp$de$summary_df$FeatureID)]),
                     rownames(pp$pre$expr_work)[pp$de$summary_df$FeatureID])

    b$de$summary_df$Genes[1] <- "other"
    expect_error(bundle_protein_id_map(b), "differs; the positional mapping is not valid")

    b$de <- prot_parts(numeric_ids = TRUE, annot = FALSE)$de
    expect_error(bundle_protein_id_map(b), "no annotation column")

    b$de$summary_df$FeatureID[1] <- 99
    expect_error(bundle_protein_id_map(b), "not a permutation")
})


# --- lipidomics as a bundle input (WP3-Lipidomics) ------------------------------------

test_that("lipidomics is a bundle-mode omics, keyed by its own assay", {
    expect_error(validate_config(bundle_config(c(rnaseq = "/b/r", lipidomics = "/b/l"))), NA)
    ok <- bundle_config(c(rnaseq = "/b/r", lipidomics = "/b/l"),
                        feature_selection = list(per_omics = list(lipidomics = 50)))
    expect_error(validate_config(ok), NA)
    bad <- bundle_config(c(rnaseq = "/b/r", lipidomics = "/b/l"),
                         feature_selection = list(per_omics = list(metabolomics = 50)))
    expect_error(validate_config(bad), "unknown assay")
})

test_that("a lipidomics organism must be declared; the pathway module's is never read", {
    r <- write_bundle("rnaseq", rna_parts())
    l <- write_bundle("lipidomics", lipid_parts(pathway_organism = "Mus musculus"))
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, lipidomics = l))),
                 "No organism is recorded for the lipidomics bundle")
    ok <- load_selected_bundles(bundle_config(c(rnaseq = r, lipidomics = l),
                                              organism = "Homo sapiens"))
    expect_named(ok$bundles, c("rnaseq", "lipidomics"))
    expect_identical(ok$organism$organism, "homo sapiens")
    expect_identical(ok$organism$per_omics$source, c("recorded", "declared"))
    # Declaring the pathway module's organism does not make it the data's: it
    # contradicts the organism RNA recorded.
    expect_error(load_selected_bundles(bundle_config(c(rnaseq = r, lipidomics = l),
                                                     organism = "Mus musculus")),
                 "contradicts")
    # Even when it agrees, it is declared, not recorded.
    l_h <- write_bundle("lipidomics", lipid_parts(pathway_organism = "Homo sapiens"))
    ok_h <- load_selected_bundles(bundle_config(c(rnaseq = r, lipidomics = l_h),
                                                organism = "Homo sapiens"))
    expect_identical(ok_h$organism$per_omics$source, c("recorded", "declared"))
    expect_error(load_selected_bundles(bundle_config(c(metabolomics = l, rnaseq = r),
                                                     organism = "Homo sapiens")),
                 "points to a lipidomics bundle")
})

test_that("lipidomics samples are its biological samples, mapped like any omics", {
    r <- write_bundle("rnaseq", rna_parts())
    l <- write_bundle("lipidomics", lipid_parts(ids = sprintf("L_S%d", 1:6)))
    cfg <- bundle_config(c(rnaseq = r, lipidomics = l), organism = "Homo sapiens",
                         samples = list(file = "map.tsv"))
    map <- file.path(cfg$project$dir, "data", "map.tsv")
    dir.create(dirname(map), recursive = TRUE)
    utils::write.table(data.frame(omics = rep(c("rnaseq", "lipidomics"), each = 6),
                                  sample_id = c(sprintf("S%d", 1:6), sprintf("L_S%d", 1:6)),
                                  canonical_id = rep(sprintf("X%d", 1:6), 2)),
                       map, sep = "\t", quote = FALSE, row.names = FALSE)
    l2 <- loaded_and_linked(cfg)$linked
    expect_identical(l2$omics$lipidomics$rule, "all_columns")
    expect_identical(l2$omics$lipidomics$sample_col, "sample_id")
    li <- l2$links[l2$links$omics == "lipidomics", ]
    expect_identical(li$sample_id, sprintf("L_S%d", 1:6))
    expect_identical(li$canonical_id, sprintf("X%d", 1:6))
    expect_identical(li$assay, rep("lipidomics", 6))
    # The pools the bundle names are not samples of it.
    expect_false(any(c("Pool1", "Pool2") %in% l2$links$sample_id))
})

test_that("lipidomics contrasts pair in their recorded direction; a reversed one stops", {
    r <- write_bundle("rnaseq", rna_parts())
    l <- write_bundle("lipidomics", lipid_parts())
    out <- resolved(bundle_config(c(rnaseq = r, lipidomics = l), organism = "Homo sapiens"))
    li <- out[out$omics == "lipidomics", ]
    expect_identical(c(li$label, li$numerator, li$denominator, li$factor,
                       li$direction_source, li$assay),
                     c("B_vs_A", "B", "A", "condition", "recorded", "lipidomics"))
    expect_true(li$cross_omics)

    rev_l <- write_bundle("lipidomics", lipid_parts(expression = "A - B", label = "A_vs_B"))
    cfg <- bundle_config(c(rnaseq = r, lipidomics = rev_l), organism = "Homo sapiens",
                         contrasts = list(B_vs_A = list(rnaseq = "B_vs_A", lipidomics = "A_vs_B")))
    expect_error(resolved(cfg), "opposite directions")
})

test_that("lipidomics DE is read as the run stored it; untested lipids are left out", {
    std_lipid <- function(lp) {
        cfg <- bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts()),
                               lipidomics = write_bundle("lipidomics", lp)),
                             organism = "Homo sapiens", env = parent.frame())
        x <- loaded_and_linked(cfg)
        ct <- suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg))
        standardize_bundle_de(x$loaded, ct)[[1]]$lipidomics
    }
    lp <- lipid_parts()
    tbl <- lp$de$de_tables$B_vs_A
    tested <- !is.na(tbl$P.Value)
    got <- std_lipid(lp)
    expect_identical(got$feature_id, tbl$feature_id[tested])
    expect_identical(got$log2fc, tbl$logFC[tested])
    expect_identical(got$pvalue, tbl$P.Value[tested])
    expect_identical(got$padj, tbl$adj.P.Val[tested])
    expect_identical(got$statistic, tbl$statistic[tested])
    # The signed statistic is carried only for a test that has one.
    expect_true(all(is.na(std_lipid(lipid_parts(method = "wilcoxon"))$statistic)))
})

test_that("the lipidomics assay keeps its values and each lipid its own annotation", {
    skip_if_not_installed("MultiAssayExperiment")
    lp <- lipid_parts(ids = sprintf("S%d", 4:9), cond = c("B", "B", "B", "A", "A", "B"))
    x <- loaded_and_linked(bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts()),
                                           lipidomics = write_bundle("lipidomics", lp)),
                                         organism = "Homo sapiens"))
    mae <- build_mae_from_bundles(x$linked, x$loaded)
    ex <- MultiAssayExperiment::experiments(mae)$lipidomics

    # Values as exported, the missing one included; nothing padded.
    expect_identical(SummarizedExperiment::assay(ex, "expr"), lp$pre$expr_work)
    expect_true(is.na(SummarizedExperiment::assay(ex, "expr")["PC 36:2", "S4"]))

    # Each lipid's annotation, by feature ID; a missing annotation stays missing.
    rd <- as.data.frame(SummarizedExperiment::rowData(ex))
    expect_identical(rownames(rd), lp$pre$row_data$feature_id)
    for (cn in c("feature_id", "Name", "lipid_class")) {
        expect_identical(rd[[cn]], lp$pre$row_data[[cn]], info = cn)
    }
    expect_true(is.na(rd["Cer d18:1/24:0", "lipid_class"]))
    # The bundle's own row_data is read, not changed.
    expect_identical(rownames(x$loaded$bundles$lipidomics$pre$row_data),
                     rownames(lp$pre$row_data))

    # Union of samples: three shared with RNA, three lipidomics only.
    expect_setequal(rownames(MultiAssayExperiment::colData(mae)), sprintf("S%d", 1:9))
    md <- S4Vectors::metadata(mae)
    expect_identical(md$overlap$n_samples[md$overlap$pattern == "transcriptomics+lipidomics"], 3L)
    expect_identical(md$overlap$n_samples[md$overlap$pattern == "lipidomics"], 3L)
    expect_identical(unname(md$sample_rule["lipidomics"]), "all_columns")
})

test_that("lipidomics annotation that does not follow the matrix rows stops", {
    lp <- lipid_parts()
    lp$pre$row_data <- lp$pre$row_data[c(2, 1, 3:8), ]
    cfg <- bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts()),
                           lipidomics = write_bundle("lipidomics", lp)),
                         organism = "Homo sapiens")
    expect_error(loaded_and_linked(cfg), "is not the rows of pre\\$expr_work")
})


# --- four layers together ---------------------------------------------------------------

# RNA, proteomics and metabolomics on S1-S8; lipidomics on S1-S10, so S9 and
# S10 are lipidomics only. Feature selection keeps every usable feature.
four_layer_cfg <- function(env = parent.frame()) {
    ids  <- sprintf("S%d", 1:8)
    cond <- rep(c("A", "B"), each = 4)
    bundle_config(c(rnaseq = write_bundle("rnaseq", rna_parts(ids, cond), env = env),
                    proteomics = write_bundle("proteomics", prot_parts(ids, cond), env = env),
                    metabolomics = write_bundle("metabolomics", metab_parts(ids, cond), env = env),
                    lipidomics = write_bundle("lipidomics",
                                              lipid_parts(sprintf("S%d", 1:10), c(cond, "A", "B")),
                                              env = env)),
                  organism = "Homo sapiens",
                  feature_selection = list(min_var_percentile = 0), env = env)
}

four_layer_mae <- function(cfg) {
    x <- loaded_and_linked(cfg)
    build_mae_from_bundles(x$linked, x$loaded)
}

test_that("four layers: the WP3 inputs hold every omics, linked, paired and unpadded", {
    skip_if_not_installed("MultiAssayExperiment")
    cfg <- four_layer_cfg()
    expect_error(validate_config(cfg), NA)
    x <- loaded_and_linked(cfg)
    expect_identical(x$loaded$organism$per_omics$source,
                     c("recorded", "recorded", "recorded", "declared"))
    expect_identical(as.vector(table(x$linked$links$omics)[c("rnaseq", "proteomics",
                                                             "metabolomics", "lipidomics")]),
                     c(8L, 8L, 8L, 10L))
    expect_identical(x$linked$omics$metabolomics$rule, "de_tested")      # QC left out
    expect_identical(x$linked$omics$lipidomics$rule, "all_columns")

    ct <- suppressMessages(resolve_bundle_contrasts(x$loaded, x$linked, cfg))
    expect_identical(nrow(ct), 4L)
    expect_length(unique(ct$canonical_key), 1L)
    expect_true(all(ct$numerator == "B" & ct$denominator == "A"))
    expect_true(all(ct$direction_source == "recorded" & ct$cross_omics & ct$n_omics == 4L))

    mae <- build_mae_from_bundles(x$linked, x$loaded)
    ex <- MultiAssayExperiment::experiments(mae)
    expect_named(ex, c("transcriptomics", "proteomics", "metabolomics", "lipidomics"))
    expect_setequal(rownames(MultiAssayExperiment::colData(mae)), sprintf("S%d", 1:10))
    ov <- S4Vectors::metadata(mae)$overlap
    expect_identical(ov$n_samples[ov$pattern == "transcriptomics+proteomics+metabolomics+lipidomics"], 8L)
    expect_identical(ov$n_samples[ov$pattern == "lipidomics"], 2L)
    expect_identical(SummarizedExperiment::assay(ex$lipidomics, "expr"),
                     x$loaded$bundles$lipidomics$pre$expr_work)

    de <- standardize_bundle_de(x$loaded, ct)
    expect_named(de[[1]], c("transcriptomics", "proteomics", "metabolomics", "lipidomics"))
    tbl <- x$loaded$bundles$lipidomics$de$de_tables$B_vs_A
    expect_identical(de[[1]]$lipidomics$log2fc, tbl$logFC[!is.na(tbl$P.Value)])
})

# Engine validation, apart from the inputs above: an engine counts only when it
# ran and wrote an "ok" status on all four layers. Without its software the
# test is skipped, and a skip is reported as one, never as an integration.
four_layer_engine <- function(engine, integration = NULL) {
    sw <- engine_software(engine)
    if (!is.null(sw$problem)) skip(paste(engine, "is not available:", sw$problem))
    cfg <- four_layer_cfg(env = parent.frame())
    cfg$modes$multiomics$integration <- integration
    out <- withr::local_tempdir(.local_envir = parent.frame())
    f <- suppressWarnings(suppressMessages(mod_multiomics_engine(
        engine, four_layer_mae(cfg), multiomics_engine_config(cfg, engine), out, sw)))
    list(status = utils::read.csv(f[basename(f) == "engine_status.csv"],
                                  stringsAsFactors = FALSE),
         files = f)
}

four_layers <- c("transcriptomics", "proteomics", "metabolomics", "lipidomics")

# Per-layer feature counts from an engine's status record ("views"): features
# selected, dropped for a missing value, dropped as constant, and in. A layer
# the engine did not use has no entry (NA).
four_layer_views <- function(views) {
    v <- t(vapply(four_layers, function(a) {
        m <- regmatches(views, regexec(paste0(
            "(^|; )", a, ":(\\d+) selected,(\\d+) with missing values dropped,",
            "(\\d+) constant dropped,(\\d+) features in"), views))[[1]]
        if (length(m) == 0) return(rep(NA_integer_, 4))
        as.integer(m[3:6])
    }, integer(4)))
    colnames(v) <- c("selected", "missing", "constant", "features_in")
    v
}

# Every layer took part: each is in the record, analysed with its features, the
# lipid with a missing value dropped (not filled) and nothing else.
expect_all_four_layers <- function(views) {
    v <- four_layer_views(views)
    expect_false(anyNA(v), info = views)
    expect_identical(unname(v[, "features_in"]), c(8L, 8L, 8L, 8L), info = views)
    expect_identical(unname(v[, "missing"]), c(0L, 0L, 0L, 1L), info = views)
    expect_identical(unname(v[, "selected"]), c(8L, 8L, 8L, 7L), info = views)
}

test_that("four layers: SNF integrates all of them on the complete cases", {
    skip_if_not_installed("MultiAssayExperiment")
    st <- four_layer_engine("SNF")$status
    expect_identical(st$status, "ok", info = st$reason)
    expect_identical(c(st$n_samples_union, st$n_samples_used), c(10L, 8L))
    expect_all_four_layers(st$views)
})

test_that("four layers: DIABLO integrates all of them on the complete cases", {
    skip_if_not_installed("MultiAssayExperiment")
    res <- four_layer_engine("DIABLO")
    st <- res$status
    expect_identical(st$status, "ok", info = st$reason)
    expect_identical(c(st$n_samples_union, st$n_samples_used), c(10L, 8L))
    expect_all_four_layers(st$views)
    # A block per layer in the fitted model: each has sample scores on the
    # complete cases and top features of its own.
    for (a in four_layers) {
        sc <- res$files[basename(res$files) == paste0("diablo_scores_", a, ".csv")]
        tf <- res$files[basename(res$files) == paste0("diablo_top_features_", a, ".csv")]
        expect_length(sc, 1L)
        expect_length(tf, 1L)
        scores <- utils::read.csv(sc, row.names = 1)
        expect_identical(rownames(scores), sprintf("S%d", 1:8), info = a)
        expect_false(anyNA(as.matrix(scores)), info = a)
        expect_gt(nrow(utils::read.csv(tf)), 0L)
    }
    # The lipidomics block carries the seven usable lipids; the one with a
    # missing value is not among them.
    lipid_top <- utils::read.csv(res$files[basename(res$files) ==
                                               "diablo_top_features_lipidomics.csv"],
                                 stringsAsFactors = FALSE)
    expect_length(unique(lipid_top$feature), 7L)
    expect_false("PC 36:2" %in% lipid_top$feature)
})

# MOFA2 needs Python (mofapy2), so it is opt-in, as in
# test-multiomics-engine-targets.R; without RUN_MOFA_TESTS=1 or its software the
# test is skipped and reported as a skip, never as an integration. Its own
# contract (ADR 0004): the union of samples, an unmeasured sample left NA.
test_that("four layers: MOFA2 trains on all of them over the union of samples (opt-in)", {
    if (!identical(Sys.getenv("RUN_MOFA_TESTS"), "1")) {
        skip(paste0("Set RUN_MOFA_TESTS=1 to train MOFA2 (needs MOFA2, and RETICULATE_PYTHON ",
                    "pointing at Python with mofapy2 >= 0.7.5; see R/domain/multiomics/README.md)."))
    }
    skip_if_not_installed("MultiAssayExperiment")
    union_ids <- sprintf("S%d", 1:10)
    res <- four_layer_engine("MOFA2", integration = list(
        mofa2 = list(num_factors = 2, convergence_mode = "fast", seed = 7)))
    st <- res$status
    expect_identical(st$status, "ok", info = st$reason)
    expect_match(st$package_version, "mofapy2 .* via reticulate")
    # Partial overlap: S9 and S10 are lipidomics only, and all ten are used.
    expect_identical(c(st$n_samples_union, st$n_samples_used), c(10L, 10L))
    for (a in four_layers) {
        expect_match(st$views, paste0("(^|; )", a, ":8 selected of 8 usable/8 features"),
                     info = a)
    }

    # The model as trained and saved.
    hdf5 <- res$files[basename(res$files) == "mofa_model.hdf5"]
    expect_length(hdf5, 1L)
    expect_gt(file.size(hdf5), 0)
    model <- MOFA2::load_model(hdf5)

    # Every layer is a view of the trained model, with weights for its
    # features and a variance explained, and its weights are written out.
    expect_setequal(MOFA2::views_names(model), four_layers)
    w <- MOFA2::get_weights(model)
    r2 <- MOFA2::get_variance_explained(model)$r2_total[[1]]
    for (a in four_layers) {
        expect_identical(nrow(w[[a]]), 8L, info = a)
        expect_true(all(is.finite(w[[a]])), info = a)
        expect_true(is.finite(r2[[a]]), info = a)
        expect_length(res$files[basename(res$files) == paste0("mofa_weights_", a, ".csv")], 1L)
    }

    # One finite factor row per canonical sample of the union, no duplicate,
    # in the model and in the CSV alike.
    z <- MOFA2::get_factors(model)[[1]]
    expect_setequal(rownames(z), union_ids)
    expect_false(anyDuplicated(rownames(z)) > 0)
    expect_true(all(is.finite(z)))
    fac <- utils::read.csv(res$files[basename(res$files) == "mofa_factors.csv"],
                           stringsAsFactors = FALSE)
    expect_setequal(fac$sample_id, union_ids)
    expect_false(anyDuplicated(fac$sample_id) > 0)
    rownames(fac) <- fac$sample_id
    expect_equal(unname(as.matrix(fac[rownames(z), colnames(z)])), unname(z), tolerance = 1e-6)

    # Missing observations stay missing, never filled: the samples a layer did
    # not measure, and the one value the lipidomics run left missing.
    d <- MOFA2::get_data(model)
    for (a in setdiff(four_layers, "lipidomics")) {
        expect_true(all(is.na(d[[a]][[1]][, c("S9", "S10")])), info = a)
        expect_false(anyNA(d[[a]][[1]][, sprintf("S%d", 1:8)]), info = a)
    }
    lip <- d$lipidomics[[1]]
    expect_true(is.na(lip["PC 36:2", "S1"]))
    expect_identical(sum(is.na(lip[, union_ids])), 1L)
})
