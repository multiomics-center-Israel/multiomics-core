# Tests for config validation functions
# test-config-validation.R

# --- Proteomics Config Mock ---

create_mock_proteomics_config <- function() {
    list(
        engine = "maxquant",
        scale_in = "log2",
        id_columns = list(
            protein_id = "Protein.IDs",
            sample_col = "SampleID"
        ),
        imputation = list(
            method = "perseus_like",
            no_repetitions = 5,
            min_no_passed = 3,
            width = 0.3,
            downshift = 1.8
        ),
        de = list(
            method = "limma",
            p_cutoff = 0.05,
            linear_fc_cutoff = 1.5,
            p_adjust_method = "BH"
        ),
        pathway = list(
            gsea_ranking = "stat"
        ),
        ppi = list(
            enabled = TRUE,
            significance_threshold = 0.05,
            string_score_threshold = 400,
            lfc_threshold = 0,
            active_subnetwork = FALSE,
            complex_analysis = FALSE
        ),
        advanced_stats = list(
            enabled = TRUE,
            bootstrap_n = 1000,
            ci_level = 0.95,
            run_robust_regression = FALSE,
            run_power_analysis = TRUE
        )
    )
}

test_that("validate_proteomics_config passes with valid config", {
    cfg <- create_mock_proteomics_config()
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config rejects the removed fdrtool option", {
    cfg <- create_mock_proteomics_config()
    cfg$de$fdrtool_correction <- TRUE
    expect_error(validate_proteomics_config(cfg), "fdrtool_correction was removed")
})

test_that("validate_proteomics_config accepts a leftover fdrtool_correction: false", {
    cfg <- create_mock_proteomics_config()
    cfg$de$fdrtool_correction <- FALSE
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config warns when the removed domain analysis is enabled", {
    cfg <- create_mock_proteomics_config()
    cfg$domain_analysis <- list(enabled = TRUE)
    expect_warning(validate_proteomics_config(cfg),
                   "domain_analysis.*has been removed")
})

test_that("validate_proteomics_config is silent about a disabled or absent domain_analysis", {
    cfg <- create_mock_proteomics_config()
    expect_no_warning(validate_proteomics_config(cfg))
    cfg$domain_analysis <- list(enabled = FALSE)
    expect_no_warning(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on missing protein_id", {
    cfg <- create_mock_proteomics_config()
    cfg$id_columns$protein_id <- NULL
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on missing sample_col", {
    cfg <- create_mock_proteomics_config()
    cfg$id_columns$sample_col <- NULL
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on invalid imputation method", {
    cfg <- create_mock_proteomics_config()
    cfg$imputation$method <- "invalid_method"
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on p_cutoff > 1", {
    cfg <- create_mock_proteomics_config()
    cfg$de$p_cutoff <- 1.5
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on p_cutoff < 0", {
    cfg <- create_mock_proteomics_config()
    cfg$de$p_cutoff <- -0.1
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config passes with valid PPI config", {
    cfg <- create_mock_proteomics_config()
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on PPI significance_threshold > 1", {
    cfg <- create_mock_proteomics_config()
    cfg$ppi$significance_threshold <- 1.5
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on PPI string_score_threshold > 1000", {
    cfg <- create_mock_proteomics_config()
    cfg$ppi$string_score_threshold <- 1500
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config passes with valid advanced_stats config", {
    cfg <- create_mock_proteomics_config()
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on bootstrap_n < 100", {
    cfg <- create_mock_proteomics_config()
    cfg$advanced_stats$bootstrap_n <- 50
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on ci_level > 0.999", {
    cfg <- create_mock_proteomics_config()
    cfg$advanced_stats$ci_level <- 1.0
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config allows NULL optional sections", {
    cfg <- create_mock_proteomics_config()
    cfg$ppi <- NULL
    cfg$advanced_stats <- NULL
    cfg$pathway <- NULL
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on min_no_passed > no_repetitions", {
    cfg <- create_mock_proteomics_config()
    cfg$imputation$min_no_passed <- 10
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on invalid DE method", {
    cfg <- create_mock_proteomics_config()
    cfg$de$method <- "invalid_de"
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config errors on invalid p_adjust_method", {
    cfg <- create_mock_proteomics_config()
    cfg$de$p_adjust_method <- "invalid_padj"
    expect_error(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config accepts the pooled_ranking block", {
    cfg <- create_mock_proteomics_config()
    cfg$pathway$pooled_ranking <- list(
        enabled = TRUE,
        camerapr = list(inter_gene_cor = 0.01, use_ranks = FALSE)
    )
    expect_true(validate_proteomics_config(cfg))
    cfg$pathway$pooled_ranking$camerapr$inter_gene_cor <- 0
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config rejects invalid pooled_ranking settings", {
    base <- create_mock_proteomics_config()
    base$pathway$pooled_ranking <- list(
        enabled = TRUE,
        camerapr = list(inter_gene_cor = 0.01, use_ranks = FALSE)
    )
    for (rho in list(1, -1, -0.01, 1.2, NA_real_, "0.01", c(0.01, 0.02))) {
        cfg <- base
        cfg$pathway$pooled_ranking$camerapr$inter_gene_cor <- rho
        expect_error(validate_proteomics_config(cfg), "inter_gene_cor")
    }
    cfg <- base
    cfg$pathway$pooled_ranking$enabled <- "yes"
    expect_error(validate_proteomics_config(cfg), "pooled_ranking\\$enabled")
    cfg <- base
    cfg$pathway$pooled_ranking$camerapr$use_ranks <- NA
    expect_error(validate_proteomics_config(cfg), "use_ranks")
})

test_that("the legacy gsea_ranking options are unchanged", {
    for (r in c("stat", "lfc", "abs_lfc")) {
        cfg <- create_mock_proteomics_config()
        cfg$pathway$gsea_ranking <- r
        expect_true(validate_proteomics_config(cfg))
    }
    cfg <- create_mock_proteomics_config()
    cfg$pathway$gsea_ranking <- "z_pooled"
    expect_error(validate_proteomics_config(cfg))
})

test_that("the proteomics template ships pooled_ranking disabled with valid defaults", {
    f <- file.path(root_dir, "config", "templates", "proteins_config.yaml")
    skip_if_not(file.exists(f))
    pw <- yaml::read_yaml(f)$modes$proteomics$pathway
    expect_identical(pw$gsea_ranking, "stat")
    expect_false(pw$pooled_ranking$enabled)
    expect_equal(pw$pooled_ranking$camerapr$inter_gene_cor, 0.01)
    expect_false(pw$pooled_ranking$camerapr$use_ranks)
})

test_that("validate_proteomics_config errors on invalid scale_in", {
    cfg <- create_mock_proteomics_config()
    cfg$scale_in <- "log10"
    expect_error(validate_proteomics_config(cfg))
})

# --- filtering$min_count (#236) ---
# pass_filter() keeps a group when a feature has at least min_count values in
# it, so 0 passed every feature, including ones never measured.

with_min_count <- function(min_count) {
    cfg <- create_mock_proteomics_config()
    cfg$filtering <- list(min_count = min_count, min_groups = 1)
    cfg
}

test_that("validate_proteomics_config accepts whole-number min_count >= 1", {
    expect_true(validate_proteomics_config(with_min_count(3)))
    expect_true(validate_proteomics_config(with_min_count(1)))
    expect_true(validate_proteomics_config(with_min_count(list(default = 3))))
    expect_true(validate_proteomics_config(with_min_count(list(default = 3, Treated = 2))))
    expect_true(validate_proteomics_config(with_min_count(list(Control = 3, Treated = 2))))
})

test_that("validate_proteomics_config leaves an absent min_count to the default", {
    cfg <- create_mock_proteomics_config()
    cfg$filtering <- list(min_groups = 1)
    expect_true(validate_proteomics_config(cfg))
})

test_that("validate_proteomics_config refuses min_count 0, naming the exact key", {
    expect_error(validate_proteomics_config(with_min_count(0)),
                 "'filtering$min_count' must be a whole number of at least 1", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(list(default = 0))),
                 "'filtering$min_count$default' must be a whole number of at least 1", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(list(default = 3, Treated = 0))),
                 "'filtering$min_count$Treated' must be a whole number of at least 1", fixed = TRUE)
    # The message points at the least-filtering setting that remains valid.
    expect_error(validate_proteomics_config(with_min_count(0)),
                 "min_count: 1 with min_groups: 1", fixed = TRUE)
})

test_that("validate_proteomics_config refuses a fractional, negative, infinite or non-numeric min_count", {
    expect_error(validate_proteomics_config(with_min_count(1.5)),
                 "'filtering$min_count' must be a whole number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(-1)),
                 "'filtering$min_count' must be a whole number", fixed = TRUE)
    # YAML `.inf` arrives as Inf; no finite count reaches it, so every feature
    # would be filtered out.
    expect_error(validate_proteomics_config(with_min_count(Inf)),
                 "'filtering$min_count' must be a whole number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(list(default = 3, Treated = Inf))),
                 "'filtering$min_count$Treated' must be a whole number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(list(default = 3, Treated = 2.5))),
                 "'filtering$min_count$Treated' must be a whole number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count("3")),
                 "'filtering$min_count' must be a number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(list(default = NA))),
                 "'filtering$min_count$default' must be a number", fixed = TRUE)
    expect_error(validate_proteomics_config(with_min_count(c(3, 2))),
                 "'filtering$min_count' must be a number", fixed = TRUE)
})

# --- de pass-1 p-value keys (#258) ---
# use_adj_for_pass1 is canonical; use_fdr_for_pass1 is a deprecated alias.

with_pass1 <- function(...) {
    cfg <- create_mock_proteomics_config()
    cfg$de <- c(cfg$de, list(...))
    cfg
}

test_that("validate_proteomics_config accepts the canonical pass-1 key silently", {
    expect_no_warning(validate_proteomics_config(with_pass1(use_adj_for_pass1 = TRUE)),
                      message = "use_fdr_for_pass1")
    expect_true(validate_proteomics_config(with_pass1(use_adj_for_pass1 = FALSE)))
})

test_that("validate_proteomics_config warns once for the deprecated alias alone", {
    expect_warning(res <- validate_proteomics_config(with_pass1(use_fdr_for_pass1 = TRUE)),
                   "de$use_fdr_for_pass1 is deprecated", fixed = TRUE)
    expect_true(res)
})

test_that("validate_proteomics_config accepts both keys when they agree, and stops when they conflict", {
    expect_no_warning(
        validate_proteomics_config(with_pass1(use_adj_for_pass1 = TRUE, use_fdr_for_pass1 = TRUE)),
        message = "use_fdr_for_pass1")
    expect_error(
        validate_proteomics_config(with_pass1(use_adj_for_pass1 = TRUE, use_fdr_for_pass1 = FALSE)),
        "disagree", fixed = TRUE)
})

test_that("validate_proteomics_config refuses the other modes' spellings, naming the canonical key", {
    expect_error(validate_proteomics_config(with_pass1(use_adj = TRUE)),
                 "de$use_adj is not a proteomics setting", fixed = TRUE)
    expect_error(validate_proteomics_config(with_pass1(use_adjusted_pval = TRUE)),
                 "de$use_adjusted_pval is not a proteomics setting", fixed = TRUE)
    expect_error(validate_proteomics_config(with_pass1(use_adj = TRUE)),
                 "de$use_adj_for_pass1", fixed = TRUE)
})

test_that("validate_proteomics_config refuses de keys the pipeline does not read", {
    expect_error(validate_proteomics_config(with_pass1(covariatez = "x")),
                 "modes$proteomics$de has unknown key(s): covariatez", fixed = TRUE)
    # Every unknown key is named, not just the first.
    expect_error(validate_proteomics_config(with_pass1(foo = 1, bar = 2)),
                 "unknown key(s): foo, bar", fixed = TRUE)
    # The message says what the key would have done to the run, and what to do.
    expect_error(validate_proteomics_config(with_pass1(covariatez = "x")),
                 "would not be fitted as configured", fixed = TRUE)
    # The other modes' pass-1 spellings keep their own, more specific message.
    expect_error(validate_proteomics_config(with_pass1(use_adj = TRUE)),
                 "is not a proteomics setting", fixed = TRUE)
})

test_that("validate_proteomics_config refuses a de block that is not a map", {
    # A YAML list where a map was meant: no key can be read from it, so every
    # setting would silently fall back to its default.
    cfg <- create_mock_proteomics_config()
    cfg$de <- list("limma", 0.05)
    expect_error(validate_proteomics_config(cfg),
                 "modes$proteomics$de must be a map of settings", fixed = TRUE)
})

test_that("every de key in the proteomics template is a known key", {
    tpl <- yaml::read_yaml(testthat::test_path(
        "..", "..", "config", "templates", "proteins_config.yaml"))
    keys <- names(tpl$modes$proteomics$de)
    expect_true(length(keys) > 0)
    expect_identical(setdiff(keys, PROTEOMICS_DE_KEYS), character(0))
})

test_that("validate_proteomics_config refuses a non-boolean pass-1 value", {
    expect_error(validate_proteomics_config(with_pass1(use_adj_for_pass1 = "yes")),
                 "'de$use_adj_for_pass1' must be TRUE/FALSE", fixed = TRUE)
    expect_error(validate_proteomics_config(with_pass1(use_fdr_for_pass1 = 1)),
                 "'de$use_fdr_for_pass1' must be TRUE/FALSE", fixed = TRUE)
    expect_error(validate_proteomics_config(with_pass1(use_adj_for_pass1 = NA)),
                 "'de$use_adj_for_pass1' must be TRUE/FALSE", fixed = TRUE)
})

# --- RNA-seq Config ---

create_mock_rna_config <- function() {
    list(
        id_columns = list(
            gene_id = "gene_id"
        ),
        files = list(
            counts = "counts.csv",
            metadata = "metadata.csv"
        ),
        normalization = list(
            method = "TMMlogCPM"
        ),
        filtering = list(
            group_col = "Condition",
            threshold = 10
        ),
        de = list(
            padj_cutoff = 0.05,
            linear_fc_cutoff = 1.5
        )
    )
}

test_that("validate_rna_config passes with valid config", {
    cfg <- create_mock_rna_config()
    expect_true(validate_rna_config(cfg))
})

test_that("validate_rna_config errors on missing counts file", {
    cfg <- create_mock_rna_config()
    cfg$files$counts <- NULL
    expect_error(validate_rna_config(cfg))
})

test_that("validate_rna_config errors on invalid normalization method", {
    cfg <- create_mock_rna_config()
    cfg$normalization$method <- "invalid_norm"
    expect_error(validate_rna_config(cfg))
})

test_that("validate_rna_config accepts a positive qc$cpm_pseudocount only", {
    cfg <- create_mock_rna_config()
    for (ok in c(1, 0.5, 4)) {
        cfg$qc <- list(cpm_pseudocount = ok)
        expect_true(validate_rna_config(cfg))
    }
    cfg$qc <- list(cpm_pseudocount = NULL)
    expect_true(validate_rna_config(cfg))
    for (bad in list(0, -1, Inf, "1", c(1, 2))) {
        cfg$qc <- list(cpm_pseudocount = bad)
        expect_error(validate_rna_config(cfg), "cpm_pseudocount")
    }
    # It is a QC-only offset, so it may sit alongside normalization$prior.count.
    cfg$qc <- list(cpm_pseudocount = 1)
    cfg$normalization$prior.count <- 1
    expect_true(validate_rna_config(cfg))
})

# --- Enrichment block validation (the `enrichment` section) ---

test_that("validate_rna_config accepts a valid enrichment block", {
    cfg <- create_mock_rna_config()
    cfg$enrichment <- list(
        enabled        = TRUE,
        annotation_dir = "data/Func_annot_data_expanded",
        databases      = c("GO_BP", "GO_MF", "GO_CC"),
        workers        = 4,
        pvalue_cutoff  = 0.05,
        padj_method    = "fdr",
        plots          = list(dotplot = TRUE, shared_genes = FALSE),
        gsea           = list(per_pathway_artifacts = TRUE)
    )
    expect_true(validate_rna_config(cfg))
})

test_that("validate_rna_config rejects an out-of-range enrichment pvalue_cutoff", {
    cfg <- create_mock_rna_config()
    cfg$enrichment <- list(pvalue_cutoff = 2)
    expect_error(validate_rna_config(cfg))
})

test_that("validate_rna_config rejects an unknown enrichment database", {
    cfg <- create_mock_rna_config()
    cfg$enrichment <- list(databases = c("GO_BP", "NOT_A_DB"))
    expect_error(validate_rna_config(cfg))
})

test_that("validate_rna_config rejects a non-boolean enrichment plot toggle", {
    cfg <- create_mock_rna_config()
    cfg$enrichment <- list(plots = list(dotplot = "yes"))
    expect_error(validate_rna_config(cfg))
})

# --- Multi-omics config ---

create_mock_multiomics_config <- function() {
    list(
        integration = list(
            methods = c("DIABLO", "SNF"),
            diablo = list(ncomp = 2),
            snf = list(K = 3, alpha = 0.5, T = 20, n_clusters = 2)
        ),
        feature_selection = list(method = "variance", top_n = 500),
        condition_column = "Group"
    )
}

test_that("validate_multiomics_config returns the config section, not TRUE", {
    # validate_config() assigns the return value back onto
    # config$modes$multiomics; returning TRUE wiped the whole section.
    cfg <- create_mock_multiomics_config()
    res <- validate_multiomics_config(cfg)
    expect_type(res, "list")
    expect_equal(res$condition_column, "Group")
    expect_equal(res$integration$methods, c("DIABLO", "SNF"))
})

test_that("validate_config keeps config$modes$multiomics a list", {
    config <- list(
        paths  = list(raw = "data", out = "outputs"),
        params = list(seed = 1),
        modes  = list(multiomics = create_mock_multiomics_config())
    )
    validated <- validate_config(config)
    expect_type(validated$modes$multiomics, "list")
    expect_equal(
        validated$modes$multiomics$feature_selection$top_n, 500
    )
})

test_that("resolve_multiomics_condition_column prefers modes, then design, then the default", {
    both <- list(modes = list(multiomics = list(condition_column = "group")),
                 design = list(condition_column = "treatment"))
    expect_identical(resolve_multiomics_condition_column(both), "group")
    expect_identical(
        resolve_multiomics_condition_column(list(design = list(condition_column = "treatment"))),
        "treatment")
    expect_identical(resolve_multiomics_condition_column(list()), "condition")
})

# --- Project name / analysis round (#463) ---

config_with_project <- function(project) {
    list(
        paths   = list(raw = "data", out = "outputs"),
        params  = list(seed = 1),
        modes   = list(),
        project = project
    )
}

test_that("validate_config accepts valid project names and rounds", {
    valid <- list(
        list(name = "My_Project", analysis_round = "A07"),
        list(name = "My Project-X.v2", analysis_round = "R 1"),
        list(name = "Proj", analysis_round = 2L),   # YAML `analysis_round: 2`
        list(name = "Proj", analysis_round = 1.5),
        list(name = "Proj"),                         # round falls back to "Analysis"
        list(dir = "/proj")                          # both fall back to the defaults
    )
    for (p in valid) {
        expect_error(validate_config(config_with_project(p)), NA,
                     info = paste(names(p), unlist(p), collapse = "; "))
    }
    expect_error(validate_config(config_with_project(NULL)), NA)
})

test_that("the default project name and round still pass", {
    expect_error(validate_config(config_with_project(
        list(name = "Project", analysis_round = "Analysis"))), NA)
})

test_that("validate_config rejects path separators in project.name and analysis_round", {
    for (field in c("name", "analysis_round")) {
        for (ch in c("/", "\\")) {
            p <- list(name = "Proj", analysis_round = "A01")
            p[[field]] <- paste0("a", ch, "b")
            expect_error(validate_config(config_with_project(p)),
                         paste0("config$project$", field, " contains '", ch, "'"),
                         fixed = TRUE)
        }
    }
})

test_that("validate_config rejects characters invalid in Windows folder names", {
    for (field in c("name", "analysis_round")) {
        for (ch in c(":", "*", "?", "\"", "<", ">", "|")) {
            p <- list(name = "Proj", analysis_round = "A01")
            p[[field]] <- paste0("a", ch, "b")
            expect_error(validate_config(config_with_project(p)),
                         paste0("config$project$", field, " contains '", ch, "'"),
                         fixed = TRUE, info = ch)
        }
    }
    expect_error(validate_config(config_with_project(list(name = "a\tb"))),
                 "config$project$name contains a control character (\\t)", fixed = TRUE)
})

test_that("validate_config rejects blank project.name and analysis_round", {
    for (field in c("name", "analysis_round")) {
        for (v in c("", "   ")) {
            p <- list(name = "Proj", analysis_round = "A01")
            p[[field]] <- v
            expect_error(validate_config(config_with_project(p)),
                         paste0("config$project$", field, " is empty"),
                         fixed = TRUE, info = paste0("'", v, "'"))
        }
    }
})

test_that("validate_config rejects an analysis_round ending in '.' or a space", {
    for (round in c("A01.", "A01 ")) {
        expect_error(validate_config(config_with_project(
            list(name = "Proj", analysis_round = round))),
            "Windows does not allow a folder name to end with", fixed = TRUE,
            info = round)
    }
    # Inside the folder name a trailing '.' or space is harmless.
    expect_error(validate_config(config_with_project(
        list(name = "Proj.", analysis_round = "A01"))), NA)
    expect_error(validate_config(config_with_project(
        list(name = "Proj", analysis_round = "v1.2"))), NA)
})

test_that("an unedited <PROJECT_NAME> template placeholder is rejected", {
    expect_error(validate_config(config_with_project(list(name = "<PROJECT_NAME>"))),
                 "config$project$name contains '<', '>'", fixed = TRUE)
})

test_that("validate_config rejects a project.name or analysis_round that is not one value", {
    expect_error(validate_config(config_with_project(list(name = c("a", "b")))),
                 "config$project$name must be a single string or number", fixed = TRUE)
    expect_error(validate_config(config_with_project(list(analysis_round = TRUE))),
                 "config$project$analysis_round must be a single string or number",
                 fixed = TRUE)
    expect_error(validate_config(config_with_project(list(name = NA_character_))),
                 "config$project$name must be a single string or number", fixed = TRUE)
})
