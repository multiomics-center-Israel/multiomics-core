# The facts the bundle-mode integration report is given: 08b_bundle_report.R and
# 08c_engine_records.R. Rendering is in test-multiomics-bundle-report-render.R.
# DIABLO and SNF run for real on synthetic bundles; MOFA2 is a stub
# (helper-multiomics-bundles.R). All data are synthetic.

skip_if_not_installed("MultiAssayExperiment")
skip_if_not_installed("withr")

value_of <- function(tab, engine, setting, col = "Used") {
    tab[[col]][tab$Engine == engine & tab$Setting == setting]
}


# --- samples and inputs --------------------------------------------------------------

test_that("availability and overlap follow the sample links, for 2, 3 and 4 layers", {
    for (n in 2:4) {
        x <- report_inputs(n)
        s <- bundle_sample_facts(x$linked, x$mae, x$cfg)
        expect_length(s$layers, n)
        expect_identical(s$n_union, 10L)
        expect_identical(s$n_complete, 10L - (n - 1L))
        expect_identical(unname(s$conditions), c(5L, 5L))
        o <- s$overlap
        expect_identical(o$Total, c(10L, 10L - (n - 1L), 0L, rep(1L, n - 1L)))
        # The complete cases are the engines' own rule, counted independently.
        al <- S4Vectors::metadata(align_mae_samples(x$mae, "complete"))$alignment
        expect_identical(s$n_complete, al$n_used)
        expect_identical(s$availability$Proteomics[s$availability$`Sample ID` == "S01"], "\u2014")
        expect_identical(s$availability$Transcriptomics, rep("\u2713", 10))
    }
    # S01 (missing in proteomics) is a control; S06 and S10 are treated.
    expect_identical(o$Ctl, c(5L, 4L, 0L, 1L, 0L, 0L))
    expect_identical(o$Trt_x, c(5L, 3L, 0L, 0L, 1L, 1L))
})

test_that("a missing condition is shown as not recorded, not as a group", {
    x <- report_inputs(2)
    MultiAssayExperiment::colData(x$mae)$condition[1] <- NA
    s <- bundle_sample_facts(x$linked, x$mae, x$cfg)
    expect_identical(s$conditions[["Not recorded"]], 1L)
    d <- bundle_design_table(x$loaded, x$linked, s, x$cfg)
    expect_match(d$Value[d$Parameter == "Study design"], "^2 group")
})

test_that("preprocessing and design come from the records, and gaps are named", {
    b <- function(info = NULL, cfg = list(), de = list(), key = "rna") {
        list(pre = list(info = info), de = de,
             config = list(modes = stats::setNames(list(cfg), key)))
    }
    # VST was configured but fell back: the method that ran is reported.
    expect_identical(bundle_preprocessing_label(
        b(list(expr_work_method = "TMMlogCPM"), list(normalization = list(method = "VST"))), "rnaseq"),
        "Normalization: TMMlogCPM")
    # Configured only: never reported as what ran.
    expect_identical(bundle_preprocessing_label(
        b(NULL, list(normalization = list(method = "VST"))), "rnaseq"), "Not recorded")
    # PQN always applies log2, whatever transform the config names.
    expect_match(bundle_preprocessing_label(
        b(list(normalization = list(sample_norm = "pqn", transform = "none", scaling = "none")),
          key = "metabolomics"), "metabolomics"), "pqn; transform: log2; scaling: none")
    expect_match(bundle_preprocessing_label(
        b(list(normalization = list(sample_norm = "median", transform = "log10", scaling = "none")),
          key = "metabolomics"), "metabolomics"), "transform: log10")
    expect_match(bundle_preprocessing_label(
        b(NULL, list(normalization = list(method = "median")), key = "proteomics"), "proteomics"),
        "Configured normalization: median; configured upstream imputation: perseus_like \\(pipeline default\\)")

    expect_identical(bundle_de_design_label(b(), "rnaseq"), "Not recorded")
    expect_match(bundle_de_design_label(
        b(de = list(design = data.frame(engine = "deseq2", formula = "~batch + group"))), "rnaseq"),
        "deseq2, design ~batch \\+ group")
    paired <- b(de = list(method = "t_test", paired = TRUE, pairing = list(column = "subject")),
                key = "metabolomics")
    expect_match(bundle_de_design_label(paired, "metabolomics"), "paired t-test, paired by 'subject'")
    expect_match(bundle_de_design_label(b(de = list(method = "limma"), key = "lipidomics"),
                                        "lipidomics"), "unpaired$")
    expect_match(bundle_de_design_label(b(de = list(method = "precomputed"), key = "proteomics"),
                                        "proteomics"), "not recorded")
    # Blocking can be dropped by the fit, so it is reported as requested only.
    expect_match(bundle_de_design_label(
        b(cfg = list(de = list(block_col = "donor")), de = list(method = "limma"),
          key = "proteomics"), "proteomics"), "'donor' requested \\(use not recorded\\)")
})

test_that("input checks never claim biological identity and name declared organisms", {
    x <- report_inputs(4)
    ch <- bundle_check_table(x$loaded, x$linked, x$contrasts, x$cfg)
    expect_identical(ch$Result[grepl("identity", ch$Check)], "Not checked")
    expect_match(ch$Basis[ch$Check == "Organism"], "Not recorded by: lipidomics")
    expect_identical(ch$Result[ch$Check == "Sample links"], "One-to-one")
})


# --- engine records ------------------------------------------------------------------

test_that("the settings' defaults are the engines' own", {
    code <- c(MOFA2 = "run_mofa2_integration", DIABLO = "run_diablo_integration",
              SNF = "run_snf_integration")
    for (s in .ENGINE_SETTINGS) {
        body <- gsub("\\s+", " ", paste(deparse(get(code[[s[[1]]]])), collapse = " "))
        expect_true(grepl(paste0("$", s[[3]], " %||% ", deparse(s[[5]])), body, fixed = TRUE),
                    info = paste(s[[1]], s[[3]]))
    }
})

test_that("requested and used settings are kept apart", {
    need_engines()
    x <- report_inputs(2, integration = list(mofa2 = list(num_factors = 7, seed = 3),
                                             snf = list(K = 50, n_clusters = 3)))
    f <- facts_of(x, run_engines(x))
    st <- f$settings
    expect_identical(value_of(st, "MOFA2", "Number of factors", "Requested"), "7")
    expect_match(value_of(st, "MOFA2", "Number of factors"), "^3 \\(counted")
    expect_identical(value_of(st, "MOFA2", "Seed"), "3")
    expect_identical(value_of(st, "SNF", "Seed"), "1")
    # K was lowered by the engine, which does not save it.
    expect_identical(value_of(st, "SNF", "Number of neighbors (K)", "Requested"), "50")
    expect_identical(value_of(st, "SNF", "Number of neighbors (K)"), "Not recorded")
    expect_match(value_of(st, "SNF", "Number of clusters"), "^3 \\(counted")
    expect_identical(value_of(st, "DIABLO", "Number of components", "Source"), "pipeline default")
    expect_match(value_of(st, "DIABLO", "Number of components"), "^2 \\(counted")
})

test_that("feature counts are the engines' own, per layer", {
    need_engines()
    x <- report_inputs(4)
    run <- run_engines(x)
    f <- facts_of(x, run)
    expect_identical(f$records$status, rep("ok", 3))
    expect_identical(f$features$`Input features`, rep(8L, 4))
    expect_identical(f$features$`Biological samples`, c(10L, 9L, 9L, 9L))
    # Every selected feature enters DIABLO, so its own table lists as many.
    for (i in 1:4) {
        top <- utils::read.csv(file.path(run, "integration", "diablo", paste0(
            "diablo_top_features_", c("transcriptomics", "proteomics", "metabolomics",
                                      "lipidomics")[i], ".csv")))
        expect_identical(f$features$`DIABLO selected`[i],
                         as.character(length(unique(top$feature))))
    }
    # lipid_parts() has a missing value in one lipid of its first sample, which
    # is not a complete case here, so nothing is dropped for it.
    fl <- f$filtering[f$filtering$assay == "lipidomics", ]
    expect_identical(fl$n_missing[fl$engine != "MOFA2"], c(0L, 0L))
    expect_true(all(is.na(fl$n_missing[fl$engine == "MOFA2"])))
})

test_that("engine_feature_counts() reads both record forms and guesses nothing", {
    r <- data.frame(engine = c("MOFA2", "SNF", "DIABLO"), views = c(
        "a:5 selected of 7 usable/9 features,6 observed,2 missing samples; b:NA selected of 0 usable/4 features,0 observed,8 missing samples,dropped",
        "a:3 selected,2 with missing values dropped,1 constant dropped,9 features in", "other text"))
    n <- engine_feature_counts(r)
    expect_identical(n$engine, c("MOFA2", "MOFA2", "SNF"))
    expect_identical(n$n_selected, c(5L, NA, 3L))
    expect_identical(n$n_usable, c(7L, 0L, 6L))
    expect_identical(nrow(engine_feature_counts(data.frame(engine = "SNF", views = NA))), 0L)
})

test_that("an engine without a status record is not recorded, never completed", {
    d <- withr::local_tempdir()
    r <- read_engine_records(d)
    expect_identical(r$engine, c("MOFA2", "DIABLO", "SNF"))
    expect_identical(unique(r$status), "not recorded")
    dir.create(file.path(d, "snf"))
    writeLines("x", file.path(d, "snf", "snf_silhouette.png"))
    expect_identical(engines_ok(read_engine_records(d)), character(0))
    out <- engine_output_table(r, d)
    expect_false(any(grepl("silhouette", out$files$File)))
    expect_identical(out$ignored, c(SNF = 1L))
})

test_that("a missing artifact of a completed engine is named; an absent plot is not an error", {
    need_engines()
    x <- report_inputs(2)
    run <- run_engines(x)
    file.remove(file.path(run, "integration", "snf",
                          c("snf_silhouette_scores.csv", "snf_silhouette.png", "snf_clusters.csv")))
    f <- facts_of(x, run)
    at <- function(name) f$outputs$files$Availability[basename(f$outputs$files$File) == name]
    expect_identical(at("snf_silhouette_scores.csv"), "Missing")
    expect_identical(at("snf_silhouette.png"), "Not written in this run")
    expect_identical(at("snf_fused_network.csv"), "Written")
    expect_identical(at("diablo_scores_proteomics.csv"), "Written")
    expect_identical(value_of(f$settings, "SNF", "Number of clusters"), "Not recorded")
})
