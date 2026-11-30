# tests/testthat/test-metab-wizard-config.R
#
# Both config wizards (the terminal wizard in run.R and the browser wizard in
# wizard.html) must write a metabolomics config the pipeline accepts: settings
# under `preprocessing:`, `chosen_norm` in the pipeline's method names, and no
# `normalization:` block, which validate_metabolomics_config() rejects.
#
# The YAML checked here is produced by the wizards' own generating code:
# metab_preprocessing_yaml() is evaluated out of run.R, and
# metabPreprocessingYaml() out of wizard.html (the latter needs the V8 package
# and is skipped without it).
#
# All data are synthetic.

wizard_repo_root <- normalizePath(if (dir.exists("R")) "." else "../..", mustWork = FALSE)

# Every method the wizards offer, by the name they write to chosen_norm.
wizard_norms     <- c("pqn", "median", "tss", "eigenms", "eigenms_forced", "bio_factor", "none")
# Methods whose pipeline branch always applies log2.
log2_only_norms  <- c("tss", "pqn", "eigenms", "eigenms_forced", "bio_factor")
wizard_transforms <- c("log2", "log10", "glog10", "none")

# Evaluate named top-level definitions out of run.R. run.R cannot be sourced:
# it ends by calling main().
run_r_definitions <- function(names) {
  env <- new.env(parent = globalenv())
  exprs <- parse(file.path(wizard_repo_root, "run.R"), keep.source = FALSE, encoding = "UTF-8")
  for (e in exprs) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && is.name(e[[2]]) &&
        as.character(e[[2]]) %in% names) {
      eval(e, env)
    }
  }
  env
}

# A whole config around a wizard-written preprocessing block, parsed the way a
# config file reaches the pipeline.
config_with_preprocessing <- function(preprocessing_yaml) {
  yaml::yaml.load(paste(
    "paths:",
    "  raw: \"data/x\"",
    "  out: \"outputs/x\"",
    "params:",
    "  seed: 1",
    "modes:",
    "  metabolomics:",
    preprocessing_yaml,
    "    input:",
    "      format: \"processed_wide\"",
    "    files:",
    "      data: \"x.csv\"",
    "      metadata: \"m.csv\"",
    "    effects:",
    "      samples: \"sample_id\"",
    sep = "\n"
  ))
}

# One stage per normalization target, each with a different constant matrix, so
# the matrix mod_met_corrected() returns identifies the branch it took.
wizard_stages <- function() {
  ids <- c("S1", "S2", "S3", "S4")
  stage <- function(value) {
    list(mat = matrix(value, nrow = 3, ncol = 4,
                      dimnames = list(c("f1", "f2", "f3"), ids)),
         meta = data.frame(sample_id = ids, stringsAsFactors = FALSE),
         row_data = data.frame(feature_id = c("f1", "f2", "f3")))
  }
  stats::setNames(lapply(seq_along(wizard_norms), stage), wizard_norms)
}

expect_selection_applied <- function(cfg, method) {
  st  <- wizard_stages()
  out <- suppressMessages(mod_met_corrected(
    norm_tss = st$tss, norm_median = st$median, norm_pqn = st$pqn,
    logged = st$none, meta = st$none$meta, out_dir = tempdir(), config = cfg,
    norm_eigenms = st$eigenms, norm_eigenms_forced = st$eigenms_forced,
    norm_bio_factor = st$bio_factor
  ))
  expect_identical(out$info$chosen_norm, method, info = method)
  expect_identical(out$mat, st[[method]]$mat, info = method)
}

test_that("run.R wizard configs validate and select the chosen normalization", {
  run_r <- run_r_definitions("metab_preprocessing_yaml")
  expect_true(is.function(run_r$metab_preprocessing_yaml))

  for (method in wizard_norms) {
    transforms <- if (method %in% log2_only_norms) "log2" else wizard_transforms
    for (transform in transforms) {
      label <- paste(method, transform)
      bio   <- if (method == "bio_factor") "mg_protein" else NULL
      cfg <- config_with_preprocessing(run_r$metab_preprocessing_yaml(
        method, transform, "none", bio_factor_col = bio))
      pre <- cfg$modes$metabolomics$preprocessing

      expect_null(cfg$modes$metabolomics$normalization, info = label)
      expect_error(validate_config(cfg), NA, info = label)
      expect_identical(pre$chosen_norm, method, info = label)
      expect_identical(pre$transform, transform, info = label)
      expect_identical(pre$scaling, "none", info = label)
      expect_identical(pre$biological_factor_col, bio, info = label)
    }
    expect_selection_applied(cfg, method)
  }
})

test_that("run.R wizard keeps scaling, QC-only mode and multi-level thresholds", {
  run_r <- run_r_definitions("metab_preprocessing_yaml")

  for (scaling in c("none", "auto", "pareto", "range")) {
    cfg <- config_with_preprocessing(run_r$metab_preprocessing_yaml("median", "log2", scaling))
    expect_error(validate_config(cfg), NA, info = scaling)
    expect_identical(cfg$modes$metabolomics$preprocessing$scaling, scaling)
  }

  # QC-review mode is chosen_norm: null.
  qc <- config_with_preprocessing(run_r$metab_preprocessing_yaml(
    "pqn", "log2", "none", qc_only = TRUE, is_multi_level = TRUE))
  pre <- qc$modes$metabolomics$preprocessing
  expect_error(validate_config(qc), NA)
  expect_null(pre$chosen_norm)

  # A QC review must not carry the biological-factor column: the pipeline would
  # try that normalization although the review never uses it.
  qc_bio <- config_with_preprocessing(run_r$metab_preprocessing_yaml(
    "bio_factor", "log2", "none", qc_only = TRUE, bio_factor_col = "mg_protein"))
  expect_error(validate_config(qc_bio), NA)
  expect_null(qc_bio$modes$metabolomics$preprocessing$biological_factor_col)
  expect_identical(pre$feat_missing_threshold, 0.80)
  expect_identical(pre$sample_missing_threshold, 0.99)
})

test_that("neither wizard still writes the rejected legacy keys", {
  run_r <- run_r_definitions("wizard_metabolomics")
  body  <- paste(deparse(run_r$wizard_metabolomics), collapse = "\n")
  html  <- readLines(file.path(wizard_repo_root, "wizard.html"), warn = FALSE, encoding = "UTF-8")
  from  <- grep("^function generateMetaboYaml", html)
  to    <- grep("^function generateLipidYaml", html)
  expect_length(from, 1L)
  expect_length(to, 1L)
  js <- paste(html[from:to], collapse = "\n")

  for (legacy in c("input_already_normalized", "is_ref_col", "na_policy")) {
    expect_false(grepl(legacy, body, fixed = TRUE), info = paste("run.R", legacy))
    expect_false(grepl(legacy, js, fixed = TRUE), info = paste("wizard.html", legacy))
  }
})

test_that("both wizards offer the same methods and the same log2-only set", {
  run_r <- run_r_definitions("metab_log2_only_norms")
  html  <- paste(readLines(file.path(wizard_repo_root, "wizard.html"), warn = FALSE,
                           encoding = "UTF-8"), collapse = "\n")

  select  <- regmatches(html, regexpr("(?s)<select id=\"metab_sample_norm\".*?</select>", html, perl = TRUE))
  expect_length(select, 1L)
  offered <- regmatches(select, gregexpr("(?<=value=\")[^\"]+", select, perl = TRUE))[[1]]
  expect_setequal(offered, wizard_norms)

  js_line <- regmatches(html, regexpr("var METAB_LOG2_ONLY_NORMS = \\[[^]]*\\]", html))
  expect_length(js_line, 1L)
  js_set  <- regmatches(js_line, gregexpr("(?<=')[a-z0-9_]+(?=')", js_line, perl = TRUE))[[1]]
  expect_setequal(js_set, log2_only_norms)
  expect_setequal(run_r$metab_log2_only_norms, log2_only_norms)
})

test_that("wizard.html configs validate and select the chosen normalization", {
  skip_if_not_installed("V8")
  html <- readLines(file.path(wizard_repo_root, "wizard.html"), warn = FALSE, encoding = "UTF-8")
  from <- grep("^function metabPreprocessingYaml", html)
  expect_length(from, 1L)
  to   <- from + which(html[-seq_len(from)] == "}")[1]
  ctx  <- V8::v8()
  ctx$eval(paste(c(grep("^function yamlStr", html, value = TRUE),
                   grep("^var METAB_LOG2_ONLY_NORMS", html, value = TRUE),
                   html[from:to]), collapse = "\n"))

  for (method in wizard_norms) {
    for (transform in wizard_transforms) {
      label <- paste(method, transform)
      cfg <- config_with_preprocessing(ctx$call(
        "metabPreprocessingYaml", method, transform, "none", "mg_protein", FALSE))
      pre <- cfg$modes$metabolomics$preprocessing

      expect_null(cfg$modes$metabolomics$normalization, info = label)
      expect_error(validate_config(cfg), NA, info = label)
      expect_identical(pre$chosen_norm, method, info = label)
      # The form locks these methods to log2; the generator must agree with it.
      expect_identical(pre$transform,
                       if (method %in% log2_only_norms) "log2" else transform,
                       info = label)
      expect_identical(pre$biological_factor_col,
                       if (method == "bio_factor") "mg_protein" else NULL,
                       info = label)
    }
    expect_selection_applied(cfg, method)
  }

  # QC-only: chosen_norm is null and the biological-factor column is not written.
  qc <- config_with_preprocessing(ctx$call(
    "metabPreprocessingYaml", "bio_factor", "log2", "none", "mg_protein", TRUE))
  expect_error(validate_config(qc), NA)
  expect_null(qc$modes$metabolomics$preprocessing$chosen_norm)
  expect_null(qc$modes$metabolomics$preprocessing$biological_factor_col)
})


# ---- mummichog: the terminal wizard sets up the R engine -----------------------
#
# wizard_mummichog_yaml() is evaluated out of run.R with its prompts stubbed:
# each stub hands out the next scripted answer. The written block is parsed
# the way a config file reaches the pipeline.

# Run the wizard's mummichog questions on scripted answers. `choices` answers
# ask_choice() in order, `answers` answers ask(); a model path is "valid" when
# the file exists, as in run.R's own validate_file().
run_mummichog_wizard <- function(choices, answers = character(0),
                                 data_cols = character(0)) {
  run_r <- run_r_definitions("wizard_mummichog_yaml")
  env <- environment(run_r$wizard_mummichog_yaml)
  state <- new.env()
  state$choices <- choices
  state$answers <- answers
  env$ask_choice <- function(prompt, choices, default = 1) {
    out <- state$choices[[1]]
    state$choices <- state$choices[-1]
    out
  }
  env$ask <- function(prompt, default = NULL) {
    if (length(state$answers) == 0L) stop("the wizard asked more than scripted: ", prompt)
    out <- state$answers[[1]]
    state$answers <- state$answers[-1]
    if (!nzchar(out) && !is.null(default)) default else out
  }
  env$validate_file <- function(path, label) {
    if (file.exists(path)) normalizePath(path, winslash = "/") else NULL
  }
  out <- NULL
  utils::capture.output(out <- run_r$wizard_mummichog_yaml(data_cols))
  list(yaml = out, unused_answers = state$answers, unused_choices = state$choices)
}

# The mummichog block parsed inside a config, as the pipeline reads it.
mummichog_block <- function(yaml_text) {
  cfg <- yaml::yaml.load(paste0(
    "modes:\n  metabolomics:\n    enrichment:\n      run_enrichment: false",
    yaml_text))
  cfg
}

test_that("run.R wizard writes an R-engine mummichog block with a model", {
  model <- withr::local_tempfile(fileext = ".json")
  writeLines("{}", model)
  w <- run_mummichog_wizard(choices = c(1, 1), answers = model)
  cfg <- mummichog_block(w$yaml)
  mm <- cfg$modes$metabolomics$enrichment$mummichog
  expect_true(mm$enabled)
  expect_identical(mm$ionization_mode, "positive")
  expect_identical(mm$model_json, normalizePath(model, winslash = "/"))
  # Nothing of the removed python engine.
  expect_null(mm$engine)
  expect_null(mm$positive_mode)
  expect_false(grepl("pos_default|engine:|human_mfn", w$yaml))
  expect_null(mmc_check_engine(cfg))
})

test_that("run.R wizard asks for the polarity column in mixed mode, and checks it", {
  w <- run_mummichog_wizard(
    choices = c(3, 2),
    answers = c("Polarity", "Reference Ion",
                "https://example.org/m.json", strrep("a", 64)),
    data_cols = c("Name", "m/z", "Reference Ion"))
  mm <- mummichog_block(w$yaml)$modes$metabolomics$enrichment$mummichog
  expect_identical(mm$ionization_mode, "mixed")
  # "Polarity" is not a column of the data file: it was asked again.
  expect_identical(mm$polarity_column, "Reference Ion")
  expect_identical(mm$model_ref$url, "https://example.org/m.json")
  expect_identical(mm$model_ref$sha256, strrep("a", 64))
  expect_length(w$unused_answers, 0L)
})

test_that("run.R wizard never turns mummichog off because a model is missing", {
  model <- withr::local_tempfile(fileext = ".json")
  writeLines("{}", model)
  # A missing file, then a malformed model_ref: each is asked again, and the
  # third answer is a valid model.
  w <- run_mummichog_wizard(
    choices = c(2, 1, 2, 1),
    answers = c(file.path(tempdir(), "no-such-model.json"),
                "ftp://example.org/m.json", strrep("a", 64),
                model))
  mm <- mummichog_block(w$yaml)$modes$metabolomics$enrichment$mummichog
  expect_true(mm$enabled)
  expect_identical(mm$ionization_mode, "negative")
  expect_identical(mm$model_json, normalizePath(model, winslash = "/"))
  expect_length(w$unused_answers, 0L)
  expect_length(w$unused_choices, 0L)
})

test_that("run.R wizard turns mummichog off only when the user chooses that", {
  w <- run_mummichog_wizard(choices = c(1, 3))
  expect_identical(w$yaml, "")
})

test_that("run.R wizard's mummichog values round-trip through YAML, quotes included", {
  # Each value holds characters that break an unescaped double-quoted YAML
  # scalar: a double quote, a backslash, a line break.
  col <- 'Ion "mode" \\ (A)\nB'
  dir <- file.path(withr::local_tempdir(), 'model "dir"')
  dir.create(dir)
  model <- file.path(dir, "m.json")
  writeLines("{}", model)
  w <- run_mummichog_wizard(choices = c(3, 1), answers = c(col, model),
                            data_cols = c("Name", col))
  mm <- mummichog_block(w$yaml)$modes$metabolomics$enrichment$mummichog
  expect_identical(mm$ionization_mode, "mixed")
  expect_identical(mm$polarity_column, col)
  expect_identical(mm$model_json, normalizePath(model, winslash = "/"))

  url <- 'https://example.org/m.json?q="a"&p=b\\c'
  w <- run_mummichog_wizard(choices = c(1, 2), answers = c(url, strrep("a", 64)))
  mm <- mummichog_block(w$yaml)$modes$metabolomics$enrichment$mummichog
  expect_identical(mm$model_ref$url, url)
  expect_identical(mm$model_ref$sha256, strrep("a", 64))
})

test_that("neither wizard writes the removed python engine's settings", {
  run_r <- paste(readLines(file.path(wizard_repo_root, "run.R"), warn = FALSE,
                           encoding = "UTF-8"), collapse = "\n")
  html  <- paste(readLines(file.path(wizard_repo_root, "wizard.html"), warn = FALSE,
                           encoding = "UTF-8"), collapse = "\n")
  for (src in list(run_r = run_r, wizard.html = html)) {
    expect_false(grepl("engine: python", src, fixed = TRUE))
    expect_false(grepl("pos_default", src, fixed = TRUE))
    expect_false(grepl("human_mfn", src, fixed = TRUE))
  }
})
