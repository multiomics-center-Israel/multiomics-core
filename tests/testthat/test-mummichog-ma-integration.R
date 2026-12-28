# tests/testthat/test-mummichog-ma-integration.R
#
# MetaboAnalyst-compatible mummichog, component 5: the engine check (the
# removed python engine is refused), the stage module (05d), the result files
# (06n), the report sections and the DAG wiring. The end-to-end tests run the stage on the shared synthetic fixture
# and compare what it WRITES with the pinned MetaboAnalystR's own output
# (fixtures/mummichog_ma_parity/stats_reference.rds). All data synthetic.

ma_cfg <- function(...) {
  list(modes = list(metabolomics = list(organism = "Synthetic organism",
    enrichment = list(mummichog = utils::modifyList(list(
      enabled = TRUE, engine = "metaboanalyst", ionization_mode = "mixed",
      polarity_column = "Reference Ion", p_cutoff = 0.05, tolerance_ppm = 10,
      n_permutations = 100), list(...))))),
    params = list(seed = 1))
}

# pre / de_res / model built from the fixture inputs, in fixture feature order.
ma_stage_inputs <- function(inp) {
  pk <- inp$peaks
  row_data <- data.frame(
    feature_id = pk$feature_id, `m/z` = pk$mz, `RT [min]` = pk$rt,
    `Reference Ion` = ifelse(pk$polarity == "positive", "[M+H]+1", "[M-H]-1"),
    check.names = FALSE, stringsAsFactors = FALSE)
  de <- data.frame(feature_id = pk$feature_id, P.Value = pk$p_value,
                   logFC = pk$statistic, stringsAsFactors = FALSE)
  # A shuffled DE table: the stage must restore feature-table order itself.
  de <- de[rev(seq_len(nrow(de))), ]
  model <- ma_write_model(inp$compounds, inp$pathways,
                          pathway_names = inp$pathway_names)
  list(pre = list(row_data = row_data),
       de_res = list(de_tables = list(HL_vs_LL = de)), model = model)
}

ma_int_ref <- function() {
  ref_file <- file.path(ma_fixture_dir, "stats_reference.rds")
  skip_if_not(file.exists(ref_file), "stats parity reference not generated yet")
  ref <- readRDS(ref_file)
  skip_if_not(identical(Sys.getlocale("LC_COLLATE"), ref$locale_collate),
              "stats reference generated under another LC_COLLATE")
  skip_if_not_installed("fitdistrplus")
  skip_if_not(identical(as.character(utils::packageVersion("fitdistrplus")),
                        ref$fitdistrplus_version),
              "stats reference generated under another fitdistrplus")
  ref
}

ma_run_stage <- function(ref, mode) {
  si <- ma_stage_inputs(ref$inputs)
  cfg <- ma_cfg(ionization_mode = mode, model_json = si$model)
  out <- tempfile("ma_stage_")
  files <- suppressWarnings(
    mod_mummichog_metaboanalyst(si$pre, si$de_res, cfg, out))
  list(files = files, cfg = cfg, si = si, out = out)
}

# ---- engine switch -------------------------------------------------------------

test_that("the stage stops on gsea_permutations with the default GSEA method", {
  # Resolved before any input is read: a config error, not a per-contrast GSEA
  # failure that would leave the ORA written and the key silently unused.
  expect_error(suppressMessages(mod_mummichog_metaboanalyst(
    list(), list(), ma_cfg(gsea_permutations = 200), tempfile("ma_perm_"))),
    "gsea_permutations")
  # With GSEA switched off the key is never read, so it is not what stops the
  # stage (these empty inputs stop it later, on the missing model).
  err <- tryCatch({
    suppressMessages(mod_mummichog_metaboanalyst(
      list(), list(), ma_cfg(gsea_enabled = FALSE, gsea_permutations = 200),
      tempfile("ma_perm_")))
    ""
  }, error = conditionMessage)
  expect_false(grepl("gsea_permutations", err, fixed = TRUE))
})

# ---- engine key: one engine; the removed python engine is refused --------------

test_that("engine: python stops with a migration message, before any work", {
  cfg <- ma_cfg(engine = "python", ionization_mode = "pos_default")
  err <- tryCatch(mmc_check_engine(cfg), error = conditionMessage)
  expect_match(err, "engine: python is no longer supported", fixed = TRUE)
  expect_match(err, .MMC_PYTHON_ENGINE_TAG, fixed = TRUE)
  expect_match(err, "analysis_round", fixed = TRUE)
  expect_match(err, "model_ref or model_json", fixed = TRUE)
  expect_error(mmc_check_engine(ma_cfg(engine = " Python ")), "no longer supported")
  # The stage refuses it too, before it reads an input or writes anything:
  # never a silent run of the other engine.
  out <- tempfile("ma_py_")
  expect_error(mod_mummichog_metaboanalyst(list(), list(), cfg, out),
               "no longer supported")
  expect_false(dir.exists(out))
})

test_that("engine: metaboanalyst, or no engine key, is accepted", {
  expect_null(mmc_check_engine(ma_cfg(engine = "metaboanalyst")))
  expect_null(mmc_check_engine(ma_cfg(engine = " MetaboAnalyst ")))
  expect_null(mmc_check_engine(ma_cfg(engine = NULL)))
  expect_error(mmc_check_engine(ma_cfg(engine = "mummichog3")), "must be")
})

test_that("a disabled config is not checked, whatever its engine", {
  expect_null(mmc_check_engine(list()))
  expect_null(mmc_check_engine(ma_cfg(engine = "python", enabled = FALSE)))
  expect_null(mmc_check_engine(ma_cfg(engine = "mummichog3", enabled = FALSE)))
  expect_null(suppressMessages(mod_mummichog_metaboanalyst(
    list(), list(), ma_cfg(engine = "python", enabled = FALSE), tempdir())))
})

test_that("positive_mode is warned about and the stage carries on", {
  si <- list(pre = list(row_data = data.frame(feature_id = "F1")),
             de_res = list(de_tables = list(a = data.frame())))
  # No model here, so the stage stops later, on that; the warning comes first.
  expect_warning(
    expect_error(mod_mummichog_metaboanalyst(
      si$pre, si$de_res, ma_cfg(positive_mode = "positive"), tempfile("ma_pm_")),
      "metabolic model"),
    "positive_mode")
})

test_that("the template names no engine, so its config passes the check", {
  tpl <- file.path(normalizePath(if (dir.exists("R")) "." else "../..", mustWork = FALSE),
                   "config", "templates", "metabolomics_template.yaml")
  skip_if_not(file.exists(tpl), "template not found")
  mm <- yaml::read_yaml(tpl)$modes$metabolomics$enrichment$mummichog
  expect_null(mm$engine)
  expect_null(mm$positive_mode)
  expect_false(isTRUE(mm$enabled))
  expect_true(mm$ionization_mode %in% c("positive", "negative", "mixed"))
  mm$enabled <- TRUE
  expect_null(mmc_check_engine(list(modes = list(metabolomics = list(
    enrichment = list(mummichog = mm))))))
})

test_that("the stage refuses settings with no MetaboAnalyst meaning", {
  si <- list(pre = list(row_data = data.frame(feature_id = "F1")),
             de_res = list(de_tables = list(a = data.frame())))
  err <- tryCatch(mod_mummichog_metaboanalyst(
    si$pre, si$de_res, ma_cfg(ionization_mode = "pos_default"), tempfile("ma_pd_")),
    error = conditionMessage)
  expect_match(err, "pos_default", fixed = TRUE)
  expect_match(err, "removed python engine", fixed = TRUE)
  # No model: there is no built-in one to fall back to.
  human <- ma_cfg()
  human$modes$metabolomics$organism <- "Homo sapiens"
  expect_error(mod_mummichog_metaboanalyst(si$pre, si$de_res, human,
                                           tempfile("ma_nomodel_")),
               "needs a metabolic model")
  expect_error(mod_mummichog_metaboanalyst(
    si$pre, si$de_res, ma_cfg(model_json = tempfile(fileext = ".json")),
    tempfile("ma_nofile_")), "not a\\s+readable file")
  expect_null(suppressMessages(mod_mummichog_metaboanalyst(
    si$pre, si$de_res, ma_cfg(enabled = FALSE), tempdir())))
})

# ---- outputs of the removed python engine are never mixed with these ------------

test_that("the stage refuses to write beside python engine outputs, deleting none", {
  si <- list(pre = list(row_data = data.frame(feature_id = "F1")),
             de_res = list(de_tables = list(a = data.frame())))
  cfg <- ma_cfg(model_json = tempfile(fileext = ".json"))
  out <- tempfile("ma_old_")
  tables <- file.path(out, "mummichog_pinned", "HL_vs_LL", "v2", "1.run", "tables")
  dir.create(tables, recursive = TRUE)
  old <- file.path(tables, "mcg_pathwayanalysis_HL_vs_LL.tsv")
  writeLines("pathway\tp-value", old)
  err <- tryCatch(mod_mummichog_metaboanalyst(si$pre, si$de_res, cfg, out),
                  error = conditionMessage)
  expect_match(err, "removed python mummichog engine", fixed = TRUE)
  expect_match(err, "analysis_round", fixed = TRUE)
  expect_true(file.exists(old))
})

test_that("python engine records and per-polarity exports are refused too", {
  dir <- withr::local_tempdir()
  expect_null(.mmc_refuse_python_results(file.path(dir, "absent")))
  expect_null(.mmc_refuse_python_results(dir))

  rec <- file.path(dir, "mummichog_engine.json")
  jsonlite::write_json(list(engine = "python", engine_source = "config"), rec,
                       auto_unbox = TRUE)
  expect_error(.mmc_refuse_python_results(dir), "mummichog_engine.json")
  expect_true(file.exists(rec))

  # The R engine's own, no longer written, record is removed instead.
  jsonlite::write_json(list(engine = "metaboanalyst", engine_source = "default"),
                       rec, auto_unbox = TRUE)
  expect_null(.mmc_refuse_python_results(dir))
  expect_false(file.exists(rec))

  exp <- file.path(dir, "mummichog_summary_A_vs_B_positive_ions.tsv")
  writeLines("x", exp)
  expect_error(.mmc_refuse_python_results(dir), "positive_ions")
  expect_true(file.exists(exp))
  unlink(exp)
  # The R engine's own exports are not mistaken for python ones.
  writeLines("x", file.path(dir, "mummichog_summary_A_vs_B.tsv"))
  expect_null(.mmc_refuse_python_results(dir))
})

test_that("a folder of python results alone is refused with the migration message", {
  # No contrasts.tsv and no metaboanalyst/ dir: the engine has no slug of its
  # own here, and the guard must still refuse, not fail on the empty set.
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "A_vs_B", "v2"), recursive = TRUE)
  writeLines("x", file.path(dir, "mummichog_summary_A_vs_B_positive_ions.tsv"))
  expect_error(.mmc_refuse_python_results(dir), "removed python mummichog engine")
})

test_that("a contrast whose slug ends in _negative_ions keeps its own exports", {
  dir <- withr::local_tempdir()
  # A rerun: the previous R run wrote this contrast's results and exports.
  own <- c("mummichog_summary_T_vs_negative_ions.tsv",
           "mummichog_pathway_table_T_vs_negative_ions.csv",
           "mummichog_gsea_scatter_T_vs_negative_ions.png")
  for (f in own) writeLines("x", file.path(dir, f))
  # Without the engine's result dir there is no evidence they are its own.
  expect_error(.mmc_refuse_python_results(dir), "T_vs_negative_ions")
  dir.create(file.path(dir, "T_vs_negative_ions", "metaboanalyst"), recursive = TRUE)
  expect_null(.mmc_refuse_python_results(dir))
  # Self-healing: contrasts.tsv, a tracked output the stage rebuilds, plays no
  # part, so deleting it changes nothing.
  expect_false(file.exists(file.path(dir, "contrasts.tsv")))

  # A python per-polarity export is still refused: its name is no R export of
  # any of the engine's slugs.
  py <- file.path(dir, "mummichog_summary_T_vs_B_negative_ions.tsv")
  writeLines("x", py)
  expect_error(.mmc_refuse_python_results(dir), "T_vs_B_negative_ions")
  expect_true(file.exists(py))
})

test_that("a python run's own contrasts.tsv does not exempt its exports", {
  # The python stage mapped its per-polarity runs as "<contrast>_<pol>_ions",
  # so its exports are exactly <stem>_<mapped dir>.<ext>. With its v2/ trees
  # and engine record gone, the map must not vouch for them.
  dir <- withr::local_tempdir()
  writeLines(c("dir\tcontrast", "A_vs_B_positive_ions\tA_vs_B, positive ions",
               "A_vs_B_negative_ions\tA_vs_B, negative ions"),
             file.path(dir, "contrasts.tsv"))
  py <- file.path(dir, "mummichog_summary_A_vs_B_positive_ions.tsv")
  writeLines("x", py)
  expect_error(.mmc_refuse_python_results(dir), "A_vs_B_positive_ions")
  expect_true(file.exists(py))
})

# ---- DAG wiring ------------------------------------------------------------------

test_that("the DAG runs the R engine stage, with no engine switch or record", {
  skip_if_not_installed("targets")
  # pipe_metabolomics() calls tar_target() unqualified, as _targets.R does
  # after attaching targets; attach it for this test only, so the file runs
  # on its own.
  withr::local_package("targets")
  names_of <- function(tl) sort(vapply(tl, function(t) t$settings$name, character(1)))
  on  <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
  off <- pipe_metabolomics("pqn", mummichog_enabled = FALSE)
  nm <- vapply(on, function(t) t$settings$name, character(1))
  stage <- on[[which(nm == "metab_mummichog_pinned_files")]]
  expect_match(paste(deparse(stage$command$expr), collapse = " "),
               "mod_mummichog_metaboanalyst\\(")
  expect_identical(stage$settings$format, "file")
  expect_false("metab_mummichog_engine_info" %in% names_of(on))
  expect_false("metab_mummichog_engine_info" %in% names_of(off))
  expect_error(pipe_metabolomics("pqn", mummichog_enabled = TRUE,
                                 mummichog_engine = "python"), "unused argument")
})

# ---- the stage end to end, against MetaboAnalystR's own output -------------------

for (mode in c("mixed", "positive", "negative")) {
  test_that(sprintf("the stage reproduces MetaboAnalystR end to end (%s)", mode), {
    ref <- ma_int_ref()
    up <- ref$cases[[mode]]
    st <- ma_run_stage(ref, mode)
    f <- st$files
    expect_true(all(file.exists(f)))
    expect_true(any(grepl("mummichog_pinned/contrasts\\.tsv$", f)))
    ma_dir <- file.path(st$out, "mummichog_pinned", "HL_vs_LL", "metaboanalyst")
    expect_setequal(basename(f[dirname(f) == ma_dir]),
                    c("ma_pathway_results.tsv",
                      "mummichog_pathway_enrichment_mummichog.csv",
                      "ma_matched_features.tsv", "ma_input.tsv",
                      "ma_run_info.json", "ma_gsea_results.tsv"))

    # MetaboAnalystR's own result CSV, cell for cell.
    csv <- utils::read.csv(file.path(ma_dir, "mummichog_pathway_enrichment_mummichog.csv"),
                           check.names = FALSE, row.names = 1,
                           colClasses = "character")
    expect_identical(rownames(csv), rownames(up$restable))
    expect_identical(unname(as.matrix(csv)), unname(up$restable))

    # The report-facing table: same pathways, order and values.
    tbl <- read_mummichog_pathways_by_contrast(f)[["HL_vs_LL"]]
    res <- up$mummi.resmat
    expect_identical(tbl$pathway, rownames(res))
    for (col in colnames(res)) {
      expect_equal(tbl[[col]], unname(res[, col]), label = col)
    }
    expect_equal(tbl$Holm_adj_FET, suppressWarnings(as.numeric(up$restable[, "AdjP.Fisher"])))
    expect_equal(tbl$Holm_adj_Gamma, suppressWarnings(as.numeric(up$restable[, "AdjP.Gamma"])))
    expect_identical(tbl[["p-value"]], tbl$FET)
    expect_identical(tbl$overlap_size, tbl$Sig.EC)
    expect_identical(tbl$pathway_size, tbl$Total.EC)
    expect_identical(attr(tbl, "ma_info")$params$ionization_mode, mode)
  })
}

test_that("positive_mode changes no result the stage writes", {
  ref <- ma_int_ref()
  a <- ma_run_stage(ref, "mixed")
  si <- ma_stage_inputs(ref$inputs)
  cfg <- ma_cfg(ionization_mode = "mixed", model_json = si$model,
                positive_mode = "positive")
  out <- tempfile("ma_pm_")
  warned <- character(0)
  files <- withCallingHandlers(
    mod_mummichog_metaboanalyst(si$pre, si$de_res, cfg, out),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("positive_mode", warned, fixed = TRUE)))
  rel <- function(f, root) {
    root <- normalizePath(root, winslash = "/")
    substring(normalizePath(f, winslash = "/"), nchar(root) + 2L)
  }
  expect_identical(sort(rel(files, out)), sort(rel(a$files, a$out)))
  for (f in rel(a$files, a$out)) {
    expect_identical(readLines(file.path(out, f), warn = FALSE),
                     readLines(file.path(a$out, f), warn = FALSE), label = f)
  }
})

test_that("the matched-feature table carries feature ids and polarity", {
  ref <- ma_int_ref()
  st <- ma_run_stage(ref, "mixed")
  feats <- readr::read_tsv(st$files[basename(st$files) == "ma_matched_features.tsv"],
                           show_col_types = FALSE)
  expect_true(all(c("feature_id", "polarity", "Query.Mass", "Matched.Compound",
                    "Matched.Form", "Empirical.Compound") %in% names(feats)))
  expect_true(all(feats$feature_id %in% ref$inputs$peaks$feature_id))
  # one EC with members of both polarities: the joint grouping is visible here
  both <- tapply(feats$polarity, feats$Empirical.Compound,
                 function(p) length(unique(p)) == 2)
  expect_true(any(both))
})

test_that("the run record names the feature populations the stage was given", {
  ref <- ma_int_ref()
  si <- ma_stage_inputs(ref$inputs)
  record <- function(pre) {
    files <- suppressWarnings(mod_mummichog_metaboanalyst(
      pre, si$de_res, ma_cfg(ionization_mode = "mixed", model_json = si$model),
      tempfile("ma_pop_")))
    pw <- read_mummichog_pathways_by_contrast(files)[["HL_vs_LL"]]
    list(population = attr(pw, "ma_info")$population,
         input = mmc_input_counts(pw, si$de_res$de_tables$HL_vs_LL, si$de_res))
  }
  mm_col <- "Mummichog feature population (identification levels)"

  # A population of its own: its levels, the main analysis's, and that the
  # statistics are mummichog's own.
  own <- si$pre
  own$info <- list(
    population      = list(levels = 1:5, source_files = sprintf("Level_%d", 1:5)),
    main_population = list(levels = 1:2, source_files = sprintf("Level_%d", 1:2)))
  r <- record(own)
  expect_identical(r$population$levels, 1:5)
  expect_identical(r$population$main_levels, 1:2)
  expect_true(r$population$independent)
  expect_identical(r$population$source_files, sprintf("Level_%d", 1:5))
  expect_identical(r$input[[mm_col]], "1, 2, 3, 4, 5")

  # Input without identification levels: the record says nothing about them.
  r <- record(si$pre)
  expect_null(r$population$levels)
  expect_false(r$population$independent)
  expect_true(is.na(r$input[[mm_col]]))
})

# ---- failures: GSEA is optional, a failed contrast leaves nothing stale ---------

test_that("a GSEA failure keeps the contrast's ORA and records why", {
  ref <- ma_int_ref()
  skip_if_not_installed("fgsea")
  # Sourced functions, not a package: stub by assignment in their environment.
  target <- environment(mmc_ma_run_contrast)
  orig <- get("mmc_ma_gsea", envir = target)
  assign("mmc_ma_gsea", function(...) stop("synthetic GSEA failure"),
         envir = target)
  withr::defer(assign("mmc_ma_gsea", orig, envir = target))

  si <- ma_stage_inputs(ref$inputs)
  cfg <- ma_cfg(model_json = si$model)
  out <- withr::local_tempdir()
  expect_warning(
    files <- mod_mummichog_metaboanalyst(si$pre, si$de_res, cfg, out),
    "GSEA failed, ORA kept: synthetic GSEA failure")

  expect_true("ma_pathway_results.tsv" %in% basename(files))
  expect_false(any(basename(files) %in% c("ma_gsea_results.tsv", "ma_failed.json")))
  tbl <- read_mummichog_pathways_by_contrast(files)[["HL_vs_LL"]]
  expect_identical(tbl$pathway, rownames(ref$cases$mixed$mummi.resmat))
  expect_null(attr(tbl, "ma_gsea"))
  gi <- attr(tbl, "ma_info")$gsea
  expect_false(gi$ran)
  expect_identical(gi$error, "synthetic GSEA failure")
})

test_that("a failed contrast's earlier results and exports do not survive a rerun", {
  ref <- ma_int_ref()
  si <- ma_stage_inputs(ref$inputs)
  cfg <- ma_cfg(model_json = si$model)
  out <- withr::local_tempdir()
  good <- si$de_res$de_tables$HL_vs_LL
  run <- function(second) {
    de_res <- list(de_tables = list(HL_vs_LL = good, LL_vs_DD = second))
    suppressWarnings(mod_mummichog_metaboanalyst(si$pre, de_res, cfg, out))
  }
  dd_dir <- file.path(out, "mummichog_pinned", "LL_vs_DD", "metaboanalyst")

  run(good)
  expect_true(file.exists(file.path(dd_dir, "ma_pathway_results.tsv")))

  # The rerun breaks LL_vs_DD only; the stage completes on HL_vs_LL.
  broken <- good[, setdiff(names(good), "logFC")]
  expect_warning(
    files <- mod_mummichog_metaboanalyst(
      si$pre, list(de_tables = list(HL_vs_LL = good, LL_vs_DD = broken)), cfg, out),
    "contrast 'LL_vs_DD' failed")
  expect_identical(list.files(dd_dir), "ma_failed.json")
  expect_true(file.path(dd_dir, "ma_failed.json") %in% files)
  rec <- jsonlite::fromJSON(file.path(dd_dir, "ma_failed.json"))
  expect_identical(rec$contrast, "LL_vs_DD")
  expect_match(rec$error, "logFC")
  # It gets no report section; the healthy contrast is untouched.
  expect_identical(names(read_mummichog_pathways_by_contrast(files)), "HL_vs_LL")

  # The previous run's presentation exports of the failed contrast are all
  # cleared -- ORA and evidence too -- and the healthy contrast's are kept.
  dest <- file.path(out, "mummichog_pinned")
  kinds <- c("mummichog_pathway_bubble_%s.png", "mummichog_pathway_table_%s.tsv",
             "mummichog_evidence_pathways_%s.csv", "mummichog_gsea_table_%s.tsv",
             "mummichog_summary_%s.tsv")
  stale <- file.path(dest, sprintf(kinds, "LL_vs_DD"))
  keep  <- file.path(dest, sprintf(kinds, "HL_vs_LL"))
  file.create(c(stale, keep))
  gone <- clear_orphan_mummichog_gsea_exports(
    files, list(HL_vs_LL = list(slug = "HL_vs_LL")), out)
  expect_setequal(gone, stale)
  expect_true(all(file.exists(keep)))

  # Once the contrast succeeds again, its failure record goes.
  run(good)
  expect_false(file.exists(file.path(dd_dir, "ma_failed.json")))
  expect_true(file.exists(file.path(dd_dir, "ma_pathway_results.tsv")))
})

test_that("when every contrast fails, earlier exports are cleared before the stop", {
  ref <- ma_int_ref()
  si <- ma_stage_inputs(ref$inputs)
  cfg <- ma_cfg(model_json = si$model)
  out <- withr::local_tempdir()
  suppressWarnings(mod_mummichog_metaboanalyst(si$pre, si$de_res, cfg, out))

  # The stop below keeps the downstream exports target from running, so the
  # stage itself must clear the previous run's exports.
  dest <- file.path(out, "mummichog_pinned")
  stale <- file.path(dest, c("mummichog_pathway_bubble_HL_vs_LL.pdf",
                             "mummichog_pathway_table_HL_vs_LL.csv",
                             "mummichog_evidence_features_HL_vs_LL.tsv",
                             "mummichog_gsea_scatter_HL_vs_LL.png",
                             "mummichog_summary_HL_vs_LL.tsv"))
  keep <- file.path(dest, "mummichog_pathway_table_OTHER.tsv")
  file.create(c(stale, keep))

  good <- si$de_res$de_tables$HL_vs_LL
  broken <- list(de_tables = list(HL_vs_LL = good[, setdiff(names(good), "logFC")]))
  expect_error(suppressWarnings(
    mod_mummichog_metaboanalyst(si$pre, broken, cfg, out)),
    "every contrast failed")
  expect_false(any(file.exists(stale)))
  expect_true(file.exists(keep))
  ma_dir <- file.path(dest, "HL_vs_LL", "metaboanalyst")
  expect_identical(list.files(ma_dir), "ma_failed.json")
})

# ---- report sections and the Shiny contract --------------------------------------

test_that("MA sections show FET with Holm columns, the MA GSEA, and their evidence", {
  ref <- ma_int_ref()
  st <- ma_run_stage(ref, "mixed")
  pw <- read_mummichog_pathways_by_contrast(st$files)
  secs <- suppressMessages(build_mummichog_report_sections(
    pw, st$cfg, files = st$files, row_data = st$si$pre$row_data,
    de_res = st$si$de_res))
  s <- secs[["HL_vs_LL"]]
  # GSEA: the engine's own, on its joint-polarity ECs
  expect_false(is.null(s$gsea))
  expect_identical(s$gsea$engine, "metaboanalyst")
  expect_true(all(c("Pathway", "NES", "P.Value", "padj", "EmpiricalCompounds") %in%
                    names(s$gsea$table)))
  expect_false(is.null(s$gsea_plot))
  expect_true(all(s$summary$Pathway %in% c(s$table$Pathway, s$gsea$table$Pathway)))
  # Pathway Evidence, from the engine's own run on the shared fixture.
  expect_null(s$evidence_note)
  expect_false(is.null(s$evidence))
  tbl <- pw[["HL_vs_LL"]]
  ps <- s$evidence$pathway_summary
  expect_setequal(ps$Pathway, tbl$pathway)
  expect_equal(ps[["Supporting ECs"]], tbl$Sig.EC[match(ps$Pathway, tbl$pathway)])
  ft <- s$evidence$feature_table
  expect_true(all(ft$Feature %in% st$si$pre$row_data$feature_id))
  expect_equal(ps[["Supporting features"]],
               as.numeric(tapply(ft$Feature, ft$Pathway,
                                 function(x) length(unique(x)))[ps$Pathway]))
  # Joint mixed polarity: each supporting EC lists exactly the polarities the
  # engine's matched-feature table gives it.
  mf <- readr::read_tsv(st$files[basename(st$files) == "ma_matched_features.tsv"],
                        col_types = readr::cols(.default = "c"))
  pols <- tapply(mf$polarity, mf$Empirical.Compound, function(p)
    paste(sort(unique(p), method = "radix"), collapse = "; "))
  et <- s$evidence$ec_table
  # as.vector(): tapply() gives a 1-d array, and indexing keeps its dim.
  expect_identical(et$Polarities, as.vector(pols[et$EmpiricalCompound]))
  expect_true(all(ft$Agreement[!ft[["Matched via pathway candidate"]]] == "Not assessed"))
  # GSEA Evidence, from the same run: every tested pathway with exactly its
  # ranked ECs and its leading edge, and the engine's own EC score provenance.
  expect_null(s$gsea_evidence_note)
  gev <- s$gsea_evidence
  expect_false(is.null(gev))
  gt <- s$gsea$table
  expect_setequal(gev$pathway_summary$Pathway, gt$Pathway)
  gec <- gev$ec_table
  for (i in seq_len(nrow(gt))) {
    rows <- gec$Pathway == gt$Pathway[i]
    expect_setequal(gec$EmpiricalCompound[rows],
                    .mmc_split_cell(gt$EmpiricalCompounds[i], ";"))
    expect_setequal(gec$EmpiricalCompound[rows & gec[["In leading edge"]]],
                    .mmc_split_cell(gt[["Leading-edge EmpiricalCompounds"]][i], ";"))
  }
  expect_true(all(is.finite(gec[["EC score"]])))
  expect_true(all(gec[["Score-determining features"]] >= 1))
  gft <- gev$feature_table
  # A feature flagged as determining its EC's score has that score as its own
  # input statistic: the provenance agrees with the engine's input.
  det <- gft[gft[["Determines EC score"]], ]
  expect_identical(det[["Feature statistic (MetaboAnalyst input)"]], det[["EC score"]])
  # The Summary's evidence cells are filled wherever ORA is nominal.
  nom <- !is.na(s$summary[["ORA p.value"]]) & s$summary[["ORA p.value"]] < 0.05
  expect_false(any(s$summary[["Supporting evidence"]][nom] == "Not available"))
  expect_null(s$polarity)
  expect_null(s$engine)
  expect_identical(s$de_contrast, "HL_vs_LL")
  expect_false(is.null(s$ma_info))
  expect_true(all(c("p.value", "p.value EASE", "p.value Gamma",
                    "p.value empirical", "adj.p Holm FET", "adj.p Holm EASE",
                    "adj.p Holm Gamma") %in% names(s$table)))
  expect_false(any(grepl("BH|FDR|fdr", names(s$table))))
  expect_identical(s$table$Pathway, pw[["HL_vs_LL"]]$pathway)   # MA order kept
  expect_identical(s$table$p.value, pw[["HL_vs_LL"]]$FET)
  # the keys the Shiny payload keeps are all present
  expect_true(all(.METAB_SHINY_MUMMICHOG_KEYS %in% names(s)))
})

test_that("a table that is not the engine's is refused, not reshaped", {
  pw <- data.frame(pathway = c("b", "a"), overlap_size = c(1, 2),
                   pathway_size = c(4, 5), `p-value` = c(0.2, 0.01),
                   check.names = FALSE)
  expect_error(build_mummichog_pathway_table(pw), "not a pathway table")
})
