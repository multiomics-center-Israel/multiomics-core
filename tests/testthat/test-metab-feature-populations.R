# tests/testthat/test-metab-feature-populations.R
#
# The main analysis and mummichog can run on different identification levels
# of multi_level input (docs/adr/0012):
#
#   * the level is read from the file name whatever else the name says, and the
#     feature ID does not depend on the rest of the name;
#   * input.analysis_levels and enrichment.mummichog.analysis_levels have one
#     reader, resolve_metab_analysis_levels();
#   * the main analysis is exactly what a folder holding only its levels gives,
#     whatever levels mummichog adds;
#   * a mummichog population of its own is the same steps run on its features;
#     the same population -- the same level files, however the two keys are
#     written -- passes the main analysis's objects on;
#   * both populations reach the run record and the input table.
#
# All data are synthetic.

# --- fixture ------------------------------------------------------------------
# Five level files, 4 + 4 biological samples and 3 pooled QC samples. Sample B1
# is three times more concentrated in levels 3-5 only, so a normalization
# estimated on all levels differs from one estimated on levels 1-2.

.POP_SAMPLES <- c(sprintf("A%d", 1:4), sprintf("B%d", 1:4), sprintf("QC%d", 1:3))
.POP_SIZES   <- c(12L, 6L, 20L, 25L, 15L)
.POP_LABELS  <- c("Level 1 Compounds", "Level 2 Compounds", "Level 3",
                  "Level_4", "level 5 unknowns")

.pop_meta <- function(with_qc_flag = TRUE) {
  meta <- data.frame(sample_id = .POP_SAMPLES,
                     condition = c(rep("A", 4), rep("B", 4), rep("QC", 3)),
                     stringsAsFactors = FALSE)
  if (with_qc_flag) meta$is_QC <- meta$condition == "QC"
  meta
}

.pop_level_table <- function(level) {
  n <- .POP_SIZES[level]
  values <- withr::with_seed(1200 + level, {
    base <- exp(stats::rnorm(n, mean = 10, sd = 1))
    base * matrix(exp(stats::rnorm(n * length(.POP_SAMPLES), 0, 0.1)), nrow = n)
  })
  colnames(values) <- .POP_SAMPLES
  # A real group difference in the first three features of every level.
  values[1:3, sprintf("B%d", 1:4)] <- values[1:3, sprintf("B%d", 1:4)] * 2
  if (level >= 3) values[, "B1"] <- values[, "B1"] * 3
  data.frame(Name = sprintf("L%d_compound_%02d", level, seq_len(n)),
             `m/z` = 100 * level + seq_len(n) * 0.5,
             `RT [min]` = 1 + seq_len(n) * 0.1,
             values, check.names = FALSE, stringsAsFactors = FALSE)
}

.pop_inputs <- function(labels = .POP_LABELS, with_qc_flag = TRUE) {
  data <- lapply(seq_along(labels), function(i) {
    list(data_df = .pop_level_table(i), level_name = labels[i],
         file_path = paste0(labels[i], ".xlsx"))
  })
  names(data) <- labels
  list(data = data, metadata = .pop_meta(with_qc_flag), format = "multi_level",
       contrasts = data.frame(Numerator = "B", Denominator = "A",
                              Contrast_name = "B_vs_A", stringsAsFactors = FALSE))
}

.pop_config <- function(main = NULL, mummichog = NULL, chosen_norm = "pqn",
                        with_qc_flag = TRUE) {
  input <- list(format = "multi_level", level_format = "processed_wide")
  input$analysis_levels <- main
  mummi <- list(enabled = TRUE)
  mummi$analysis_levels <- mummichog
  list(params = list(seed = 1), modes = list(metabolomics = list(
    input      = input,
    files      = list(data_dir = "all_data"),
    effects    = list(samples = "sample_id", color = "condition"),
    id_columns = list(name_col = "Name", mz_col = "m/z", rt_col = "RT [min]"),
    qc = if (with_qc_flag) list(qc_flag_column = "is_QC", qc_flag_value = TRUE)
         else list(qc_flag_column = NULL, qc_flag_value = NULL),
    preprocessing = list(chosen_norm = chosen_norm, pqn_reference = "pooled_qc"),
    de = list(method = "limma", condition_column = "condition"),
    enrichment = list(mummichog = mummi)
  )))
}

# The main chain, as the pipeline's targets run it: met_raw -> met_filtered ->
# met_log -> met_norm_pqn -> met_corrected -> metab_pre.
.pop_main_pre <- function(inputs, config) {
  suppressWarnings(suppressMessages({
    raw      <- mod_met_raw(inputs, config)
    filtered <- mod_met_filtered(raw, config)
    logged   <- mod_met_log(filtered, config)
    corrected <- mod_met_corrected(
      norm_tss = NULL, norm_median = NULL,
      norm_pqn = mod_met_normalize_linear(filtered, method = "pqn", config = config),
      logged = logged, meta = logged$meta, out_dir = tempfile("pop_"),
      config = config)
    build_metab_pre(raw, filtered, logged, corrected)
  }))
}

.PRE_MATRICES <- c("expr_raw", "expr_filt", "expr_log", "expr_work",
                   "expr_unscaled", "meta", "row_data")


# --- identification level and canonical feature ID -------------------------------

test_that("the level is read from the file name, whatever else the name says", {
  expect_identical(
    parse_identification_level(c("Level_1", "Level 1 Compounds", "level-2 putative",
                                 "LEVEL3", "Batch3 Level 4", "Level_10")),
    c(1L, 1L, 2L, 3L, 4L, 10L))
  # No level: not the word "level", or no number after it.
  expect_identical(parse_identification_level(c("notes", "sublevel2", "Level", "Levels")),
                   rep(NA_integer_, 4))
  expect_identical(parse_identification_level(character(0)), integer(0))
})

test_that("a descriptive file name gives the IDs and levels of a plain one", {
  plain <- suppressMessages(mod_met_raw(
    .pop_inputs(labels = sprintf("Level_%d", 1:5)), .pop_config()))
  named <- suppressMessages(mod_met_raw(.pop_inputs(), .pop_config()))

  # The ID does not depend on the descriptive part of the file name ...
  expect_identical(rownames(named$expr_raw), rownames(plain$expr_raw))
  expect_identical(named$expr_raw, plain$expr_raw)
  expect_true(all(grepl("^Level_[1-5]__RT", rownames(named$expr_raw))))
  # ... the level is read from it, and the file label is kept as Source_File.
  expect_identical(named$row_data$identification_level,
                   plain$row_data$identification_level)
  expect_identical(sort(unique(named$row_data$identification_level)), 1:5)
  expect_setequal(named$row_data$Source_File, .POP_LABELS)
  expect_identical(
    unique(named$row_data$Source_File[named$row_data$identification_level == 1]),
    "Level 1 Compounds")
})

test_that("files that share a level, or have none, keep their file label as prefix", {
  parsed <- function(ids) {
    mat <- matrix(1, nrow = length(ids), ncol = 2, dimnames = list(ids, c("S1", "S2")))
    list(expr_raw = mat, sample_ids = c("S1", "S2"), sample_map = NULL,
         row_data = data.frame(feature_id = ids, stringsAsFactors = FALSE))
  }
  same_ids <- c("RT1_MZ100", "RT2_MZ200")
  labels <- c("Level 1 pos", "Level 1 neg", "Level 2 Compounds", "extra")
  merged <- suppressMessages(merge_level_parsed(
    stats::setNames(lapply(labels, function(l) parsed(same_ids)), labels), labels))
  rd <- merged$row_data

  # Nothing was lost to a collision between the two level-1 files.
  expect_identical(nrow(rd), 8L)
  expect_false(anyDuplicated(rd$feature_id) > 0)
  expect_null(attr(merged, "duplicate_log"))
  by_file <- function(label) rd[rd$Source_File == label, ]
  expect_true(all(startsWith(by_file("Level 1 pos")$feature_id, "Level 1 pos__")))
  expect_true(all(startsWith(by_file("Level 1 neg")$feature_id, "Level 1 neg__")))
  expect_true(all(startsWith(by_file("Level 2 Compounds")$feature_id, "Level_2__")))
  expect_true(all(startsWith(by_file("extra")$feature_id, "extra__")))
  # The level is still read for both level-1 files, and absent for "extra".
  expect_identical(by_file("Level 1 pos")$identification_level, c(1L, 1L))
  expect_identical(by_file("Level 1 neg")$identification_level, c(1L, 1L))
  expect_true(all(is.na(by_file("extra")$identification_level)))
})


# --- the two config keys, one reader ----------------------------------------------

test_that("the level selections resolve with the documented defaults", {
  lv <- function(main = NULL, mummichog = NULL) {
    resolve_metab_analysis_levels(.pop_config(main, mummichog)$modes$metabolomics)
  }
  # Neither key: every file, and mummichog uses the main analysis.
  expect_identical(lv(), list(main = NULL, mummichog = NULL, mummichog_differs = FALSE))
  # Main levels only: mummichog inherits them.
  expect_identical(lv(main = c(2, 1)),
                   list(main = 1:2, mummichog = 1:2, mummichog_differs = FALSE))
  # "all" for mummichog is every file, which is not the main selection.
  expect_identical(lv(main = c(1, 2), mummichog = "all"),
                   list(main = 1:2, mummichog = NULL, mummichog_differs = TRUE))
  # The same selection written twice, in any order or form, is one population.
  expect_false(lv(main = c(1, 2), mummichog = list(2L, 1L))$mummichog_differs)
  expect_false(lv(main = "all", mummichog = "ALL")$mummichog_differs)
  expect_false(lv(mummichog = "all")$mummichog_differs)
  expect_true(lv(mummichog = c(1, 2))$mummichog_differs)

  # A config without the blocks at all is the legacy behaviour.
  expect_identical(resolve_metab_analysis_levels(list()),
                   list(main = NULL, mummichog = NULL, mummichog_differs = FALSE))

  # TRUE is not level 1, and a level beyond the integer range is not "none".
  for (bad in list("some", c(1, 2.5), 0, -1, list(), c("1", "all"), TRUE, 1e10)) {
    expect_error(lv(main = bad), "input\\$analysis_levels must be", info = deparse(bad))
    expect_error(lv(mummichog = bad),
                 "enrichment\\$mummichog\\$analysis_levels must be", info = deparse(bad))
  }
})

test_that("a level selection keeps whole files and refuses what it cannot honour", {
  files <- .pop_inputs()$data
  expect_identical(select_metab_level_files(files, NULL), files)
  expect_identical(names(select_metab_level_files(files, c(1L, 2L))), .POP_LABELS[1:2])
  expect_identical(names(select_metab_level_files(files, c(5L, 3L))), .POP_LABELS[c(3, 5)])

  # A level that is not in the folder.
  expect_error(select_metab_level_files(files, c(1L, 6L)),
               "asks for identification level\\(s\\) 6, but files\\$data_dir holds level\\(s\\) 1, 2, 3, 4, 5")
  # A file whose name carries no level cannot be selected or left out by level.
  unnamed <- c(files, list(extra = files[[1]]))
  expect_error(select_metab_level_files(unnamed, 1L), "no level in their name: 'extra'")
  # Without a selection such a file is read as before.
  expect_identical(select_metab_level_files(unnamed, NULL), unnamed)
})

test_that("config validation accepts the keys and rejects what cannot run", {
  metab <- function(...) .pop_config(...)$modes$metabolomics
  expect_true(validate_metabolomics_config(metab()))
  expect_true(validate_metabolomics_config(metab(main = c(1, 2), mummichog = "all")))
  expect_error(validate_metabolomics_config(metab(main = "levels 1-2")),
               "input\\$analysis_levels must be")

  # Levels belong to multi_level input.
  single <- metab(main = c(1, 2))
  single$input$format <- "processed_wide"
  single$files <- list(data = "table.tsv")
  expect_error(validate_metabolomics_config(single), "only input\\$format = 'multi_level' has")
  single$input$analysis_levels <- "all"
  expect_true(validate_metabolomics_config(single))

  # A mummichog population of its own needs DE computed by the pipeline.
  own <- metab(main = c(1, 2), mummichog = "all")
  precomputed <- own
  precomputed$files$de_table <- list("de_B_vs_A.tsv")
  expect_error(validate_metabolomics_config(precomputed), "files\\$de_table")
  skipped <- own
  skipped$de$skip <- TRUE
  expect_error(validate_metabolomics_config(skipped), "DE is switched off")
  # Neither matters when mummichog uses the main population, or is disabled.
  shared <- metab(main = c(1, 2))
  shared$files$de_table <- list("de_B_vs_A.tsv")
  expect_true(validate_metabolomics_config(shared))
  disabled <- precomputed
  disabled$enrichment$mummichog$enabled <- FALSE
  expect_true(validate_metabolomics_config(disabled))
})


# --- the main analysis does not change with mummichog's levels ---------------------

test_that("the main analysis is what a folder holding only its levels gives", {
  every_level <- .pop_inputs()
  two_levels  <- every_level
  two_levels$data <- every_level$data[1:2]

  # Before the keys existed: a folder with the two files, no selection.
  baseline <- .pop_main_pre(two_levels, .pop_config())
  # Now: all five files in the folder, levels 1-2 selected, mummichog on all.
  selected <- .pop_main_pre(every_level,
                            .pop_config(main = c(1, 2), mummichog = "all"))

  expect_identical(nrow(selected$expr_raw), sum(.POP_SIZES[1:2]))
  expect_identical(selected, baseline)
  expect_identical(selected$info$population,
                   list(levels = 1:2, source_files = .POP_LABELS[1:2],
                        unlevelled_files = character(0)))

  de_baseline <- suppressMessages(run_metabolomics_de(
    baseline, .pop_config(), two_levels$contrasts))
  de_selected <- suppressMessages(run_metabolomics_de(
    selected, .pop_config(main = c(1, 2), mummichog = "all"), every_level$contrasts))
  expect_identical(de_selected$de_tables, de_baseline$de_tables)
  expect_identical(de_selected$summary_df, de_baseline$summary_df)
})

test_that("single-file input records no identification levels", {
  table <- .pop_level_table(1)
  raw <- suppressMessages(mod_met_raw(
    list(data = table, metadata = .pop_meta(), format = "processed_wide"),
    {
      config <- .pop_config()
      config$modes$metabolomics$input <- list(format = "processed_wide")
      config
    }))
  expect_identical(raw$population, list(levels = NULL, source_files = NULL,
                                        unlevelled_files = NULL))
  expect_true(is.na(metab_population_label(raw$population$levels,
                                           raw$population$unlevelled_files)))
})


# --- mummichog's population ---------------------------------------------------------

test_that("a mummichog population of its own is the same analysis on its features", {
  inputs <- .pop_inputs()
  config <- .pop_config(main = c(1, 2), mummichog = "all")
  main   <- .pop_main_pre(inputs, config)

  own <- suppressWarnings(suppressMessages(
    mod_mummichog_population_pre(main, inputs, config, tempfile("pop_"))))
  expect_identical(nrow(own$expr_raw), sum(.POP_SIZES))
  expect_true(all(rownames(main$expr_raw) %in% rownames(own$expr_raw)))
  expect_identical(own$info$population,
                   list(levels = 1:5, source_files = .POP_LABELS,
                        unlevelled_files = character(0)))
  expect_identical(own$info$main_population, main$info$population)

  # The same engines: it equals the main chain run on every level.
  all_config <- .pop_config(main = "all")
  as_main    <- .pop_main_pre(inputs, all_config)
  expect_identical(own[.PRE_MATRICES], as_main[.PRE_MATRICES])
  expect_identical(own$info$normalization, as_main$info$normalization)
  expect_identical(own$info$normalization$pqn_reference, "pooled_qc")

  # Normalized on its own features: a feature of both populations does not get
  # the main analysis's values.
  shared <- rownames(main$expr_unscaled)
  expect_false(isTRUE(all.equal(own$expr_unscaled[shared, ],
                                main$expr_unscaled[shared, ])))

  # DE on its own features, by the main analysis's engine and settings.
  de_main <- suppressMessages(run_metabolomics_de(main, config, inputs$contrasts))
  de_own  <- suppressMessages(mod_mummichog_population_de(own, de_main, config, inputs))
  expect_identical(nrow(de_own$summary_df), nrow(own$expr_unscaled))
  expect_identical(de_own$method, "limma")
  expect_identical(names(de_own$de_tables), "B_vs_A")
  expect_identical(
    de_own$de_tables,
    suppressMessages(run_metabolomics_de(as_main, all_config, inputs$contrasts))$de_tables)
  # The main results are a different object, untouched.
  expect_identical(nrow(de_main$summary_df), sum(.POP_SIZES[1:2]))
})

test_that("the same population passes the main analysis's objects on", {
  pre <- list(marker = "the main pre")
  de  <- list(marker = "the main DE")
  for (config in list(.pop_config(),
                      .pop_config(main = c(1, 2)),
                      .pop_config(main = c(1, 2), mummichog = c(2, 1)),
                      .pop_config(mummichog = "all"))) {
    # inputs = NULL: nothing is parsed, normalized or tested again.
    expect_identical(mod_mummichog_population_pre(pre, NULL, config, tempfile("pop_")), pre)
    expect_identical(mod_mummichog_population_de(pre, de, config, NULL), de)
  }
})

test_that("two spellings of one selection are one population", {
  # The keys are written differently, but keep the same level files: nothing
  # is computed again, and nothing is recorded as a population of its own.
  inputs <- .pop_inputs()
  two_levels <- inputs
  two_levels$data <- inputs$data[1:2]
  cases <- list(
    list(inputs = inputs,     config = .pop_config(mummichog = 1:5)),
    list(inputs = inputs,     config = .pop_config(main = 1:5, mummichog = "all")),
    list(inputs = two_levels, config = .pop_config(main = c(1, 2), mummichog = "all")))
  for (case in cases) {
    metab <- case$config$modes$metabolomics
    expect_true(resolve_metab_analysis_levels(metab)$mummichog_differs)
    expect_false(metab_mummichog_selects_other_files(metab, case$inputs$data))

    main <- .pop_main_pre(case$inputs, case$config)
    de   <- list(marker = "the main DE")
    mm   <- mod_mummichog_population_pre(main, case$inputs, case$config, tempfile("pop_"))
    expect_identical(mm, main)
    expect_identical(mod_mummichog_population_de(mm, de, case$config, case$inputs), de)
    expect_false(mmc_population_record(mm)$independent)
  }
  # Other files: a population of its own.
  expect_true(metab_mummichog_selects_other_files(
    .pop_config(main = c(1, 2), mummichog = "all")$modes$metabolomics, inputs$data))
})

test_that("only the chosen normalization runs for mummichog's population", {
  # pqn_reference: pooled_qc with no QC flag column stops PQN. With median
  # chosen, PQN must not be evaluated at all.
  inputs <- .pop_inputs(with_qc_flag = FALSE)
  config <- .pop_config(main = c(1, 2), mummichog = "all", chosen_norm = "median",
                        with_qc_flag = FALSE)
  expect_error(suppressMessages(mod_met_normalize_linear(
    list(mat = matrix(1, 2, 2), meta = inputs$metadata), method = "pqn",
    config = config)), "needs the QC flag column")

  own <- suppressWarnings(suppressMessages(
    mod_mummichog_population_pre(list(), inputs, config, tempfile("pop_"))))
  expect_identical(own$info$normalization$chosen_norm, "median")
  expect_identical(nrow(own$expr_work), sum(.POP_SIZES))
  # Built without a main object to describe: still marked as its own.
  expect_true(mmc_population_record(own)$independent)
})


# --- the record -----------------------------------------------------------------------

test_that("the run record names both populations, and the input table reads it", {
  none <- character(0)
  own  <- list(info = list(
    population      = list(levels = 1:5, source_files = .POP_LABELS,
                           unlevelled_files = none),
    main_population = list(levels = 1:2, source_files = .POP_LABELS[1:2],
                           unlevelled_files = none)))
  same <- list(info = list(
    population = list(levels = 1:2, source_files = .POP_LABELS[1:2],
                      unlevelled_files = none)))

  expect_identical(mmc_population_record(own),
                   list(levels = 1:5, source_files = .POP_LABELS,
                        unlevelled_files = none, main_levels = 1:2,
                        main_unlevelled_files = none, independent = TRUE))
  expect_identical(mmc_population_record(same),
                   list(levels = 1:2, source_files = .POP_LABELS[1:2],
                        unlevelled_files = none, main_levels = 1:2,
                        main_unlevelled_files = none, independent = FALSE))
  # Input without identification levels: nothing to name.
  expect_identical(mmc_population_record(list(row_data = data.frame())),
                   list(levels = NULL, source_files = NULL, unlevelled_files = NULL,
                        main_levels = NULL, main_unlevelled_files = NULL,
                        independent = FALSE))

  # Through the run record file, as the stage writes and the readers read it.
  input_row <- function(pre) {
    file <- tempfile(fileext = ".json")
    jsonlite::write_json(list(population = mmc_population_record(pre)), file,
                         auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
    pathways <- data.frame(pathway = "a")
    attr(pathways, "ma_info") <- jsonlite::fromJSON(file, simplifyVector = TRUE)
    mmc_input_counts(pathways, NULL, NULL)
  }
  mm   <- "Mummichog feature population (identification levels)"
  main <- "Main analysis feature population (identification levels)"
  how  <- "Mummichog statistics computed on"

  ic <- input_row(own)
  expect_identical(ic[[mm]], "1, 2, 3, 4, 5")
  expect_identical(ic[[main]], "1, 2")
  expect_match(ic[[how]], "^Mummichog population")

  ic <- input_row(same)
  expect_identical(ic[[mm]], "1, 2")
  expect_identical(ic[[main]], "1, 2")
  expect_match(ic[[how]], "^Main analysis population")

  # One level only, which JSON writes as a bare number.
  ic <- input_row(list(info = list(population = list(levels = 3L))))
  expect_identical(ic[[mm]], "3")

  # A file without a level in its name was analysed too, and is named.
  ic <- input_row(list(info = list(population = list(
    levels = 1:2, source_files = c("Level_1", "Level_2", "extra"),
    unlevelled_files = "extra"))))
  expect_identical(ic[[mm]], "1, 2; files without a level: extra")
  expect_identical(ic[[main]], "1, 2; files without a level: extra")
  expect_identical(metab_population_label(integer(0), c("a", "b")),
                   "files without a level: a, b")

  for (ic in list(input_row(list()), mmc_input_counts(data.frame(pathway = "a"), NULL, NULL))) {
    expect_true(is.na(ic[[mm]]))
    expect_true(is.na(ic[[main]]))
    expect_true(is.na(ic[[how]]))
  }
})


# --- the DAG ------------------------------------------------------------------------------

test_that("every mummichog target reads mummichog's population, never the main one", {
  skip_if_not_installed("targets")
  withr::local_package("targets")
  plan <- pipe_metabolomics("pqn", mummichog_enabled = TRUE)
  plan <- stats::setNames(plan, vapply(plan, function(t) t$settings$name, character(1)))
  deps <- function(name) {
    found <- plan[[name]]$command$deps
    if (length(found) > 0) return(found)
    all.vars(plan[[name]]$command$expr)
  }

  # The population is built from the inputs loaded once, and the main objects.
  expect_true(all(c("metab_pre", "metab_inputs", "config") %in% deps("metab_mummichog_pre")))
  expect_true(all(c("metab_mummichog_pre", "metab_de_res", "metab_inputs") %in%
                    deps("metab_mummichog_de_res")))

  stage <- deps("metab_mummichog_pinned_files")
  expect_true(all(c("metab_mummichog_pre", "metab_mummichog_de_res") %in% stage))
  expect_false(any(c("metab_pre", "metab_de_res") %in% stage))

  sections <- deps("metab_mummichog_sections")
  expect_true(all(c("metab_mummichog_pre", "metab_mummichog_de_res") %in% sections))
  expect_false("metab_pre" %in% sections)

  # The main analysis never reads mummichog's population.
  for (name in c("met_raw", "metab_pre", "metab_de_res", "metab_enrichment_res",
                 "metab_final_results", "metab_clustering_obj", "metab_bundle")) {
    expect_false(any(grepl("^metab_mummichog_(pre|de_res)$", deps(name))), info = name)
  }

  # A disabled stage adds neither target.
  off <- vapply(pipe_metabolomics("pqn"), function(t) t$settings$name, character(1))
  expect_false(any(c("metab_mummichog_pre", "metab_mummichog_de_res") %in% off))
})
