# tests/testthat/test-lipidomics-standard-input.R
#
# The standard lipidomics input (#519, docs/input_data.md): a processed_wide
# table with metadata. Shorthand names are produced outside the pipeline, in
# a Name_Shorthand column; where translation failed the vendor name is kept
# there, and some rows have no shorthand name at all. The table carries
# annotation columns next to the samples, and the metadata says which columns
# are samples.
#
# fixtures/lipidomics_standard/ is synthetic. Its 14 lipids cover:
#   - valid shorthand names (rows 1-10), one of them a repeated Name (row 7);
#   - failed translations that kept the vendor name: one with a Family value
#     that is a vendor token ("ST", a sulfatide in LipidSearch and a sterol in
#     LIPID MAPS shorthand), one without a Family value;
#   - missing shorthand names, with and without a Family value;
#   - text and numeric annotation columns (Formula, m/z, RT [min], Flag, ...);
#   - two pooled QC samples, and three missing intensities.
#
# What these protect: every row is kept with its own identity, no annotation
# column is read as a sample, classes are as resolve_lipid_annotation() has
# always given them and say where they came from (class_source), and the
# annotation columns do not change any number.

.std_fixture <- function(...) testthat::test_path("fixtures", "lipidomics_standard", ...)

# The fixture as a reader would see it, independently of the pipeline.
.std_raw <- function() {
  utils::read.csv(.std_fixture("data.csv"), check.names = FALSE, stringsAsFactors = FALSE,
                  na.strings = "")
}

.std_samples <- c(sprintf("A_%d", 1:4), sprintf("B_%d", 1:4), "Pool_1", "Pool_2")

# The configuration of the standard input, as the config template documents it.
.std_config <- function(dir) {
  list(
    project = list(dir = dir, name = "lipid_standard", analysis_round = "T01"),
    paths   = list(raw = ".", out = "outputs"),
    params  = list(seed = 1),
    modes   = list(lipidomics = list(
      input = list(format = "processed_wide", sheet = "Sheet1", has_group_row = FALSE),
      files = list(data = "lipidomics/data.csv", metadata = "lipidomics/metadata.csv"),
      id_columns = list(name_col = "Name"),
      normalization = list(sample_norm = "sum", transform = "log2", scaling = "auto",
                           pseudocount = 1, na_policy = "min_half"),
      sample_filter = list(enabled = FALSE),
      effects = list(samples = "sample_id", color = "condition"),
      de = list(method = "limma", condition_column = "condition",
                contrasts = list("B - A"), p_cutoff = 0.05, linear_fc_cutoff = 1.5),
      clustering = list(enabled = FALSE)
    ))
  )
}

# Copy the fixture (or another table, with the fixture metadata or another
# one) to a project folder and run it the way the lipid_pre and lipid_pre_bio
# targets do. `sample_map` (origin_id -> SampleID) is written and configured as
# files$sample_map; `de` is merged into the de block.
.std_run <- function(data_df = NULL, env = parent.frame(), sample_map = NULL,
                     meta_df = NULL, de = NULL) {
  dir <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(dir, "lipidomics"))
  data_path <- file.path(dir, "lipidomics", "data.csv")
  if (is.null(data_df)) {
    file.copy(.std_fixture("data.csv"), data_path)
  } else {
    utils::write.csv(data_df, data_path, row.names = FALSE, na = "")
  }
  meta_path <- file.path(dir, "lipidomics", "metadata.csv")
  if (is.null(meta_df)) {
    file.copy(.std_fixture("metadata.csv"), meta_path)
  } else {
    utils::write.csv(meta_df, meta_path, row.names = FALSE)
  }
  config <- .std_config(dir)
  if (!is.null(sample_map)) {
    utils::write.csv(sample_map, file.path(dir, "lipidomics", "sample_map.csv"),
                     row.names = FALSE)
    lcfg <- config$modes$lipidomics
    lcfg$files$sample_map    <- "lipidomics/sample_map.csv"
    lcfg$id_columns$map_from <- "origin_id"
    lcfg$id_columns$map_to   <- "SampleID"
    config$modes$lipidomics  <- lcfg
  }
  if (!is.null(de)) {
    config$modes$lipidomics$de <- utils::modifyList(config$modes$lipidomics$de, de)
  }
  pre <- suppressMessages(preprocess_lipidomics(load_lipidomics_inputs(config), config))
  pre$row_data <- annotate_lipid_row_data(pre$row_data)
  list(dir = dir, config = config, pre = pre,
       pre_bio = suppressMessages(lipid_biological_pre(pre, config)))
}

test_that("the standard configuration is valid", {
  expect_true(validate_lipidomics_config(.std_config(tempdir())$modes$lipidomics))
})

test_that("every row is read, with its own identity, and only metadata samples are samples", {
  raw <- .std_raw()
  s   <- .std_run()
  rd  <- s$pre$row_data

  # No row lost, none merged: a repeated Name is two features.
  expect_identical(nrow(s$pre$expr_raw), nrow(raw))
  expect_identical(rd$feature_id, make.unique(raw$Name, sep = "_"))
  expect_identical(rd$feature_id[c(1, 7)], c("PC(16:0_18:1)", "PC(16:0_18:1)_1"))
  expect_false(anyNA(rd$feature_id))
  expect_identical(anyDuplicated(rd$feature_id), 0L)

  # The samples are the metadata's, and the intensities are the table's.
  expect_identical(colnames(s$pre$expr_raw), .std_samples)
  intensities <- as.matrix(raw[, .std_samples])
  storage.mode(intensities) <- "double"
  expect_equal(unname(s$pre$expr_raw), unname(intensities))

  # Every other column is an annotation, kept with its values; none is a sample.
  annotation_cols <- setdiff(colnames(raw), c(.std_samples, "Name"))
  expect_true(all(annotation_cols %in% colnames(rd)))
  expect_false(any(annotation_cols %in% colnames(s$pre$expr_raw)))
  expect_equal(rd$`m/z`, raw$`m/z`)
  expect_equal(rd$`RT [min]`, raw$`RT [min]`)
  expect_identical(rd$Flag, raw$Flag)
  # Name becomes the display column; the input Name is kept as original_name.
  expect_identical(rd$original_name, raw$Name)

  # The pools stay for QC and out of the analysis; every lipid stays in both.
  expect_identical(colnames(s$pre_bio$expr_raw), .std_samples[1:8])
  expect_identical(rownames(s$pre_bio$expr_work), rd$feature_id)
})

test_that("failed and missing translations keep their rows and their supplied classes", {
  raw <- .std_raw()
  rd  <- .std_run()$pre$row_data

  expect_identical(rd$shorthand_name, raw$Name_Shorthand)
  expect_identical(sum(is.na(rd$shorthand_name)), 2L)

  # The classes resolve_lipid_annotation() gives: the shorthand class token,
  # else the Family value, else the name itself, else Unknown.
  expect_identical(rd$lipid_class,
                   c("PC", "PE", "TG", "SM", "Cer", "LPC", "PC", "PC", "PE", "TG",
                     "ST", "Co(Q10)", "AcCa", "Unknown"))
  expect_identical(rd$class_source,
                   c(rep("shorthand name", 10),
                     "Family column, as supplied",
                     "name without class prefix, used as its own class",
                     "Family column, as supplied",
                     "none (no name, no Family value): Unknown"))

  # A supplied class is still looked up in the class dictionary, as before; a
  # vendor token that is also a LIPID MAPS class gets that class's names.
  # class_source is what tells such a row apart.
  dict <- lipid_class_dictionary()
  expect_identical(rd$lipid_category[11], dict$category[dict$abbreviation == "ST"])

  # A row without a shorthand name is shown under its input name.
  expect_identical(rd$display_name[13:14], format_lipid_display_name(raw$Name[13:14]))

  # No chain is read from a vendor name or a missing one.
  ann    <- lipid_annotation(rd)
  status <- attr(lipid_chain_table(ann), "coverage")$chain_status
  expect_identical(status[11:14], rep("not LIPID MAPS shorthand", 4))
  expect_true(all(is.na(rd$bond_type[13:14])))
})

test_that("an entirely untranslated table keeps the classes the input parser gave", {
  # No name in shorthand form: resolve_lipid_annotation() does not use Family
  # then, and keeps the processed_wide parser's class (the class token of Name,
  # as no ClassKey column is present). Documented in docs/input_data.md.
  raw <- .std_raw()
  raw$Name_Shorthand <- NA_character_
  rd <- .std_run(raw)$pre$row_data
  expect_identical(nrow(rd), nrow(raw))
  expect_identical(rd$lipid_class, parse_lipid_class(raw$Name))
  expect_identical(unique(rd$class_source), "input table, no shorthand names")
})

test_that("differential and class analyses keep every lipid and report the class source", {
  skip_if_not_installed("limma")
  skip_if_not_installed("ggplot2")
  s   <- .std_run()
  out <- withr::local_tempdir()
  de  <- suppressMessages(run_lipidomics_de(s$pre_bio, s$config))
  expect_identical(de$summary_df$feature_id, s$pre$row_data$feature_id)

  cls <- suppressMessages(mod_lipidomics_class_analysis(s$pre_bio, de, s$config, out))
  # Every lipid is in a class total, the supplied and Unknown ones included.
  expect_true(all(c("ST", "Co(Q10)", "AcCa", "Unknown") %in% rownames(cls$abundance$totals)))
  expect_equal(colSums(cls$abundance$totals),
               colSums(s$pre_bio$expr_norm_lin, na.rm = TRUE))

  by_source <- stats::setNames(cls$coverage$by_class_source$n_lipids,
                               cls$coverage$by_class_source$class_source)
  expect_identical(as.integer(by_source[["shorthand name"]]), 10L)
  expect_identical(as.integer(by_source[["Family column, as supplied"]]), 2L)
  coverage_tsv <- utils::read.delim(
    cls$files[basename(cls$files) == "lipid_chain_coverage.tsv"], check.names = FALSE)
  expect_identical(coverage_tsv$class_source, s$pre$row_data$class_source)
})

test_that("the annotation columns change no number", {
  skip_if_not_installed("limma")
  raw <- .std_raw()
  with_annotations <- .std_run()
  bare             <- .std_run(raw[, c("Name", .std_samples)])

  for (m in c("expr_raw", "expr_filt", "expr_norm_lin", "expr_log", "expr_work")) {
    expect_equal(with_annotations$pre_bio[[m]], bare$pre_bio[[m]], info = m)
  }
  de_with <- suppressMessages(run_lipidomics_de(with_annotations$pre_bio, with_annotations$config))
  de_bare <- suppressMessages(run_lipidomics_de(bare$pre_bio, bare$config))
  expect_equal(de_with$summary_df, de_bare$summary_df)
  expect_equal(de_with$de_tables, de_bare$de_tables, ignore_attr = TRUE)
})


# ---- optional sample map (files$sample_map) ---------------------------------
#
# The data file names its samples by instrument run; the map renames them to
# the metadata's sample IDs. The pools get run names that do not start with
# "Pool", so pool capture (pool_matrix) cannot rely on the raw names. The map
# lists one sample that is not in the data, in its own order.
#
# What these protect: a mapped table gives exactly the run of the same table
# written with the mapped IDs -- matrices, metadata, pools, the biological view,
# paired DE and the Shiny payload; without a map nothing changes; and a map
# that cannot be applied stops instead of dropping samples.

.std_run_names <- sprintf("run_%02d", seq_along(.std_samples))

.std_sample_map <- function() {
  map <- data.frame(origin_id = c(.std_run_names, "run_99"),
                    SampleID  = c(.std_samples, "C_1"), stringsAsFactors = FALSE)
  map[rev(seq_len(nrow(map))), ]
}

# The fixture with its sample columns named by run.
.std_raw_by_run <- function() {
  raw <- .std_raw()
  colnames(raw)[match(.std_samples, colnames(raw))] <- .std_run_names
  raw
}

# The fixture metadata with a subject column: A_i and B_i come from subject i.
.std_paired_meta <- function() {
  meta <- utils::read.csv(.std_fixture("metadata.csv"), stringsAsFactors = FALSE)
  meta$subject <- ifelse(meta$condition %in% c("A", "B"),
                         paste0("S", sub("^[AB]_", "", meta$sample_id)), meta$sample_id)
  meta
}

test_that("a sample map renames the samples before metadata alignment and changes no number", {
  ref    <- .std_run(.std_raw())
  mapped <- .std_run(.std_raw_by_run(), sample_map = .std_sample_map())

  expect_true(validate_lipidomics_config(mapped$config$modes$lipidomics))
  expect_identical(colnames(mapped$pre$expr_raw), .std_samples)
  for (m in c("expr_raw", "expr_filt", "expr_norm_lin", "expr_log", "expr_work")) {
    expect_equal(mapped$pre[[m]], ref$pre[[m]], info = m)
    expect_equal(mapped$pre_bio[[m]], ref$pre_bio[[m]], info = m)
  }
  expect_equal(mapped$pre$meta, ref$pre$meta)
  expect_equal(mapped$pre_bio$meta, ref$pre_bio$meta)
  expect_equal(mapped$pre$row_data, ref$pre$row_data)
  # The pool CV matrix holds the pools under their mapped IDs.
  expect_identical(colnames(mapped$pre$pool_matrix), c("Pool_1", "Pool_2"))
  expect_equal(mapped$pre$pool_matrix, ref$pre$pool_matrix)
  expect_identical(mapped$pre_bio$info$technical_samples, c("Pool_1", "Pool_2"))
})

test_that("paired DE and the Shiny payload carry the mapped sample IDs", {
  skip_if_not_installed("limma")
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("pheatmap")
  quiet <- function(expr) suppressWarnings(suppressMessages(expr))
  paired <- list(paired = TRUE, pairing_col = "subject")
  ref    <- .std_run(.std_raw(), meta_df = .std_paired_meta(), de = paired)
  mapped <- .std_run(.std_raw_by_run(), sample_map = .std_sample_map(),
                     meta_df = .std_paired_meta(), de = paired)

  de_ref    <- quiet(run_lipidomics_de(ref$pre_bio, ref$config))
  de_mapped <- quiet(run_lipidomics_de(mapped$pre_bio, mapped$config))
  expect_equal(de_mapped$summary_df, de_ref$summary_df)
  expect_equal(de_mapped$de_tables, de_ref$de_tables, ignore_attr = TRUE)

  mapped$config$modes$lipidomics$qc <- list(thresholds = list(min_samples_for_pca3d = 100))
  qc <- quiet(mod_lipidomics_shiny_qc(mapped$pre, mapped$pre_bio, mapped$config))
  expect_identical(rownames(qc$all_samples$sample_meta), .std_samples)
  expect_identical(qc$all_samples$sample_meta$analysed, rep(c(TRUE, FALSE), c(8, 2)))

  payload <- quiet(build_shiny_payload_lipidomics(
    pre = mapped$pre_bio, de_res = de_mapped, qc_views = qc, config = mapped$config))
  expect_identical(rownames(payload$sample_meta), .std_samples[1:8])
  expect_identical(colnames(payload$expr_norm), .std_samples[1:8])
  expect_identical(colnames(payload$expr_raw), .std_samples[1:8])
})

test_that("without a sample map the data columns are read as they are", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "lipidomics"))
  file.copy(.std_fixture("data.csv"), file.path(dir, "lipidomics", "data.csv"))
  file.copy(.std_fixture("metadata.csv"), file.path(dir, "lipidomics", "metadata.csv"))
  config <- .std_config(dir)

  msgs <- character(0)
  inputs <- withCallingHandlers(
    load_lipidomics_inputs(config),
    message = function(m) { msgs <<- c(msgs, conditionMessage(m)); invokeRestart("muffleMessage") })
  expect_identical(colnames(inputs$data), colnames(.std_raw()))
  expect_false(any(grepl("sample map", msgs)))

  # map_from / map_to are not needed, and are ignored, without files$sample_map.
  lcfg <- config$modes$lipidomics
  expect_true(validate_lipidomics_config(lcfg))
  lcfg$id_columns$map_from <- "origin_id"
  expect_true(validate_lipidomics_config(lcfg))
  config$modes$lipidomics <- lcfg
  expect_identical(colnames(suppressMessages(load_lipidomics_inputs(config))$data),
                   colnames(.std_raw()))
})

test_that("QC samples mapped to IDs not starting with Pool are set aside by their metadata", {
  # Mapped QC IDs like "11.Pool1": the sample-ID rule (^qc / ^pool) does not
  # see them, so the metadata alone must classify them -- by a QC condition
  # value, or by an is_QC flag with a condition that carries no QC token.
  qc_ids  <- c("11.Pool1", "12.Pool2")
  map     <- .std_sample_map()
  map$SampleID[match(c("Pool_1", "Pool_2"), map$SampleID)] <- qc_ids
  ref     <- .std_run(.std_raw())
  ref_meta <- utils::read.csv(.std_fixture("metadata.csv"), stringsAsFactors = FALSE)

  by_condition <- ref_meta
  by_condition$sample_id[match(c("Pool_1", "Pool_2"), ref_meta$sample_id)] <- qc_ids
  by_flag <- by_condition
  by_flag$is_QC <- by_flag$condition == "Pool"
  by_flag$condition[by_flag$is_QC] <- "Reference"

  for (meta_df in list(by_condition, by_flag)) {
    s <- .std_run(.std_raw_by_run(), sample_map = map, meta_df = meta_df)
    expect_identical(colnames(s$pre$expr_raw), c(.std_samples[1:8], qc_ids))
    expect_identical(lipid_is_biological(s$pre$meta, s$config$modes$lipidomics),
                     rep(c(TRUE, FALSE), c(8, 2)))
    expect_identical(s$pre_bio$info$technical_samples, qc_ids)
    expect_identical(colnames(s$pre_bio$expr_work), .std_samples[1:8])
    # Pool capture keeps the pools under their mapped IDs: the pool CV is that
    # of the run with "Pool_*" IDs.
    expect_identical(colnames(s$pre$pool_matrix), qc_ids)
    expect_equal(unname(s$pre$pool_matrix), unname(ref$pre$pool_matrix))
    expect_false(is.null(compute_pool_cv(s$pre$pool_matrix)))
    expect_equal(compute_pool_cv(s$pre$pool_matrix)$per_feature,
                 compute_pool_cv(ref$pre$pool_matrix)$per_feature)
    expect_equal(s$pre_bio$meta[, c("sample_id", "condition")],
                 ref$pre_bio$meta[, c("sample_id", "condition")])
    # The biological analysis is that of the run with "Pool_*" IDs.
    for (m in c("expr_filt", "expr_norm_lin", "expr_log", "expr_work")) {
      expect_equal(s$pre_bio[[m]], ref$pre_bio[[m]], info = m)
    }
    expect_equal(s$pre_bio$row_data, ref$pre_bio$row_data)
  }
})

test_that("lipid_is_pool: name rule without a sample map, pooled QC only with one", {
  meta <- data.frame(
    sample_id = c("A_1", "Pool_1", "11.Pool1", "15.Pool5", "12.QC2", "13.Ref",
                  "Blank_1", "14.PoolBlk", "Liverpool_1"),
    condition = c("A", "Pool", "Pool", "Reference", "QC", "Reference",
                  "Blank", "Reference", "A"),
    is_QC     = c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE),
    is_blank  = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE),
    stringsAsFactors = FALSE)
  cfg <- list(effects = list(samples = "sample_id", color = "condition"))

  # Without a sample map: only IDs starting with "Pool", as before.
  expect_identical(lipid_is_pool(meta$sample_id, meta, cfg),
                   c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE))

  # With one: technical samples named a pool by their ID or condition. Not a
  # QC sample without "pool" (12.QC2, 13.Ref), not a blank, not a biological
  # sample whose ID happens to contain "pool".
  cfg$files$sample_map <- "lipidomics/sample_map.csv"
  expect_identical(lipid_is_pool(meta$sample_id, meta, cfg),
                   c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE))

  # The same read from qc$qc_flag_column, with a condition that says nothing.
  meta2 <- data.frame(
    sample_id = c("A_1", "S2", "S3", "S4", "S5", "S6"),
    condition = "A",
    kind      = c("bio", "pool", "pooled_qc", "qc", "blank", "pool_blank"),
    stringsAsFactors = FALSE)
  cfg$qc$qc_flag_column <- "kind"
  expect_identical(lipid_is_pool(meta2$sample_id, meta2, cfg),
                   c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
})

test_that("without a sample map pool capture is unchanged", {
  s <- .std_run()
  expect_identical(colnames(s$pre$pool_matrix), c("Pool_1", "Pool_2"))
  expect_equal(s$pre$pool_matrix, s$pre$expr_raw[, c("Pool_1", "Pool_2")])

  # A QC sample flagged in the metadata but not named "Pool..." is not a pool.
  meta <- utils::read.csv(.std_fixture("metadata.csv"), stringsAsFactors = FALSE)
  meta$is_QC <- meta$sample_id == "A_1"
  flagged <- .std_run(meta_df = meta)
  expect_identical(colnames(flagged$pre$pool_matrix), c("Pool_1", "Pool_2"))
})

test_that("LipidSearch keeps mapped pools for the pool CV when exclude_patterns drops them", {
  # Pools mapped to "11.Pool1" / "12.Pool2" and an exclude_patterns entry that
  # removes them from the analysis: the parser's pool snapshot, taken before
  # the exclusion, must still hold them. Synthetic values.
  .lipidsearch_run <- function(sample_names, sample_map = NULL) {
    dir <- withr::local_tempdir(.local_envir = parent.frame())
    dir.create(file.path(dir, "lipidomics"))
    data_df <- data.frame(Molecule = c("PC 34:1", "PE 36:2", "TG 52:3"),
                          ClassKey = c("PC", "PE", "TG"), check.names = FALSE)
    vals <- matrix(seq(10, by = 3, length.out = 3 * length(sample_names)), nrow = 3,
                   dimnames = list(NULL, sample_names))
    utils::write.csv(cbind(data_df, vals), file.path(dir, "lipidomics", "data.csv"),
                     row.names = FALSE)
    utils::write.csv(data.frame(sample_id = c("A_1", "A_2", "B_1", "B_2", "11.Pool1", "12.Pool2"),
                                condition = c("A", "A", "B", "B", "Reference", "Reference"),
                                is_QC     = rep(c(FALSE, TRUE), c(4, 2))),
                     file.path(dir, "lipidomics", "metadata.csv"), row.names = FALSE)
    files <- list(data = "lipidomics/data.csv", metadata = "lipidomics/metadata.csv")
    id_columns <- list()
    if (!is.null(sample_map)) {
      utils::write.csv(sample_map, file.path(dir, "lipidomics", "sample_map.csv"),
                       row.names = FALSE)
      files$sample_map <- "lipidomics/sample_map.csv"
      id_columns <- list(map_from = "origin_id", map_to = "SampleID")
    }
    config <- list(project = list(dir = dir, name = "lipidsearch_pools", analysis_round = "T01"),
                   paths = list(raw = ".", out = "outputs"),
                   modes = list(lipidomics = list(
                     input = list(format = "lipidsearch"), files = files,
                     id_columns = id_columns,
                     sample_filter = list(enabled = FALSE, exclude_patterns = list("pool")),
                     effects = list(samples = "sample_id", color = "condition"))))
    inputs <- suppressMessages(load_lipidomics_inputs(config))
    parse_lipidsearch(inputs$data, config$modes$lipidomics, inputs$metadata)
  }

  runs <- sprintf("run_%02d", 1:6)
  mapped <- .lipidsearch_run(runs, data.frame(
    origin_id = runs, SampleID = c("A_1", "A_2", "B_1", "B_2", "11.Pool1", "12.Pool2")))
  expect_identical(colnames(mapped$expr_raw), c("A_1", "A_2", "B_1", "B_2"))
  expect_identical(colnames(mapped$pool_matrix), c("11.Pool1", "12.Pool2"))
  expect_false(is.null(compute_pool_cv(mapped$pool_matrix)))

  # Without a sample map the snapshot is the "Pool..." name rule, as before:
  # the pools are not in the metadata under these names, and are still kept.
  unmapped <- .lipidsearch_run(c("A_1", "A_2", "B_1", "B_2", "Pool_1", "Pool_2"))
  expect_identical(colnames(unmapped$expr_raw), c("A_1", "A_2", "B_1", "B_2"))
  expect_identical(colnames(unmapped$pool_matrix), c("Pool_1", "Pool_2"))
  expect_equal(unname(unmapped$pool_matrix), unname(mapped$pool_matrix))
})

test_that("metadata built from a group row takes the mapped sample IDs", {
  dir <- withr::local_tempdir()
  dir.create(file.path(dir, "lipidomics"))
  writeLines(c("Metabolite,run_01,run_02,run_03,run_04",
               "Label,A,A,B,B",
               "PC 34:1,10,11,20,21",
               "PE 36:2,5,6,7,8"),
             file.path(dir, "lipidomics", "data.csv"))
  utils::write.csv(data.frame(origin_id = sprintf("run_%02d", 1:4),
                              SampleID  = c("A_1", "A_2", "B_1", "B_2")),
                   file.path(dir, "lipidomics", "sample_map.csv"), row.names = FALSE)
  config <- list(project = list(dir = dir, name = "lipid_group_row", analysis_round = "T01"),
                 paths = list(raw = ".", out = "outputs"),
                 modes = list(lipidomics = list(
                   input = list(format = "translated_csv", has_group_row = TRUE),
                   files = list(data = "lipidomics/data.csv",
                                sample_map = "lipidomics/sample_map.csv"),
                   id_columns = list(name_col = "Metabolite",
                                     map_from = "origin_id", map_to = "SampleID"),
                   effects = list(samples = "sample_id", color = "condition"))))

  inputs <- suppressMessages(load_lipidomics_inputs(config))
  expect_identical(colnames(inputs$data), c("Metabolite", "A_1", "A_2", "B_1", "B_2"))
  expect_identical(inputs$metadata$sample_id, c("A_1", "A_2", "B_1", "B_2"))
  expect_identical(inputs$metadata$condition, c("A", "A", "B", "B"))
})

test_that("files$sample_map without map_from / map_to is refused", {
  lcfg <- .std_config(tempdir())$modes$lipidomics
  lcfg$files$sample_map <- "lipidomics/sample_map.csv"
  expect_error(validate_lipidomics_config(lcfg), "map_from and id_columns\\$map_to are required")
  lcfg$id_columns$map_from <- "origin_id"
  expect_error(validate_lipidomics_config(lcfg), "map_from and id_columns\\$map_to are required")
})

test_that("apply_lipid_sample_map renames only the mapped columns and stops on a bad map", {
  id_cfg <- list(map_from = "origin_id", map_to = "SampleID")
  df <- data.frame(Name = c("PC 34:1", "PE 36:2"), `m/z` = c(760.6, 744.6),
                   r1 = c(1, 2), r2 = c(3, 4), r3 = c(5, 6), check.names = FALSE)
  map <- data.frame(origin_id = c("r2", "r1", "r3"), SampleID = c("S2", "S1", "S3"))

  expect_no_warning(out <- suppressMessages(apply_lipid_sample_map(df, map, id_cfg)))
  expect_identical(colnames(out), c("Name", "m/z", "S1", "S2", "S3"))
  expect_identical(unname(as.matrix(out[, 3:5])), unname(as.matrix(df[, 3:5])))

  # A sample the map leaves out keeps its raw name.
  partial <- suppressMessages(apply_lipid_sample_map(df, map[1:2, ], id_cfg))
  expect_identical(colnames(partial), c("Name", "m/z", "S1", "S2", "r3"))

  # Numeric run names are matched as text.
  df_num <- stats::setNames(df, c("Name", "m/z", "101", "102", "103"))
  map_num <- data.frame(origin_id = c(101, 102, 103), SampleID = c("S1", "S2", "S3"))
  expect_identical(colnames(suppressMessages(apply_lipid_sample_map(df_num, map_num, id_cfg)))[3:5],
                   c("S1", "S2", "S3"))

  expect_error(apply_lipid_sample_map(df, map, list(map_from = "origin_id")),
               "map_from and id_columns\\$map_to are required")
  expect_error(apply_lipid_sample_map(df, map, list(map_from = "raw", map_to = "SampleID")),
               "missing columns: raw")
  expect_error(apply_lipid_sample_map(df, data.frame(origin_id = "x", SampleID = "S1"), id_cfg),
               "no column of the data table is listed")
  expect_error(apply_lipid_sample_map(df, transform(map, SampleID = c("S1", "S1", "S3")), id_cfg),
               "occur more than once: S1")
  expect_error(apply_lipid_sample_map(df, transform(map, SampleID = c("S2", "Name", "S3")), id_cfg),
               "occur more than once: Name")
})
