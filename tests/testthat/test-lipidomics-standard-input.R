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

# Copy the fixture (or another table, with the fixture metadata) to a
# project folder and run it the way the lipid_pre and lipid_pre_bio targets do.
.std_run <- function(data_df = NULL, env = parent.frame()) {
  dir <- withr::local_tempdir(.local_envir = env)
  dir.create(file.path(dir, "lipidomics"))
  data_path <- file.path(dir, "lipidomics", "data.csv")
  if (is.null(data_df)) {
    file.copy(.std_fixture("data.csv"), data_path)
  } else {
    utils::write.csv(data_df, data_path, row.names = FALSE, na = "")
  }
  file.copy(.std_fixture("metadata.csv"), file.path(dir, "lipidomics", "metadata.csv"))
  config <- .std_config(dir)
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
