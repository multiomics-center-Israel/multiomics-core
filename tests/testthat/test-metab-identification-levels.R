# tests/testthat/test-metab-identification-levels.R
#
# Identification-level (Schymanski 1-5) restriction:
#   - annotate_identification_level() parses a Level column into
#     row_data$identification_level;
#   - filter_by_level() keeps the requested levels and is a no-op for
#     NULL / "all" / data without levels;
#   - run_metabolomics_de(feature_subset =) is a separate fit over those
#     features only (its own BH correction);
#   - map_compounds_for_enrichment(levels =) restricts features and background;
#   - subset_pre_by_features() restricts every feature matrix.
# All data are synthetic and seeded.

test_that("annotate_identification_level() parses common level formats", {
  rd <- data.frame(feature_id = paste0("f", 1:7),
                   Level = c("1", "2", "Level 3", "2b", "L4", "", "7"),
                   stringsAsFactors = FALSE)
  out <- suppressMessages(annotate_identification_level(rd, list()))
  expect_identical(out$identification_level, c(1L, 2L, 3L, 2L, 4L, NA, NA))

  # explicit column name
  rd2 <- data.frame(feature_id = "a", conf = "1", stringsAsFactors = FALSE)
  expect_identical(suppressMessages(
    annotate_identification_level(rd2, list(level_col = "conf")))$identification_level, 1L)
  # no level column: unchanged
  rd3 <- data.frame(feature_id = "a", Name = "x", stringsAsFactors = FALSE)
  expect_identical(annotate_identification_level(rd3, list()), rd3)
  # an existing identification_level is kept as is
  rd4 <- data.frame(feature_id = "a", identification_level = 5L, Level = "1")
  expect_identical(annotate_identification_level(rd4, list())$identification_level, 5L)
})

test_that("filter_by_level() keeps the requested levels, or everything", {
  rd <- data.frame(feature_id = paste0("f", 1:5),
                   identification_level = c(1L, 2L, 3L, NA, 5L))
  ids <- paste0("f", 5:1)
  expect_identical(filter_by_level(rd, ids, c(1, 2)), c("f2", "f1"))
  expect_identical(filter_by_level(rd, ids, list(1, 2)), c("f2", "f1"))
  expect_identical(filter_by_level(rd, ids, "all"), ids)
  expect_identical(filter_by_level(rd, ids, NULL), ids)
  expect_identical(filter_by_level(rd["feature_id"], ids, c(1, 2)), ids)
  expect_false(metab_levels_restricted("all"))
  expect_false(metab_levels_restricted(NULL))
  expect_true(metab_levels_restricted(c(1, 2)))
})

.lvl_fixture <- function() {
  groups <- rep(c("A", "B"), each = 5)
  ids    <- sprintf("S%02d", 1:10)
  mat <- withr::with_seed(21, matrix(stats::rnorm(30 * 10, 12, 0.5), nrow = 30))
  dimnames(mat) <- list(sprintf("m%02d", 1:30), ids)
  mat[1:6, groups == "B"] <- mat[1:6, groups == "B"] + 1
  rd <- data.frame(feature_id = rownames(mat), Name = paste0("cpd", 1:30),
                   identification_level = rep(c(1L, 2L, 3L), 10),
                   stringsAsFactors = FALSE)
  list(expr_raw = 2^mat, expr_filt = 2^mat, expr_unscaled = mat, expr_work = mat,
       meta = data.frame(sample_id = ids, grp = groups, stringsAsFactors = FALSE),
       row_data = rd)
}

.lvl_config <- function() {
  list(modes = list(metabolomics = list(
    preprocessing = list(chosen_norm = "pqn", transform = "log2", scaling = "none"),
    effects = list(samples = "sample_id", color = "grp"),
    de      = list(method = "limma", condition_column = "grp",
                   p_cutoff = 0.05, linear_fc_cutoff = 1.5),
    identification_levels = list(de_levels = c(1, 2), enrichment_levels = c(1, 2))
  )))
}

test_that("a feature_subset gives a separate DE fit over those features only", {
  pre <- .lvl_fixture()
  ctr <- data.frame(Factor = "grp", Numerator = "B", Denominator = "A",
                    Contrast_name = "B_vs_A", stringsAsFactors = FALSE)
  keep <- filter_by_level(pre$row_data, rownames(pre$expr_work), c(1, 2))
  full <- suppressMessages(run_metabolomics_de(pre, .lvl_config(), ctr))
  sub  <- suppressMessages(run_metabolomics_de(pre, .lvl_config(), ctr,
                                               feature_subset = keep))
  expect_identical(sub$summary_df$feature_id, keep)
  expect_identical(nrow(full$summary_df), 30L)
  # Own BH correction: adjusted p over 20 features, not 30.
  tbl <- sub$de_tables$B_vs_A
  expect_equal(tbl$adj.P.Val, stats::p.adjust(tbl$P.Value, "BH"))
  expect_error(suppressMessages(run_metabolomics_de(pre, .lvl_config(), ctr,
                                                    feature_subset = "nope")),
               "matched none")
})

test_that("map_compounds_for_enrichment(levels =) restricts features and background", {
  pre <- .lvl_fixture()
  all_map <- suppressWarnings(suppressMessages(
    map_compounds_for_enrichment(pre$row_data, pre$expr_raw)))
  l12_map <- suppressWarnings(suppressMessages(
    map_compounds_for_enrichment(pre$row_data, pre$expr_raw, levels = c(1, 2))))
  expect_lt(nrow(l12_map$expr_mapped), nrow(all_map$expr_mapped) + 1)
  lvl3 <- pre$row_data$Name[pre$row_data$identification_level == 3]
  expect_length(intersect(l12_map$compound_names, lvl3), 0)
  expect_true(length(intersect(all_map$compound_names, lvl3)) > 0)
})

test_that("subset_pre_by_features() restricts every feature matrix and row_data", {
  pre  <- .lvl_fixture()
  keep <- c("m01", "m05", "m09")
  sub  <- subset_pre_by_features(pre, keep)
  for (nm in c("expr_raw", "expr_filt", "expr_unscaled", "expr_work")) {
    expect_identical(rownames(sub[[nm]]), keep, info = nm)
    expect_identical(colnames(sub[[nm]]), colnames(pre[[nm]]), info = nm)
  }
  expect_identical(sub$row_data$feature_id, keep)
  expect_identical(sub$meta, pre$meta)
  expect_identical(subset_pre_by_features(pre, NULL), pre)
})
