# tests/testthat/test-mummichog-evidence.R
#
# Unit tests for the shared pieces of the mummichog supporting-evidence layer
# (06f): the metabolic-model pathway loader, the schema-adaptive annotation
# normaliser, the annotation-agreement rules and the EC roll-up, plus the
# grouping of the stage's files by contrast (06c) and the evidence exports
# (06e). The R engine's evidence itself is tested end to end in
# test-mummichog-ma-evidence.R.
#
# All fixtures are SYNTHETIC. The compound ids are real KEGG accessions only so
# that the ID-comparison path is exercised realistically; the pathway membership
# below is invented for the test and is not a biological claim.

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

# A minimal Azimuth-format metabolic model, the shape model_ref / model_json
# publish. Pathways are derived from their reactions' reactants + products,
# exactly as mummichog's json_convert_azmuth_mummichog() does.
#
#   Purine metabolism      : C00020 (AMP), C00362 (dGMP), C01367 (3'-AMP)
#   Fatty acid degradation : C00020 (AMP), C00186 (L-Lactate)
#   Glycolysis             : C00031 (D-Glucose), C00095 (D-Fructose)
# A minimal Azimuth-format metabolic model, the shape model_ref / model_json
# publish. Pathways are derived from their reactions' reactants + products,
# exactly as mummichog's json_convert_azmuth_mummichog() does.
#
#   Purine metabolism      : C00020 (AMP), C00362 (dGMP), C01367 (3'-AMP)
#   Fatty acid degradation : C00020 (AMP), C00186 (L-Lactate)
#   Glycolysis             : C00031 (D-Glucose), C00095 (D-Fructose)
write_model_json <- function(dir) {
  model <- list(
    id = "test_model",
    meta_data = list(version = "test-1"),
    list_of_compounds = list(
      list(id = "C00020", name = "AMP;Adenosine 5'-monophosphate",
           identifiers = list(kegg.compound = "C00020")),
      list(id = "C00362", name = "dGMP",
           identifiers = list(kegg.compound = "C00362")),
      list(id = "C01367", name = "3'-AMP",
           identifiers = list(kegg.compound = "C01367")),
      list(id = "C00031", name = "D-Glucose;Glucose",
           identifiers = list(kegg.compound = "C00031")),
      list(id = "C00186", name = "(S)-Lactate;L-Lactate",
           identifiers = list(kegg.compound = "C00186")),
      list(id = "C00095", name = "D-Fructose",
           identifiers = list(kegg.compound = "C00095"))
    ),
    list_of_reactions = list(
      list(id = "R1", reactants = list("C00020"), products = list("C00362")),
      list(id = "R2", reactants = list("C00020"), products = list("C01367")),
      list(id = "R3", reactants = list("C00020"), products = list("C00186")),
      list(id = "R4", reactants = list("C00031"), products = list("C00095"))
    ),
    list_of_pathways = list(
      list(id = "p1", name = "Purine metabolism",
           list_of_reactions = list("R1", "R2")),
      list(id = "p2", name = "Fatty acid degradation",
           list_of_reactions = list("R3")),
      list(id = "p3", name = "Glycolysis",
           list_of_reactions = list("R4"))
    )
  )
  path <- file.path(dir, "model.json")
  jsonlite::write_json(model, path, auto_unbox = TRUE)
  path
}


# Dataset A: KEGG ids AND MSI identification levels.
#   feat_1  AMP, KEGG C00020, Level 1  -> matches the AMP candidate by ID
#   feat_2  unannotated                -> Not assessed on its own
#   feat_3  D-Glucose, no id, Level 2  -> matches by normalised name
#   feat_4  D-Glucose + KEGG C00031    -> conflicts with the L-Lactate candidate
#   feat_5  unannotated                -> Not assessed
row_data_with_levels <- function() {
  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    feature_id = paste0("feat_", 1:5),
    Name       = c("AMP", NA, "D-glucose", "D-Glucose", NA),
    KEGG       = c("C00020", NA, NA, "C00031", NA),
    identification_level = c(1L, NA, 2L, 1L, NA)
  )
}

# Dataset B: names only — no ids, no level system at all.
row_data_no_levels <- function() {
  data.frame(
    check.names = FALSE, stringsAsFactors = FALSE,
    feature_id = paste0("feat_", 1:5),
    Name       = c("AMP", NA, "D-glucose", "D-Glucose", NA)
  )
}


# ---------------------------------------------------------------------------
# metabolic model loader
# ---------------------------------------------------------------------------

test_that("the Azimuth model loader derives pathway compounds from reactions", {
  dir <- withr::local_tempdir()
  m   <- read_mummichog_model_pathways(write_model_json(dir))

  expect_identical(m$format, "azimuth")
  expect_setequal(names(m$pathways),
                  c("Purine metabolism", "Fatty acid degradation", "Glycolysis"))
  expect_setequal(m$pathways[["Purine metabolism"]],
                  c("C00020", "C00362", "C01367"))
  expect_setequal(m$pathways[["Fatty acid degradation"]], c("C00020", "C00186"))
  expect_identical(unname(m$compound_kegg[["C00020"]]), "C00020")
  expect_match(unname(m$compound_names[["C00020"]]), "^AMP")
})

test_that("the mummichog-2 native model shape is read too", {
  dir <- withr::local_tempdir()
  path <- file.path(dir, "native.json")
  jsonlite::write_json(list(
    metabolic_pathways = list(
      list(id = "x1", name = "Glycolysis", cpds = list("C00031", "C00095"))),
    dict_cpds_def = list(C00031 = "D-Glucose", C00095 = "D-Fructose")
  ), path, auto_unbox = TRUE)

  m <- read_mummichog_model_pathways(path)
  expect_identical(m$format, "mummichog2")
  expect_setequal(m$pathways[["Glycolysis"]], c("C00031", "C00095"))
  expect_identical(unname(m$compound_names[["C00031"]]), "D-Glucose")
  expect_identical(m$pathway_ids, c(Glycolysis = "x1"))
})

test_that("the model keeps each pathway's id, keyed by its name", {
  dir <- withr::local_tempdir()
  m   <- read_mummichog_model_pathways(write_model_json(dir))
  expect_identical(m$pathway_ids,
                   c("Purine metabolism" = "p1", "Fatty acid degradation" = "p2",
                     "Glycolysis" = "p3"))
})

test_that("a pathway name shared by several ids maps to no id", {
  ids <- .mmc_pathway_id_index(
    c("Glycolysis", "TCA", "Glycolysis", "Urea"),
    list(list(id = "m1"), list(id = "m2"), list(id = "m3"), list()))
  expect_identical(ids, c(Glycolysis = NA_character_, TCA = "m2",
                          Urea = NA_character_))
})

test_that("a malformed model fails loudly rather than degrading silently", {
  dir <- withr::local_tempdir()
  bad <- file.path(dir, "bad.json")
  jsonlite::write_json(list(something_else = 1), bad, auto_unbox = TRUE)

  expect_error(read_mummichog_model_pathways(bad), "neither 'list_of_pathways'")
  expect_error(read_mummichog_model_pathways(file.path(dir, "nope.json")),
               "not found")
})

test_that("a model that cannot be read here reports itself unavailable, not broken", {
  base <- list(modes = list(metabolomics = list(
    enrichment = list(mummichog = list(enabled = TRUE)))))
  # no model configured: there is no built-in one to fall back to
  expect_message(res <- mmc_load_model_pathways(base), "could not resolve")
  expect_null(res)
  # a model_json path that is not a file on this machine
  gone <- base
  gone$modes$metabolomics$enrichment$mummichog$model_json <-
    file.path(withr::local_tempdir(), "absent.json")
  expect_message(res <- mmc_load_model_pathways(gone), "not a readable file")
  expect_null(res)
})


# ---------------------------------------------------------------------------
# schema-adaptive annotation normaliser
# ---------------------------------------------------------------------------

test_that("annotations normalise with an identification-level system", {
  a <- normalize_metab_annotation(row_data_with_levels())

  expect_identical(a$original_annotation_name[1], "AMP")
  expect_identical(a$original_annotation_id[1], "C00020")
  expect_identical(a$original_annotation_id_type[1], "KEGG")
  expect_identical(a$original_annotation_confidence[1], "Level 1")
  expect_identical(a$original_annotation_confidence[3], "Level 2")
  # unannotated feature stays NA everywhere — nothing is inferred
  expect_true(is.na(a$original_annotation_name[2]))
  expect_true(is.na(a$original_annotation_id[2]))
})

test_that("annotations normalise without any level system", {
  a <- normalize_metab_annotation(row_data_no_levels())

  expect_identical(a$original_annotation_name[3], "D-glucose")
  expect_true(all(is.na(a$original_annotation_confidence)))
  expect_true(all(is.na(a$original_annotation_id)))
})

test_that("a textual confidence column is passed through verbatim", {
  rd <- data.frame(feature_id = c("f1", "f2"),
                   Name = c("AMP", "dGMP"),
                   Confidence = c("high (MS2)", "putative"),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$original_annotation_confidence, c("high (MS2)", "putative"))
})

test_that("annotation columns are found regardless of capitalisation", {
  rd <- data.frame(check.names = FALSE, stringsAsFactors = FALSE,
                   feature_id = "f1", metabolite = "AMP", `kegg id` = "C00020",
                   `MSI level` = 2L)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$original_annotation_name, "AMP")
  expect_identical(a$original_annotation_id, "C00020")
  expect_identical(a$original_annotation_confidence, "Level 2")
})

test_that("row_data with no annotation columns yields no usable annotation", {
  rd <- data.frame(feature_id = c("f1", "f2"), `m/z` = c(100, 200),
                   check.names = FALSE, stringsAsFactors = FALSE)
  a  <- normalize_metab_annotation(rd)
  expect_equal(nrow(a), 2L)
  expect_true(all(is.na(a$original_annotation_name)))
  expect_equal(nrow(normalize_metab_annotation(NULL)), 0L)
})

test_that("evidence annotation is unchanged by KEGG column canonicalization", {
  # #384: mod_met_raw() now resolves KEGG_ID / "KEGG ID" / ... into `KEGG`
  # before the evidence layer sees row_data. normalize_metab_annotation() keeps
  # its own per-row coalescing across those names, so it must read the same
  # ids either way. Rows: KEGG only, alias only, agreeing, conflicting, none.
  rd <- data.frame(check.names = FALSE, stringsAsFactors = FALSE,
                   feature_id = paste0("f", 1:5),
                   Name       = c("AMP", "dGMP", "Glucose", "Citrate", NA),
                   KEGG       = c("C00020", NA, "C00031", "C00158", NA),
                   KEGG_ID    = c(NA, "C00362", "C00031", "C00022", NA),
                   `KEGG ID`  = c(NA, NA, NA, NA, "C00041"))

  cleaned <- suppressMessages(clean_kegg_chemspider(rd))
  canon   <- suppressWarnings(suppressMessages(canonicalize_kegg_column(cleaned)))

  before <- normalize_metab_annotation(cleaned)
  after  <- normalize_metab_annotation(canon)
  expect_identical(after, before)
  expect_identical(after$original_annotation_kegg,
                   c("C00020", "C00362", "C00031", "C00158", "C00041"))

  # Alias-only input, where canonicalization renames the column.
  rd_alias <- rd[, c("feature_id", "Name", "KEGG_ID")]
  cleaned_alias <- suppressMessages(clean_kegg_chemspider(rd_alias))
  expect_identical(
    normalize_metab_annotation(
      suppressMessages(canonicalize_kegg_column(cleaned_alias))),
    normalize_metab_annotation(cleaned_alias))
})


# ---------------------------------------------------------------------------
# annotation agreement rules
# ---------------------------------------------------------------------------

test_that("agreement matches on KEGG compound id when both sides have one", {
  expect_identical(
    mmc_annotation_agreement("C00020", "AMP",
                             candidate_ids = "C00020",
                             candidate_kegg = "C00020",
                             candidate_names = "AMP"),
    "Match")
})

test_that("agreement matches on a normalised name when ids are unavailable", {
  # different case and punctuation, same compound; no ids on either side
  expect_identical(
    mmc_annotation_agreement(NA_character_, "d-glucose",
                             candidate_ids = "glc",
                             candidate_kegg = NA_character_,
                             candidate_names = "D-Glucose;Glucose"),
    "Match")
  # synonyms inside the model's ";"-separated name list also count
  expect_identical(
    mmc_annotation_agreement(NA_character_, "Glucose",
                             candidate_ids = "glc",
                             candidate_kegg = NA_character_,
                             candidate_names = "D-Glucose;Glucose"),
    "Match")
})

test_that("agreement reports a conflict for a different metabolite", {
  # comparable KEGG ids that disagree
  expect_identical(
    mmc_annotation_agreement("C00031", "D-Glucose",
                             candidate_ids = "C00186",
                             candidate_kegg = "C00186",
                             candidate_names = "(S)-Lactate;L-Lactate"),
    "Conflict")
  # comparable names that disagree
  expect_identical(
    mmc_annotation_agreement(NA_character_, "D-Glucose",
                             candidate_ids = "lac",
                             candidate_kegg = NA_character_,
                             candidate_names = "L-Lactate"),
    "Conflict")
})

test_that("agreement is 'Not assessed' when there is nothing to compare", {
  # no original annotation at all
  expect_identical(
    mmc_annotation_agreement(NA_character_, NA_character_,
                             candidate_ids = "C00020",
                             candidate_kegg = "C00020",
                             candidate_names = "AMP"),
    "Not assessed")
  # an original name but no candidate ids or names to compare against
  expect_identical(
    mmc_annotation_agreement(NA_character_, "AMP",
                             candidate_ids = "x1",
                             candidate_kegg = NA_character_,
                             candidate_names = NA_character_),
    "Not assessed")
  # no candidates at all
  expect_identical(
    mmc_annotation_agreement("C00020", "AMP", character(0), character(0),
                             character(0)),
    "Not assessed")
})

test_that("agreement never matches on mass-like evidence alone", {
  # identical formula/mass is irrelevant: different compound, different name/id
  expect_identical(
    mmc_annotation_agreement("C00031", "D-Glucose",
                             candidate_ids = "C00095",
                             candidate_kegg = "C00095",
                             candidate_names = "D-Fructose"),
    "Conflict")
})


# ---------------------------------------------------------------------------
# agreement roll-up: four states
# ---------------------------------------------------------------------------

test_that("the EC roll-up implements the four-state rule", {
  roll <- .mmc_summarise_agreement

  expect_identical(roll(c("Match", "Match")), "Match")
  expect_identical(roll(c("Conflict", "Conflict")), "Conflict")
  expect_identical(roll(c("Match", "Conflict")), "Mixed")
  expect_identical(roll(c("Conflict", "Match")), "Mixed")
  # a not-assessed feature never overrides assessed evidence
  expect_identical(roll(c("Match", "Not assessed")), "Match")
  expect_identical(roll(c("Conflict", "Not assessed")), "Conflict")
  expect_identical(roll(c("Not assessed", "Not assessed")), "Not assessed")
  expect_identical(roll("Not assessed"), "Not assessed")
  # all three together is still Mixed
  expect_identical(roll(c("Match", "Conflict", "Not assessed")), "Mixed")
})


# ---------------------------------------------------------------------------
# feature ids, annotation columns and identifiers
# ---------------------------------------------------------------------------

test_that("annotations are keyed by the same feature ids the stage sends", {
  # no feature_id column: the stage (05b) sends Metabolite, so must this
  rd <- data.frame(Metabolite = c("m_1", "m_2"), KEGG = c("C00020", NA),
                   stringsAsFactors = FALSE)
  rownames(rd) <- c("r1", "r2")
  a <- normalize_metab_annotation(rd)
  expect_identical(a$feature_id, mmc_feature_ids(rd))
  expect_identical(a$feature_id, c("m_1", "m_2"))
  # neither column: row names, as in the stage
  rd2 <- data.frame(KEGG = "C00020", stringsAsFactors = FALSE)
  rownames(rd2) <- "r1"
  expect_identical(normalize_metab_annotation(rd2)$feature_id, "r1")
})

test_that("a column used as the feature id is not also read as a name", {
  # no feature_id: Metabolite supplies the ids, and here holds opaque ids
  rd <- data.frame(Metabolite = c("m_1", "m_2"), stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$feature_id, c("m_1", "m_2"))
  expect_true(all(is.na(a$original_annotation_name)))
  expect_identical(
    mmc_annotation_agreement(a$original_annotation_kegg[1],
                             a$original_annotation_name[1],
                             candidate_ids = "C00031",
                             candidate_kegg = "C00031",
                             candidate_names = "D-Glucose"),
    "Not assessed")
})

test_that("only the id source column is dropped, not look-alike columns", {
  # Metabolite supplies the ids; a Name column with the same values is a real
  # annotation and is kept
  rd <- data.frame(Metabolite = c("D-Glucose", "AMP"),
                   Name       = c("D-Glucose", "AMP"),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$feature_id, c("D-Glucose", "AMP"))
  expect_identical(a$original_annotation_name, c("D-Glucose", "AMP"))

  # row-name ids: no column supplied them, so a Name equal to them is kept
  rd2 <- data.frame(Name = c("D-Glucose", "AMP"), stringsAsFactors = FALSE)
  rownames(rd2) <- c("D-Glucose", "AMP")
  a2 <- normalize_metab_annotation(rd2)
  expect_identical(a2$feature_id, c("D-Glucose", "AMP"))
  expect_identical(a2$original_annotation_name, c("D-Glucose", "AMP"))
})

test_that("Metabolite is still a name when a separate feature_id exists", {
  rd <- data.frame(feature_id = c("f1", "f2"),
                   Metabolite = c("D-Glucose", "AMP"),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$feature_id, c("f1", "f2"))
  expect_identical(a$original_annotation_name, c("D-Glucose", "AMP"))
})

test_that("annotation columns are combined row by row across levels", {
  # a multi-level row_data is the union of its levels' columns, NA elsewhere
  rd <- data.frame(feature_id = c("a", "b", "c"),
                   Name     = c("AMP", NA, NA),
                   Molecule = c(NA, "D-Glucose", NA),
                   KEGG     = c("C00020", NA, NA),
                   kegg_id  = c(NA, "C00031", NA),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_identical(a$original_annotation_name, c("AMP", "D-Glucose", NA))
  expect_identical(a$original_annotation_kegg, c("C00020", "C00031", NA))
})

test_that("an HMDB-only annotation is compared on its HMDB id", {
  a <- normalize_metab_annotation(
    data.frame(feature_id = "f", HMDB = "HMDB00122", stringsAsFactors = FALSE))
  expect_identical(a$original_annotation_hmdb, "HMDB00122")
  expect_identical(a$original_annotation_id_type, "HMDB")

  # 5-digit annotation vs 7-digit candidate id: same compound
  expect_identical(
    mmc_annotation_agreement(NA_character_, NA_character_,
                             candidate_ids = "HMDB0000122",
                             candidate_kegg = NA_character_,
                             candidate_names = NA_character_,
                             annot_hmdb = "HMDB00122"),
    "Match")
  expect_identical(
    mmc_annotation_agreement(NA_character_, NA_character_,
                             candidate_ids = "HMDB0000190",
                             candidate_kegg = NA_character_,
                             candidate_names = NA_character_,
                             annot_hmdb = "HMDB00122"),
    "Conflict")
})

test_that("HMDB -> KEGG mapping matches legacy and current accession forms", {
  dir <- withr::local_tempdir()
  map <- file.path(dir, "hmdb_kegg.tsv")
  # mapping file in the 7-digit form, annotations in both forms
  writeLines(c("HMDB\tKEGG", "HMDB0000122\tC00031", "HMDB00190\tC00186"), map)
  rd <- data.frame(feature_id = c("a", "b", "c"),
                   HMDB = c("HMDB00122", "HMDB0000190", "HMDB0000999"),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd, mapping_file = map)
  expect_identical(a$original_annotation_kegg, c("C00031", "C00186", NA))
  expect_identical(a$original_annotation_id_type, c("KEGG", "KEGG", "HMDB"))
  # the HMDB column itself is left as annotated
  expect_identical(a$original_annotation_hmdb, rd$HMDB)
})

test_that("missing-name placeholders are unannotated, not a name", {
  rd <- data.frame(feature_id = paste0("f", 1:7),
                   Name = c("", "NA", "na", "N/A", "n/a", "-", "UNKNOWN"),
                   stringsAsFactors = FALSE)
  a <- normalize_metab_annotation(rd)
  expect_true(all(is.na(a$original_annotation_name)))
  # so a named candidate is not reported as a conflict
  expect_identical(
    mmc_annotation_agreement(NA_character_, a$original_annotation_name[4],
                             candidate_ids = "C00031",
                             candidate_kegg = "C00031",
                             candidate_names = "D-Glucose"),
    "Not assessed")
  # a real name that merely contains a placeholder is kept
  rd2 <- data.frame(feature_id = "g", Name = "NAD+", stringsAsFactors = FALSE)
  expect_identical(normalize_metab_annotation(rd2)$original_annotation_name,
                   "NAD+")
})

test_that("a non-matching KEGG candidate does not hide a name match on another", {
  # candidate 1 has a different KEGG id; candidate 2 has no KEGG id but the
  # same name -> the annotation agrees with at least one candidate
  expect_identical(
    mmc_annotation_agreement("C00031", "D-Glucose",
                             candidate_ids = c("C00186", "glc"),
                             candidate_kegg = c("C00186", NA),
                             candidate_names = c("L-Lactate", "D-Glucose")),
    "Match")
  # same shape, but no candidate matches by id or name -> Conflict
  expect_identical(
    mmc_annotation_agreement("C00031", "D-Glucose",
                             candidate_ids = c("C00186", "fru"),
                             candidate_kegg = c("C00186", NA),
                             candidate_names = c("L-Lactate", "D-Fructose")),
    "Conflict")
})


# ---------------------------------------------------------------------------
# evidence built on the R engine's results (helper-mummichog-ma.R fixture)
# ---------------------------------------------------------------------------

# The fixture's evidence, as the section builder makes it.
.ma_evidence <- function(f, annot = f$annot) {
  build_mummichog_ma_pathway_evidence(f$pathways, f$files, f$model, annot,
                                      de_table = f$de, contrast = f$contrast)
}

test_that("the feature table does not re-derive significance", {
  # The mummichog stage owns its p-value cutoff; evidence reports the inputs it
  # received and leaves the significance call to the stage.
  ft <- .ma_evidence(ma_evidence_fixture())$feature_table
  expect_false(any(grepl("signif|cutoff", names(ft), ignore.case = TRUE)))
})

test_that("evidence works with a zero-row annotation table", {
  f  <- ma_evidence_fixture()
  ev <- .ma_evidence(f, annot = normalize_metab_annotation(NULL))
  expect_false(is.null(ev))
  expect_true(all(ev$feature_table$Agreement == "Not assessed"))
  expect_true(all(ev$ec_table$Agreement == "Not assessed"))
})

test_that("group_mummichog_files_by_contrast returns files, keyed by contrast", {
  dir <- withr::local_tempdir()
  f <- ma_evidence_fixture(dir, contrast = "HL_vs_LL")
  readr::write_tsv(data.frame(dir = "HL_vs_LL", contrast = "HL_vs_LL"),
                   file.path(dir, "mummichog_pinned", "contrasts.tsv"))
  files <- list.files(file.path(dir, "mummichog_pinned"), recursive = TRUE,
                      full.names = TRUE)

  grp <- group_mummichog_files_by_contrast(files)
  expect_named(grp, "HL_vs_LL")
  # Files, not parsed tables: the evidence layer needs the matched-feature
  # tables, which the pathway read-back does not carry.
  expect_type(grp[["HL_vs_LL"]], "character")
  # contrasts.tsv is the dir -> label map and sits one level ABOVE the contrast
  # directories, so it belongs to no single contrast: the grouping pattern wants
  # a segment under mummichog_pinned/ followed by another "/", which it cannot
  # match. Everything that IS under the contrast dir has to be here.
  expect_setequal(grp[["HL_vs_LL"]], files[!grepl("/contrasts\\.tsv$", files)])
  expect_false(any(grepl("/contrasts\\.tsv$", grp[["HL_vs_LL"]])))
  expect_true(any(grepl("ma_matched_features\\.tsv$", grp[["HL_vs_LL"]])))

  expect_identical(group_mummichog_files_by_contrast(character(0)), list())
})

test_that("the contrasts.tsv map restores the original contrast label", {
  # The directory token is sanitised; the map carries the real DE label. Only a
  # fixture where the two differ can fail when the map is ignored and the
  # directory name used as the key instead.
  dir <- withr::local_tempdir()
  ma_evidence_fixture(dir, contrast = "contrast_1")
  readr::write_tsv(data.frame(dir = "contrast_1", contrast = "HL vs LL"),
                   file.path(dir, "mummichog_pinned", "contrasts.tsv"))
  files <- list.files(file.path(dir, "mummichog_pinned"), recursive = TRUE,
                      full.names = TRUE)
  expect_named(group_mummichog_files_by_contrast(files), "HL vs LL")

  # Map absent -> the sanitised directory name is the documented fallback.
  unmapped <- files[!grepl("/contrasts\\.tsv$", files)]
  expect_named(group_mummichog_files_by_contrast(unmapped), "contrast_1")
})

test_that("the evidence exports are written as TSV + CSV and read back", {
  ev  <- .ma_evidence(ma_evidence_fixture())
  out <- withr::local_tempdir()
  written <- save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                                    evidence = ev)

  stems <- c("mummichog_evidence_pathways",
             "mummichog_evidence_empirical_compounds",
             "mummichog_evidence_features")
  for (stem in stems) {
    for (ext in c("tsv", "csv")) {
      f <- file.path(out, "mummichog_pinned", paste0(stem, "_HL_vs_LL.", ext))
      expect_true(f %in% written)
      expect_true(file.exists(f))
    }
  }

  # The CSV round-trips to the same number of rows. (The TSV is written without
  # quoting, so a cell holding a newline can break it; sanitising those cells is
  # a separate change and this test deliberately does not assume it.)
  back <- readr::read_csv(
    file.path(out, "mummichog_pinned",
              "mummichog_evidence_empirical_compounds_HL_vs_LL.csv"),
    show_col_types = FALSE, progress = FALSE)
  expect_equal(nrow(back), nrow(ev$ec_table))
})

# The six evidence files of one contrast, as save_mummichog_exports() names them.
.evidence_export_paths <- function(dir, suffix = "_HL_vs_LL") {
  file.path(dir, "mummichog_pinned",
            paste0(rep(c("mummichog_evidence_pathways",
                         "mummichog_evidence_empirical_compounds",
                         "mummichog_evidence_features"), each = 2),
                   suffix, c(".tsv", ".csv")))
}

test_that("a rerun whose evidence is gone takes the stale exports with it", {
  # Driven through the section builder: run two resolves no model, so the
  # section legitimately carries evidence = NULL (with the reason). The HTML
  # then omits the evidence -- and these files, left behind, would be the only
  # thing on disk still claiming the contrast has evidence.
  f   <- ma_evidence_fixture()
  pw  <- list(HL_vs_LL = f$pathways)
  out <- withr::local_tempdir()

  # The section's own table, slug and evidence, as the module passes them. The
  # plot is left out so the test needs no graphics device; the bubble export is
  # covered in test-mummichog-plots.R and is not what this is about.
  export_section <- function(s) {
    save_mummichog_exports(NULL, s$table, out, contrast_label = s$slug,
                           evidence = s$evidence)
  }

  s1 <- suppressMessages(build_mummichog_report_sections(
    pw, f$config, files = f$files, row_data = f$row_data, de_res = f$de_res,
    model = f$model))[["HL_vs_LL"]]
  expect_false(is.null(s1$evidence))
  export_section(s1)
  expect_true(all(file.exists(.evidence_export_paths(out))))

  # No model in the config and none given -> no evidence, and a reason.
  no_model <- f$config
  no_model$modes$metabolomics$enrichment$mummichog$model_json <- NULL
  s2 <- suppressWarnings(suppressMessages(build_mummichog_report_sections(
    pw, no_model, files = f$files, row_data = f$row_data, de_res = f$de_res,
    model = NULL)))[["HL_vs_LL"]]
  expect_null(s2$evidence)
  expect_false(is.null(s2$evidence_note))
  written <- export_section(s2)

  expect_false(any(file.exists(.evidence_export_paths(out))))
  # The ORA side is still exported, and is what the rerun reports writing.
  for (ext in c("tsv", "csv")) {
    f_out <- file.path(out, "mummichog_pinned",
                       paste0("mummichog_pathway_table_HL_vs_LL.", ext))
    expect_true(f_out %in% written)
    expect_true(file.exists(f_out))
  }
})

test_that("a rerun missing one evidence frame does not keep its stale file", {
  # The nastier half: evidence is present, so the NULL check above would pass,
  # but one frame is empty. Only that stem's pair must go.
  ev  <- .ma_evidence(ma_evidence_fixture())
  out <- withr::local_tempdir()
  save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                         evidence = ev)
  other <- file.path(out, "mummichog_pinned", "unrelated.tsv")
  writeLines("keep me", other)

  partial <- ev
  partial$ec_table <- NULL
  written <- save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                                    evidence = partial)

  gone <- file.path(out, "mummichog_pinned",
                    paste0("mummichog_evidence_empirical_compounds_HL_vs_LL.",
                           c("tsv", "csv")))
  expect_false(any(file.exists(gone)))
  expect_false(any(gone %in% written))
  # The two frames that survived are rewritten, and a neighbour is not collateral.
  expect_true(all(file.exists(setdiff(.evidence_export_paths(out), gone))))
  expect_true(file.exists(other))
})

test_that("another contrast's evidence exports survive this one's rerun", {
  ev  <- .ma_evidence(ma_evidence_fixture())
  out <- withr::local_tempdir()
  save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                         evidence = ev)
  save_mummichog_exports(NULL, NULL, out, contrast_label = "ML_vs_LL",
                         evidence = ev)

  # One contrast loses its evidence; the other's files are not its business.
  save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                         evidence = NULL)
  expect_false(any(file.exists(.evidence_export_paths(out, "_HL_vs_LL"))))
  expect_true(all(file.exists(.evidence_export_paths(out, "_ML_vs_LL"))))
})

test_that("evidence stays in the report sections and is dropped only for Shiny", {
  # The narrowing belongs at the payload boundary. If it moved into the section
  # builder, the report and the exports would lose the evidence too.
  f <- ma_evidence_fixture()
  secs <- suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = f$pathways), f$config, files = f$files,
    row_data = f$row_data, de_res = f$de_res, model = f$model))

  expect_true("evidence" %in% names(secs[["HL_vs_LL"]]))
  expect_setequal(.METAB_SHINY_MUMMICHOG_KEYS,
                  c("title", "subtitle", "plot", "table", "slug"))
  expect_false("evidence" %in% .METAB_SHINY_MUMMICHOG_KEYS)
})
