# tests/testthat/test-lipidomics-annotation.R
#
# The chemical annotation of lipid features: bond type, display name, the
# original input name and the canonical lipid class. All data is synthetic.
#
# What these protect:
#   - the bond type is read from the O- / P- prefix at both annotation levels
#     ("PC O-16:0/18:1" and the sum composition "PC O-34:1"), and is NA, never
#     "Acyl", for a name that was not parsed;
#   - a display name comes from the chemical annotation, so the suffix of a
#     de-duplicated feature ID is not shown as a chain, and stays unique;
#   - none of this moves the canonical lipid_class, the chains read from a
#     name, or the chain coverage.

# Lipid names covering the cases the annotation has to tell apart.
annotation_names <- c(
  "PC 16:0/18:1",      # diacyl, chains resolved
  "PC O-16:0/18:1",    # ether, chains resolved
  "PE P-18:0/22:6",    # plasmalogen, chains resolved
  "PC O-34:1",         # ether, sum composition
  "PE P-36:2",         # plasmalogen, sum composition
  "PC 34:1",           # diacyl, sum composition
  "PC 34:1",           # the same name again: a second feature
  "SPB 18:1;O2",       # free sphingoid base
  "Cer 18:1;O2/16:0",  # sphingoid base + N-acyl chain
  "LPC O-16:0",        # lyso ether lipid
  "LPE P-18:0",        # lyso plasmalogen
  "Co(Q8)",            # not shorthand
  "ST 27:1;O")         # free sterol

# A translated table as the pipeline receives it, and its parsed row_data.
translated_row_data <- function() {
  data_df <- data.frame(Metabolite = annotation_names,
                        S1 = seq_along(annotation_names) * 100,
                        S2 = seq_along(annotation_names) * 110,
                        stringsAsFactors = FALSE)
  parse_translated_csv(data_df, list(id_columns = list(name_col = "Metabolite")))$row_data
}

test_that("the parser reports the linkage at both annotation levels", {
  linkage <- function(name) attr(parse_shorthand_chains(name), "linkage")
  expect_identical(linkage("PC 16:0/18:1"),   "acyl")
  expect_identical(linkage("PC O-16:0/18:1"), "ether (O-)")
  expect_identical(linkage("PE P-18:0/22:6"), "plasmalogen (P-)")
  expect_identical(linkage("PC O-34:1"),      "ether (O-)")
  expect_identical(linkage("PE P-36:2"),      "plasmalogen (P-)")
  expect_identical(linkage("PC 34:1"),        "acyl")

  # A sum composition still resolves no chain: the linkage is read from the
  # prefix, not from chain rows.
  for (name in c("PC O-34:1", "PE P-36:2", "PC 34:1")) {
    out <- parse_shorthand_chains(name)
    expect_identical(attr(out, "status"), "sum_composition", info = name)
    expect_identical(nrow(out), 0L, info = name)
  }
  # Nothing is said about a name that was not parsed.
  expect_true(is.na(linkage("Co(Q8)")))
  expect_true(is.na(linkage("PC 16:0_x")))
  expect_true(is.na(linkage(NA)))
})

test_that("bond type follows the ether prefix at both annotation levels", {
  expect_identical(
    detect_lipid_bond_type(c("PC 16:0/18:1", "PC O-16:0/18:1", "PE P-18:0/22:6",
                             "PC O-34:1", "PE P-36:2")),
    c("Acyl", "Alkyl", "Alkenyl", "Alkyl", "Alkenyl"))
  expect_identical(detect_lipid_bond_type(c("LPC O-16:0", "LPE P-18:0", "PC 16:0_18:1", "TG 52:2")),
                   c("Alkyl", "Alkenyl", "Acyl", "Acyl"))
})

test_that("bond type keeps the vendor notations it recognised before", {
  expect_identical(
    detect_lipid_bond_type(c("PC(16:0_18:1)", "PC(O-16:0/18:1)", "PE(P-18:0/22:6)",
                             "PC-O 34:1", "PE-P 36:2", "PC(16:0_18:1)+H", "Cer(d18:1/24:0)")),
    c("Acyl", "Alkyl", "Alkenyl", "Alkyl", "Alkenyl", "Acyl", "Acyl"))
})

test_that("bond type is NA, not Acyl, for a name that was not parsed", {
  unparsed <- c("Co(Q8)", "unknown_3", NA, "", "PC(16:0e/18:1)", "PC 16:0_x")
  expect_identical(detect_lipid_bond_type(unparsed), rep(NA_character_, length(unparsed)))
})

test_that("lyso ether lipids resolve without the class tokens that were removed", {
  # "LPC O", "LPE O", "LPC P", "LPE P" could never be a lipid class: the class
  # is the first token of a name, which cannot hold a space.
  expect_identical(parse_lipid_class(c("LPC O-16:0", "LPE P-18:0")), c("LPC", "LPE"))
  expect_false(any(grepl("[[:space:]]", .single_chain_classes)))

  lpc <- parse_shorthand_chains("LPC O-16:0")
  expect_identical(attr(lpc, "status"), "resolved")
  expect_identical(lpc$chain, "16:0")
  expect_identical(lpc$type, "ether (O-)")
  expect_identical(parse_shorthand_chains("LPC O-16:0", "LPC")$type, "ether (O-)")
  expect_identical(parse_shorthand_chains("LPE P-18:0")$type, "plasmalogen (P-)")
})

test_that("the canonical class, the chains and the coverage are as before", {
  row_data <- translated_row_data()
  expect_identical(row_data$feature_id[6:7], c("PC 34:1", "PC 34:1_1"))

  ann <- resolve_lipid_annotation(row_data)
  expect_identical(attr(ann, "source"), "Name")
  # Ether lipids keep their head-group class; a name without a class prefix
  # is its own class.
  expect_identical(ann$lipid_class,
                   c("PC", "PC", "PE", "PC", "PE", "PC", "PC", "SPB", "Cer", "LPC", "LPE",
                     "Co(Q8)", "ST"))
  expect_identical(ann$shorthand_name, annotation_names)

  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_lipids"), 13L)
  expect_identical(attr(chains, "n_resolved"), 8L)
  expect_identical(attr(chains, "n_contributing"), 6L)
  expect_identical(attr(chains, "n_chain_occurrences"), 9L)
  expect_identical(chains$type[chains$feature_id == "PC O-16:0/18:1"], c("ether (O-)", "acyl"))
  expect_identical(chains$type[chains$feature_id == "PE P-18:0/22:6"],
                   c("plasmalogen (P-)", "acyl"))

  status <- table(attr(chains, "coverage")$chain_status)
  expect_identical(as.integer(status[["contributes fatty chains"]]), 6L)
  expect_identical(
    as.integer(status[["resolved, no fatty chain (sphingoid base or sterol only)"]]), 2L)
  expect_identical(as.integer(status[["sum composition (chains not resolved)"]]), 4L)
  expect_identical(as.integer(status[["not LIPID MAPS shorthand"]]), 1L)
})

test_that("display names come from the annotation, not the feature ID", {
  row_data <- translated_row_data()
  ann <- resolve_lipid_annotation(row_data)
  row_data$shorthand_name <- ann$shorthand_name

  # What the de-duplicated feature ID used to be displayed as.
  expect_identical(format_lipid_display_name("PC 34:1_1"), "Phosphatidylcholine (34:1_1)")

  display <- lipid_display_names(row_data)
  expect_identical(display[6:7],
                   c("Phosphatidylcholine (34:1)", "Phosphatidylcholine (34:1) copy 1"))
  expect_identical(display[2], "Phosphatidylcholine (O-16:0/18:1)")
  expect_identical(display[4], "Phosphatidylcholine (O-34:1)")
  # A class the dictionary does not define, and a name that is not shorthand,
  # are shown as they are.
  expect_identical(display[c(8, 12)], c("SPB 18:1;O2", "Co(Q8)"))
  # Plots and the report's Lipid Explorer look features up by display name.
  expect_false(anyDuplicated(display) > 0)
})

test_that("display names stay unique for repeated names and existing suffixes", {
  # Several names repeated, some more than once: the first of each keeps the
  # plain name, later ones are numbered in row order.
  copies <- lipid_display_names(data.frame(
    feature_id     = paste0("F", 1:6),
    shorthand_name = c("PC 34:1", "TG 52:2", "PC 34:1", "PC 34:1", "TG 52:2", "PE 36:2"),
    stringsAsFactors = FALSE))
  expect_identical(copies, c("Phosphatidylcholine (34:1)", "Triacylglycerol (52:2)",
                             "Phosphatidylcholine (34:1) copy 1",
                             "Phosphatidylcholine (34:1) copy 2",
                             "Triacylglycerol (52:2) copy 1",
                             "Phosphatidylethanolamine (36:2)"))

  # A feature whose own name already reads like a generated label: distinct
  # features never end up with one display name, and names that were unique
  # are left as they are.
  names_in <- c("unknown", "unknown", "unknown copy 1", "unknown", "unknown copy 2")
  display <- lipid_display_names(data.frame(
    feature_id = paste0("F", 1:5), shorthand_name = names_in, stringsAsFactors = FALSE))
  expect_false(anyDuplicated(display) > 0)
  expect_identical(display[c(1, 3, 5)], names_in[c(1, 3, 5)])
  expect_true(all(startsWith(display[c(2, 4)], "unknown copy ")))
})

test_that("the input Name is kept, and an input original_name is never overwritten", {
  # The usual case: Name is the only original annotation column.
  only_name <- keep_input_lipid_name(data.frame(
    feature_id = c("F1", "F2"), Name = c("PC 34:1", "TG 52:2"), stringsAsFactors = FALSE))
  expect_identical(only_name$original_name, c("PC 34:1", "TG 52:2"))
  expect_identical(only_name$Name, c("PC 34:1", "TG 52:2"))

  # original_name already holds exactly what Name holds: nothing is added.
  same <- data.frame(feature_id = "F1", Name = "PC 34:1", original_name = "PC 34:1",
                     stringsAsFactors = FALSE)
  expect_identical(keep_input_lipid_name(same), same)

  # Both columns in the input, with different values: both survive, each
  # under its own name, and the run says where the input Name went.
  both <- data.frame(feature_id = c("F1", "F2"), Name = c("PC(16:0_18:1)", "TG(52:2)"),
                     original_name = c("vendor id 1", "vendor id 2"), stringsAsFactors = FALSE)
  expect_message(kept <- keep_input_lipid_name(both), "original_name.1", fixed = TRUE)
  expect_identical(kept$original_name, c("vendor id 1", "vendor id 2"))
  expect_identical(kept[["original_name.1"]], c("PC(16:0_18:1)", "TG(52:2)"))

  # After annotation Name is the display column, and neither input column moved.
  kept$lipid_class <- c("PC", "TG")
  annotated <- annotate_lipid_row_data(kept)
  expect_identical(annotated$Name, annotated$display_name)
  expect_identical(annotated$original_name, c("vendor id 1", "vendor id 2"))
  expect_identical(annotated[["original_name.1"]], c("PC(16:0_18:1)", "TG(52:2)"))

  # No Name column: nothing to keep.
  no_name <- data.frame(feature_id = "F1", stringsAsFactors = FALSE)
  expect_identical(keep_input_lipid_name(no_name), no_name)
})

test_that("a feature without a shorthand name is displayed by its feature ID", {
  display <- lipid_display_names(data.frame(
    feature_id     = c("PC 34:1", "lipid_2", "lipid_3"),
    shorthand_name = c("PC 34:1", NA, ""),
    stringsAsFactors = FALSE))
  expect_identical(display, c("Phosphatidylcholine (34:1)", "lipid_2", "lipid_3"))
  # row_data that never had the annotation resolved.
  expect_identical(lipid_display_names(data.frame(feature_id = "TG 52:2")),
                   "Triacylglycerol (52:2)")
})

test_that("annotating keeps the input name and the canonical class", {
  row_data <- translated_row_data()
  ann <- resolve_lipid_annotation(row_data)
  row_data$shorthand_name <- ann$shorthand_name
  row_data$lipid_class    <- ann$lipid_class
  row_data$original_name  <- row_data$Name

  annotated <- annotate_lipid_row_data(row_data)
  # Name is the display column; what the input held is still there.
  expect_identical(annotated$Name, annotated$display_name)
  expect_identical(annotated$original_name, annotation_names)
  expect_identical(annotated$feature_id, row_data$feature_id)
  expect_identical(annotated$lipid_class, ann$lipid_class)
  expect_identical(annotated$shorthand_name, annotation_names)
})

test_that("an untranslated LipidSearch table keeps its classes and reads its names", {
  data_df <- data.frame(
    Molecule = c("PC(16:0_18:1)", "PC(16:0_18:1)", "PE(P-18:0/22:6)", "ChE(18:1)", "ST(d18:1/24:0)"),
    ClassKey = c("PC", "PC", "PE", "ChE", "ST"),
    S1 = c(100, 200, 300, 400, 500), S2 = c(110, 210, 310, 410, 510),
    stringsAsFactors = FALSE)
  row_data <- parse_lipidsearch(data_df, list(id_columns = list()))$row_data
  expect_identical(row_data$feature_id[1:2], c("PC(16:0_18:1)", "PC(16:0_18:1)_1"))

  ann <- resolve_lipid_annotation(row_data)
  expect_identical(attr(ann, "source"), "feature_id")
  # The suffix of the de-duplicated ID is identity, not chemistry.
  expect_identical(ann$shorthand_name[1:2], c("PC(16:0_18:1)", "PC(16:0_18:1)"))
  # Classes are the ClassKey values, as they came: no LipidSearch token is
  # translated or reinterpreted here (#519).
  expect_identical(ann$lipid_class, c("PC", "PC", "PE", "ChE", "ST"))
  # No name is in "CLASS chains" form, so no chain is resolved.
  expect_identical(attr(lipid_chain_table(ann), "n_contributing"), 0L)

  expect_identical(detect_lipid_bond_type(ann$shorthand_name),
                   c("Acyl", "Acyl", "Alkenyl", "Acyl", "Acyl"))

  row_data$shorthand_name <- ann$shorthand_name
  display <- lipid_display_names(row_data)
  expect_identical(display[1:2], c("Phosphatidylcholine (16:0_18:1)",
                                   "Phosphatidylcholine (16:0_18:1) copy 1"))
  expect_identical(display[4], "ChE(18:1)")
})
