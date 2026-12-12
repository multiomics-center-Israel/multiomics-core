# tests/testthat/test-lipidomics-class-dictionary.R
#
# The lipid class dictionary: which tokens it names, on what evidence, and
# that naming a token never changes what a feature is. All data is synthetic.
#
# What these protect:
#   - every token is defined once, and an alias points at a class that exists;
#   - the entries added from the 2020 LIPID MAPS shorthand and the other
#     checked sources carry the reviewed names and categories;
#   - a token whose mapping is not settled stays out of the dictionary and is
#     not mapped to another token;
#   - the dictionary names; it never reassigns lipid_class, and the category
#     composition conserves intensity.

dict_row <- function(token) {
  dict <- lipid_class_dictionary()
  dict[dict$abbreviation == token, , drop = FALSE]
}

test_that("every token is defined once and each category has one code", {
  dict <- lipid_class_dictionary()
  expect_false(anyDuplicated(dict$abbreviation) > 0)
  expect_true(all(nzchar(dict$full_name)))
  # category and the LIPID MAPS two-letter code say the same thing.
  pairs <- unique(dict[, c("category", "lipid_maps_category")])
  expect_false(anyDuplicated(pairs$category) > 0)
  expect_false(anyDuplicated(pairs$lipid_maps_category) > 0)
})

test_that("the reviewed additions carry the reviewed names and categories", {
  reviewed <- list(
    # Liebisch et al. 2020
    SPB     = c("Sphingoid base",                  "SP"),   # Table 5A
    SPBP    = c("Sphingoid base phosphate",        "SP"),   # Table 5A
    SHexCer = c("Sulfatide",                       "SP"),   # Table 5A
    EPC     = c("Ceramide phosphoethanolamine",    "SP"),   # Table 5A
    LSM     = c("Lysosphingomyelin",               "SP"),   # Table 5B
    MGMG    = c("Monogalactosylmonoacylglycerol",  "GL"),   # Table 3A
    DGMG    = c("Digalactosylmonoacylglycerol",    "GL"),   # Table 3A
    SQMG    = c("Sulfoquinovosylmonoacylglycerol", "GL"),   # Table 3A
    SG      = c("Steryl glycoside",                "ST"),   # Table 6A
    ASG     = c("Acylated steryl glycoside",       "ST"),   # Table 6A
    LCL     = c("Lysocardiolipin",                 "GP"),   # Table 4B
    # MS-DIAL nomenclature and Goslin
    DLCL    = c("Dilysocardiolipin",               "GP"),
    # LIPID MAPS LMSD records
    GT1a    = c("Ganglioside GT1a",                "SP"),
    GT1c    = c("Ganglioside GT1c",                "SP"),
    GT2     = c("Ganglioside GT2",                 "SP"),
    GT3     = c("Ganglioside GT3",                 "SP"),
    # A specific member of SPBP, supported under its own name
    S1P     = c("Sphingosine-1-phosphate",         "SP"))
  for (token in names(reviewed)) {
    row <- dict_row(token)
    expect_identical(nrow(row), 1L, info = token)
    expect_identical(row$full_name, reviewed[[token]][1], info = token)
    expect_identical(row$lipid_maps_category, reviewed[[token]][2], info = token)
    expect_true(is.na(row$alias_of), info = token)
  }
})

test_that("names do not claim more than the class says", {
  # A dihexosylceramide is not necessarily lactosylceramide, and the shorthand
  # tells a known phosphate position from an unknown one.
  expect_identical(dict_row("Hex2Cer")$full_name, "Dihexosylceramide")
  expect_identical(dict_row("CerP")$full_name, "Ceramide phosphate")
  expect_identical(dict_row("SPBP")$full_name, "Sphingoid base phosphate")
  # LacCer stays its own, more specific, class.
  expect_identical(dict_row("LacCer")$full_name, "Lactosylceramide")
})

test_that("aliases point at an existing class and carry its name and category", {
  dict <- lipid_class_dictionary()
  aliases <- dict[!is.na(dict$alias_of), ]
  expect_identical(stats::setNames(aliases$alias_of, aliases$abbreviation)[
                     c("PE-Cer", "LysoSM", "SulfoHexCer", "MLCL")],
                   c("PE-Cer" = "EPC", "LysoSM" = "LSM", "SulfoHexCer" = "SHexCer", "MLCL" = "LCL"))
  expect_identical(nrow(aliases), 4L)

  target <- dict[match(aliases$alias_of, dict$abbreviation), ]
  expect_false(anyNA(target$abbreviation))
  # No chains of aliases.
  expect_true(all(is.na(target$alias_of)))
  expect_identical(aliases$full_name, target$full_name)
  expect_identical(aliases$category, target$category)
  expect_identical(aliases$lipid_maps_category, target$lipid_maps_category)
})

test_that("specific names are kept and are not aliases of the broader class", {
  # Sphingosine is one sphingoid base: Sph is not another spelling of SPB.
  specific <- c(Sph   = "Sphingosine",
                SphP  = "Sphingosine-1-phosphate",
                S1P   = "Sphingosine-1-phosphate",
                dhSph = "Dihydrosphingosine (Sphinganine)",
                dhCer = "Dihydroceramide",
                phSM  = "Phytosphingomyelin")
  for (token in names(specific)) {
    row <- dict_row(token)
    expect_identical(row$full_name, specific[[token]], info = token)
    expect_true(is.na(row$alias_of), info = token)
  }
})

test_that("tokens whose mapping is not settled stay out of the dictionary", {
  dict <- lipid_class_dictionary()
  unsettled <- c("LHexCer", "HexSph", "HexSPB", "cPA", "CPA", "Cer1P", "dhSM", "dhSPB",
                 "dhSPBP", "SPBPC")
  expect_length(intersect(unsettled, dict$abbreviation), 0)

  # The glossary still describes the ones it knew, marked as unresolved.
  gl <- lipid_class_glossary()
  for (token in c("cPA", "HexSPB")) {
    row <- gl[gl$lipid_class == token, ]
    expect_identical(row$standing, "unresolved", info = token)
    expect_false(row$in_dictionary, info = token)
  }
  # cPA is not folded into the CPA class LIPID MAPS introduced in 2023.
  expect_match(gl$note[gl$lipid_class == "cPA"], "not mapped", fixed = TRUE)
})

test_that("naming a token never changes the class a feature was annotated with", {
  tokens <- c("PE-Cer", "EPC", "SulfoHexCer", "MLCL", "LysoSM", "Sph", "S1P", "SPB",
              "cPA", "HexSPB", "Cer1P", "Unknown")
  annotated <- annotate_lipid_row_data(data.frame(
    feature_id  = paste0("F", seq_along(tokens)),
    lipid_class = tokens, stringsAsFactors = FALSE))
  expect_identical(annotated$lipid_class, tokens)
  expect_identical(annotated$feature_id, paste0("F", seq_along(tokens)))

  name_of <- stats::setNames(annotated$class_full_name, tokens)
  # An alias is named like the class it spells, and stays itself.
  expect_identical(name_of[["PE-Cer"]], name_of[["EPC"]])
  expect_identical(name_of[["MLCL"]], "Lysocardiolipin")
  # A specific name is not replaced by the broader class name.
  expect_identical(name_of[["Sph"]], "Sphingosine")
  expect_identical(name_of[["SPB"]], "Sphingoid base")
  # An unsettled token is not silently given another token's name.
  expect_identical(unname(name_of[c("cPA", "HexSPB", "Cer1P", "Unknown")]), rep("Unknown", 4))
  expect_identical(annotated$lipid_maps_category[tokens %in% c("cPA", "HexSPB", "Cer1P")],
                   rep("Unknown", 3))
})

test_that("the glossary says where a verified name comes from", {
  gl <- lipid_class_glossary()
  note <- stats::setNames(gl$note, gl$lipid_class)
  standing <- stats::setNames(gl$standing, gl$lipid_class)
  expect_false(anyDuplicated(gl$lipid_class) > 0)

  expect_identical(standing[["SPB"]], "verified")
  expect_match(note[["SPB"]], "Table 5A", fixed = TRUE)
  expect_match(note[["LCL"]], "Table 4B", fixed = TRUE)
  # Supported, but not from the 2020 tables: the note says so.
  for (token in c("DLCL", "GT1a", "GT1c", "GT2", "GT3")) {
    expect_identical(standing[[token]], "verified", info = token)
    expect_match(note[[token]], "Not taken from the tables of the 2020 shorthand", fixed = TRUE,
                 info = token)
    expect_no_match(note[[token]], "Class of the LIPID MAPS shorthand", fixed = TRUE, info = token)
  }
  expect_match(note[["DLCL"]], "MS-DIAL", fixed = TRUE)
  expect_match(note[["GT2"]], "LMSD", fixed = TRUE)

  expect_identical(standing[["PE-Cer"]], "alias of EPC")
  expect_identical(standing[["MLCL"]], "alias of LCL")
  expect_identical(standing[["Sph"]], "specific or legacy name")
  expect_identical(standing[["dhCer"]], "specific or legacy name")
  # A token nobody reviewed says nothing about its standing.
  expect_identical(standing[["PC"]], "")
})

test_that("display names of the newly named classes are readable and unique", {
  display <- lipid_display_names(data.frame(
    feature_id     = paste0("F", 1:6),
    shorthand_name = c("SPB 18:1;O2", "SPBP 18:1;O2", "S1P 18:1;O2", "SphP 18:1;O2",
                       "SHexCer 18:1;O2/24:0", "cPA 16:0"),
    stringsAsFactors = FALSE))
  expect_identical(display[1:2], c("Sphingoid base (18:1;O2)",
                                   "Sphingoid base phosphate (18:1;O2)"))
  expect_identical(display[5], "Sulfatide (18:1;O2/24:0)")
  # Two tokens with one specific name and the same chain: still two labels.
  expect_identical(display[3:4], c("Sphingosine-1-phosphate (18:1;O2)",
                                   "Sphingosine-1-phosphate (18:1;O2) copy 1"))
  # A token the dictionary does not define is shown as it is.
  expect_identical(display[6], "cPA 16:0")
  expect_false(anyDuplicated(display) > 0)
})

test_that("category composition conserves intensity when a class gains a category", {
  samples <- c("S1", "S2", "S3", "S4")
  mat <- matrix(c(100, 110, 120, 130,     # PC   -> GP
                   10,  12,  14,  16,     # SPB  -> SP (was Unknown before it was named)
                    5,   6,   7,   8,     # cPA  -> Unknown (unresolved)
                    1,   2,   3,   4),    # name without a class -> Unknown
                nrow = 4, byrow = TRUE,
                dimnames = list(c("F1", "F2", "F3", "F4"), samples))
  pre <- list(
    expr_norm_lin = mat,
    meta = data.frame(sample_id = samples, group = c("A", "A", "B", "B"),
                      stringsAsFactors = FALSE),
    row_data = data.frame(feature_id = rownames(mat),
                          lipid_class = c("PC", "SPB", "cPA", "Co(Q8)"),
                          stringsAsFactors = FALSE))
  config <- list(modes = list(lipidomics = list(
    de = list(condition_column = "group"), effects = list(samples = "sample_id"))))

  comp <- compute_lipid_category_composition(pre, config)
  per_sample <- comp$per_sample_abs
  expect_identical(rownames(per_sample), c("GP", "SP", "Unknown"))
  # Nothing is gained or lost: every sample's categories add up to its total.
  expect_equal(unname(colSums(per_sample)), unname(colSums(mat)))
  expect_equal(unname(per_sample["GP", ]), unname(mat["F1", ]))
  expect_equal(unname(per_sample["SP", ]), unname(mat["F2", ]))
  expect_equal(unname(per_sample["Unknown", ]), unname(mat["F3", ] + mat["F4", ]))
  expect_equal(unname(colSums(comp$per_sample_norm)), rep(100, 4))
})

test_that("the category donut labels large slices and lists every category in the legend", {
  skip_if_not_installed("ggplot2")
  # Percent of summed intensity per category, one group. ST and the
  # unresolved share are too small to carry a label inside their slice.
  cat_norm <- matrix(c(70, 22, 4, 3.96, 0.04), ncol = 1,
                     dimnames = list(c("GP", "SP", "GL", "ST", "Unknown"), "A"))
  p <- plot_lipid_category_donut(list(cat_norm = cat_norm), group = "A")

  # Every category is in the legend, with its full name and its percentage.
  expect_identical(p$data$legend_label,
                   c("Glycerophospholipid (GP): 70.0%", "Sphingolipid (SP): 22.0%",
                     "Glycerolipid (GL): 4.0%", "Sterol lipid (ST): 4.0%",
                     "Unknown: <0.1%"))
  # Only slices of at least 5% are labelled inside the ring.
  expect_identical(p$layers[[2]]$data$label, c("GP", "SP"))

  # Slices and colours are what they were: one rectangle per category, its
  # extent the category's share, its colour the category's own.
  built <- ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(built$ymax - built$ymin, c(70, 22, 4, 3.96, 0.04) / 100)
  expect_identical(built$fill, c("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#bcbd22"))
})

test_that("the two-ring donut applies the same rule to its category ring", {
  skip_if_not_installed("ggplot2")
  cat_norm <- matrix(c(90, 8, 2), ncol = 1, dimnames = list(c("GP", "SP", "ST"), "A"))
  class_norm <- matrix(c(60, 30, 8, 2), ncol = 1,
                       dimnames = list(c("PC", "PE", "SM", "CE"), "A"))
  p <- plot_lipid_category_donut(list(cat_norm = cat_norm, class_norm = class_norm), group = "A")

  inner <- p$data[p$data$ring == "inner", ]
  expect_identical(inner$legend_label,
                   c("Glycerophospholipid (GP): 90.0%", "Sphingolipid (SP): 8.0%",
                     "Sterol lipid (ST): 2.0%"))
  # Classes keep their own legend entries.
  expect_identical(p$data$legend_label[p$data$ring == "outer"], c("PC", "PE", "SM", "CE"))
  # The 2% category is in the legend only.
  expect_identical(p$layers[[2]]$data$label, c("GP", "SP"))
})
