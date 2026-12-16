# tests/testthat/test-lipidomics-report-guide.R
#
# The explanation boxes, the Lipid Nomenclature Guide and the class glossary of
# the lipidomics report. All data here is synthetic.
#
# What these protect:
#   - a box is collapsed until clicked, and the markup shared with the
#     metabolomics report did not change;
#   - every box the template asks for exists, and none describes a method the
#     pipeline does not run;
#   - the glossary describes classes without annotating: its names are the
#     dictionary's, and its counts are a tally of the canonical lipid_class
#     that reconciles with the number of features, unknown classes included.

lipid_report_template <- function() {
  testthat::test_path("..", "..", "R", "pipeline", "lipidomics", "templates",
                      "report_lipidomics.Rmd")
}

# The box keys the template asks for: lip_info("key", ...).
template_box_keys <- function() {
  rmd <- paste(readLines(lipid_report_template(), warn = FALSE), collapse = "\n")
  unique(regmatches(rmd, gregexpr("(?<=lip_info\\(\")[a-z_]+(?=\")", rmd, perl = TRUE))[[1]])
}

test_that("an information panel is collapsed by default and escapes its title", {
  out <- paste(capture.output(report_info_panel("A < B", "<p>body</p>")), collapse = "\n")
  expect_match(out, "<details class=\"info-panel\">", fixed = TRUE)
  expect_no_match(out, "<details[^>]*open")
  expect_match(out, "A &lt; B", fixed = TRUE)
  expect_match(out, "<p>body</p>", fixed = TRUE)
  expect_match(out, "</details>", fixed = TRUE)
})

test_that("the panel markup of the metabolomics report is unchanged", {
  out <- paste(capture.output(report_info_panel("Title", c("a", "b"), class = "mmc-info")),
               collapse = "\n")
  expect_identical(out, paste0(
    "<details class=\"mmc-info\"><summary><span class=\"mmc-info-icon\" aria-hidden=\"true\">",
    "&#9432;</span> Title</summary>\n\nab\n\n</details>\n"))
})

test_that("every box the template asks for has a text", {
  keys <- template_box_keys()
  expect_gt(length(keys), 20)
  for (key in keys) {
    body <- lipid_report_explanation(key)
    expect_type(body, "character")
    expect_length(body, 1)
    expect_gt(nchar(body), 100)
    # A section whose module did not run sits inside an HTML comment.
    expect_no_match(body, "--", fixed = TRUE, info = key)
  }
  expect_error(lipid_report_explanation("no_such_box"), "unknown box")
})

test_that("no box describes a method the pipeline does not run", {
  text <- paste(vapply(template_box_keys(), lipid_report_explanation, character(1)),
                collapse = " ")
  for (term in c("BioPAN", "FLA", "betadisper", "LipidOne", "Functional Lipid")) {
    expect_no_match(text, term, fixed = TRUE, info = term)
  }
  # The three exploratory modules are labelled as such.
  for (key in c("rf", "plsda", "biomarker", "pathway")) {
    expect_match(lipid_report_explanation(key), "<b>Exploratory.</b>", fixed = TRUE, info = key)
  }
})

test_that("the differential-analysis box states the rule it is given", {
  ctx <- list(de_method = "limma",
              thresholds = lipid_de_thresholds(list(p_cutoff = 0.05, logfc_cutoff = 1)))
  adjusted <- lipid_report_explanation("de_overview", ctx)
  expect_match(adjusted, "moderated t-test (limma)", fixed = TRUE)
  expect_match(adjusted, "Benjamini-Hochberg adjusted p-value is below 0.05", fixed = TRUE)
  expect_match(adjusted, "is at least 1 (a fold change of at least 2).", fixed = TRUE)

  ctx <- list(de_method = "wilcoxon",
              thresholds = lipid_de_thresholds(list(use_adjusted_pval = FALSE)))
  raw <- lipid_report_explanation("de_overview", ctx)
  expect_match(raw, "Wilcoxon rank-sum", fixed = TRUE)
  expect_match(raw, "its raw p-value is below 0.05", fixed = TRUE)
  expect_match(raw, "is at least 0.585 (a fold change of at least 1.5).", fixed = TRUE)

  # Without the facts of the run it points to Methods; it does not invent a rule.
  bare <- lipid_report_explanation("de_overview")
  expect_match(bare, "stated in Methods", fixed = TRUE)
  expect_no_match(bare, "is flagged when", fixed = TRUE)

  # The cutoff panel recomputes calls (#521): it can add lipids, it opens on
  # the pipeline's calls, and it reaches nothing but its own plots and count.
  expect_no_match(bare, "cannot extend|stays unflagged|narrow the flagged")
  expect_match(bare, "can add or remove lipids there, for exploration only", fixed = TRUE)
  expect_match(bare, "after Reset, it shows the lipids the pipeline flagged", fixed = TRUE)
})

test_that("boxes state the scale an analysis is computed on", {
  # lipid_class_correlation() and category_contrast_stats() work on
  # log2(total + 1); Pearson correlation is not invariant to that transform.
  expect_match(lipid_report_explanation("class_correlation"), "log2(total + 1)", fixed = TRUE)
  expect_match(lipid_report_explanation("class_abundance"), "log2(total + 1)", fixed = TRUE)
})

test_that("the guide has its tabs, captions its sketches and loads nothing", {
  tabs <- c("intro", "symbols", "backbones", "ether", "sphingoid", "head_groups", "syntax")
  html <- vapply(tabs, lipid_nomenclature_guide, character(1))
  expect_true(all(nchar(html) > 100))
  expect_error(lipid_nomenclature_guide("no_such_tab"), "unknown tab")

  for (tab in c("symbols", "backbones", "ether", "sphingoid")) {
    expect_match(html[[tab]], "It is not a chemical structure", fixed = TRUE, info = tab)
  }
  all_html <- paste(c(html, lipid_report_explanation("chain_saturation"),
                      lipid_report_explanation("de_overview")), collapse = " ")
  expect_identical(lengths(regmatches(all_html, gregexpr("<svg", all_html, fixed = TRUE))),
                   lengths(regmatches(all_html, gregexpr("</svg>", all_html, fixed = TRUE))))
  expect_no_match(all_html, "(src|href)=[\"']https?://")

  # Chemistry and nomenclature only: nothing that holds for one organism.
  for (term in c("Alzheimer", "Zellweger", "PEMT", "liver", "brain", "mammal",
                 "peroxisom", "apopto")) {
    expect_no_match(all_html, term, ignore.case = TRUE, info = term)
  }
  # The three levels of a name are told apart.
  expect_match(html[["syntax"]], "Species level", fixed = TRUE)
  expect_match(html[["syntax"]], "Molecular species level", fixed = TRUE)
  expect_match(html[["syntax"]], "-position level", fixed = TRUE)
})

test_that("the banner links to the guide section the template defines", {
  expect_match(lipid_guide_banner(), "href='#lipid-nomenclature-guide'", fixed = TRUE)
  rmd <- readLines(lipid_report_template(), warn = FALSE)
  # rmarkdown derives the anchor from this title.
  expect_true("# Lipid Nomenclature Guide {.tabset}" %in% rmd)
})

test_that("the guide reads names the way the chain parser does", {
  # The statements of the Annotation syntax tab, checked against the parser.
  expect_identical(attr(parse_shorthand_chains("PC 34:1"), "status"), "sum_composition")
  expect_identical(parse_shorthand_chains("PC 16:0_18:1")$chain,
                   parse_shorthand_chains("PC 16:0/18:1")$chain)
  expect_identical(parse_shorthand_chains("LPC 16:0/0:0")$chain, "16:0")
  expect_identical(parse_shorthand_chains("Cer d18:1/24:0")$type, c("sphingoid base", "acyl"))
  expect_identical(parse_shorthand_chains("PE P-18:0/22:6")$type, c("plasmalogen (P-)", "acyl"))
  expect_identical(parse_lipid_class(c("PC O-16:0/18:1", "PE P-18:0/22:6")), c("PC", "PE"))
})

test_that("the glossary takes names and categories from the class dictionary", {
  gl   <- lipid_class_glossary()
  dict <- lipid_class_dictionary()
  expect_false(anyDuplicated(gl$lipid_class) > 0)

  known <- gl[gl$in_dictionary, ]
  expect_identical(known$lipid_class, dict$abbreviation)
  expect_identical(known$full_name, dict$full_name)
  expect_identical(known$category, dict$category)

  # Classes only the glossary describes: never a second definition of a
  # dictionary class, and within the dictionary's category vocabulary.
  extra <- gl[!gl$in_dictionary, ]
  expect_gt(nrow(extra), 0)
  expect_length(intersect(extra$lipid_class, dict$abbreviation), 0)
  expect_true(all(extra$category %in% dict$category))
  expect_true(all(nzchar(extra$full_name)))
})

test_that("glossary counts tally the annotation and reassign nothing", {
  ann <- data.frame(
    feature_id  = paste0("F", 1:11),
    lipid_class = c("PC", "PC", "PC", "ST", "ST", "ChE", "ChE", "Unknown", NA, "", "SPB"),
    stringsAsFactors = FALSE)
  res <- lipid_class_glossary_counts(ann)
  n_of <- function(cls) res$glossary$n_lipids[res$glossary$lipid_class == cls]

  expect_identical(n_of("PC"), 3L)
  # ST stays on the row of the token it was annotated with: it is not moved to
  # sulfatide, although that is what LipidSearch means by it.
  expect_identical(n_of("ST"), 2L)
  expect_identical(n_of("SHexCer"), 0L)
  # A LipidSearch token the dictionary does not define is not moved to CE.
  expect_identical(n_of("CE"), 0L)
  expect_identical(n_of("SPB"), 1L)

  expect_identical(res$unmatched$lipid_class, c("(no class)", "ChE", "Unknown"))
  expect_identical(res$unmatched$n_lipids, c(2L, 2L, 1L))

  expect_identical(res$n_features, 11L)
  expect_identical(res$n_matched, 6L)
  expect_identical(res$n_unmatched, 5L)
  expect_identical(sum(res$glossary$n_lipids) + sum(res$unmatched$n_lipids), nrow(ann))
})

test_that("glossary counts handle a dataset with nothing to list as unmatched", {
  res <- lipid_class_glossary_counts(data.frame(lipid_class = c("PC", "TG")))
  expect_identical(nrow(res$unmatched), 0L)
  expect_identical(res$n_unmatched, 0L)
  expect_identical(res$n_matched, 2L)
  expect_error(lipid_class_glossary_counts(data.frame(feature_id = "F1")), "lipid_class")
})

test_that("glossary, canonical annotation and result-table names agree", {
  row_data <- data.frame(
    feature_id     = paste0("F", 1:6),
    Name_Shorthand = c("PC 16:0_18:1", "PC O-16:0/18:1", "SPB 18:1;O2", "ST 27:1;O",
                       "TG 16:0_18:1_18:2", "Co(Q8)"),
    stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(row_data)
  res <- lipid_class_glossary_counts(ann)

  # Every feature is counted once, under the class the annotation gave it.
  counted <- rbind(res$glossary[res$glossary$n_lipids > 0, c("lipid_class", "n_lipids")],
                   res$unmatched)
  expected <- table(ann$lipid_class)
  expect_identical(sort(counted$lipid_class), sort(names(expected)))
  expect_identical(counted$n_lipids[order(counted$lipid_class)],
                   as.integer(expected[sort(names(expected))]))
  # An ether lipid written "PC O-" is class PC in the annotation, and here.
  expect_identical(res$glossary$n_lipids[res$glossary$lipid_class == "PC"], 2L)
  expect_identical(res$glossary$n_lipids[res$glossary$lipid_class == "PC-O"], 0L)

  # The names the result tables carry (annotate_lipid_row_data()) are the
  # glossary's for a dictionary class and "Unknown" for every other class.
  annotated <- annotate_lipid_row_data(
    data.frame(feature_id = ann$feature_id, lipid_class = ann$lipid_class,
               stringsAsFactors = FALSE))
  gl <- res$glossary
  in_dict <- gl$in_dictionary[match(annotated$lipid_class, gl$lipid_class)]
  in_dict[is.na(in_dict)] <- FALSE
  expect_identical(annotated$class_full_name[in_dict],
                   gl$full_name[match(annotated$lipid_class[in_dict], gl$lipid_class)])
  expect_true(all(annotated$class_full_name[!in_dict] == "Unknown"))
})
