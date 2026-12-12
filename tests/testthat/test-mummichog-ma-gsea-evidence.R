# tests/testthat/test-mummichog-ma-gsea-evidence.R
#
# GSEA Evidence for the MetaboAnalyst-compatible mummichog engine (06w), with
# expected values worked out by hand from the synthetic fixture
# `ma_evidence_fixture()` (helper-mummichog-ma.R documents every EC, feature,
# EC score and leading edge). The engine is not run: only its output files are
# read. Also checks that the ORA evidence and the ORA and GSEA results do not
# change, and that the six GSEA Evidence exports are written and cleared like
# the ORA evidence ones. All data SYNTHETIC.

ma_gev <- function(fx = ma_evidence_fixture(), ...) {
  build_mummichog_ma_gsea_evidence(fx$pathways, fx$files, fx$model, fx$annot,
                                   de_table = fx$de, ...)
}

# Edit one result file of the fixture and re-read its pathway table, which
# carries the GSEA result and the run record.
gev_rewrite <- function(fx, file, edit) {
  f <- file.path(fx$ma_dir, file)
  d <- utils::read.delim(f, colClasses = "character", check.names = FALSE)
  readr::write_tsv(edit(d), f, na = "NA")
  fx$pathways <- read_mummichog_ma_pathways(fx$files)
  fx
}

gev_info <- function(fx, edit) {
  f <- file.path(fx$ma_dir, "ma_run_info.json")
  info <- jsonlite::fromJSON(f, simplifyVector = FALSE)
  jsonlite::write_json(edit(info), f, auto_unbox = TRUE, pretty = TRUE,
                       digits = NA, null = "null")
  fx$pathways <- read_mummichog_ma_pathways(fx$files)
  fx
}

gev_sections <- function(fx, model = fx$model, de_res = fx$de_res) {
  suppressMessages(build_mummichog_report_sections(
    list(HL_vs_LL = fx$pathways), fx$config, files = fx$files,
    row_data = fx$row_data, de_res = de_res, model = model))
}

# The message of the error `expr` raises (NA when it raises none), so a test
# can check several things about one refusal under either testthat edition.
error_message <- function(expr) {
  tryCatch({ force(expr); NA_character_ }, error = conditionMessage)
}

# Every warning `expr` raises, muffled, with its value.
with_warnings <- function(expr) {
  ws <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    ws <<- c(ws, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = ws)
}

ps_row <- function(gev, pathway) {
  ps <- gev$pathway_summary
  r <- ps[ps$Pathway == pathway, , drop = FALSE]
  expect_identical(nrow(r), 1L, label = pathway)
  r
}

ft_row <- function(gev, pathway, ec, feature) {
  ft <- gev$feature_table
  r <- ft[ft$Pathway == pathway & ft$EmpiricalCompound == ec & ft$Feature == feature, ,
          drop = FALSE]
  expect_identical(nrow(r), 1L, label = paste(pathway, ec, feature))
  r
}

# ---- membership: ranked ECs, leading edge, score determination ---------------------

test_that("every tested pathway lists exactly its ranked ECs, leading edge apart", {
  fx  <- ma_evidence_fixture(gsea_only = TRUE)
  gev <- ma_gev(fx)
  g   <- attr(fx$pathways, "ma_gsea")$table
  # Every tested pathway, including TCA cycle, which is not in the ORA table.
  expect_setequal(gev$pathway_summary$Pathway, g$Pathway)
  et <- gev$ec_table
  for (i in seq_len(nrow(g))) {
    pw <- g$Pathway[i]
    expect_setequal(et$EmpiricalCompound[et$Pathway == pw],
                    trimws(strsplit(g$EmpiricalCompounds[i], ";")[[1]]))
  }
  gly <- et[et$Pathway == "Glycolysis", ]
  le  <- stats::setNames(gly[["In leading edge"]], gly$EmpiricalCompound)
  expect_identical(le[c("EC0001", "EC0002", "EC0003")],
                   c(EC0001 = TRUE, EC0002 = TRUE, EC0003 = FALSE))
  # The feature table carries its EC's leading-edge membership.
  expect_false(ft_row(gev, "Glycolysis", "EC0003", "F01")[["In leading edge"]])
  expect_true(ft_row(gev, "Glycolysis", "EC0001", "F01")[["In leading edge"]])
})

test_that("counts are kept at separate grains, with no ORA-only column", {
  gev <- ma_gev(ma_evidence_fixture(gsea_only = TRUE))
  # Glycolysis: EC0001 (F01, F02, F04), EC0002 ("0012", F06), EC0003 (F01).
  # F01 sits in two ECs: 5 distinct features, 6 links. The leading edge is
  # EC0001 and EC0002; its score-determining features are F01 and F06.
  gly <- ps_row(gev, "Glycolysis")
  expect_identical(
    unlist(gly[c("Tested size", "Ranked ECs", "Ranked features",
                 "Ranked feature-EC links", "Leading-edge ECs",
                 "Leading-edge features", "Leading-edge feature-EC links",
                 "Score-determining leading-edge features")], use.names = FALSE),
    c(3, 3, 5, 6, 2, 5, 5, 2))
  for (pw in c("Pyruvate metabolism", "TCA cycle")) {
    r <- ps_row(gev, pw)
    expect_identical(
      unlist(r[c("Ranked ECs", "Ranked features", "Ranked feature-EC links",
                 "Leading-edge ECs", "Leading-edge features",
                 "Score-determining leading-edge features")], use.names = FALSE),
      c(1, 2, 2, 1, 2, 1), label = pw)
  }
  ora_only <- c("Overlap", "Detected pathway size", "Enrichment ratio",
                "p.value", "Supporting ECs", "Supporting features",
                "Feature-EC links")
  expect_false(any(ora_only %in% names(gev$pathway_summary)))
  all_names <- c(names(gev$pathway_summary), names(gev$ec_table),
                 names(gev$feature_table))
  expect_false(any(grepl("Supporting", all_names)))
  # The agreement of the ranked ECs adds up at both grains.
  expect_equal(gly[["Ranked ECs Match"]] + gly[["Ranked ECs Conflict"]] +
                 gly[["Ranked ECs Mixed"]] + gly[["Ranked ECs Not assessed"]],
               gly[["Ranked ECs"]])
  expect_equal(gly[["Ranked feature-EC links Match"]] +
                 gly[["Ranked feature-EC links Conflict"]] +
                 gly[["Ranked feature-EC links Not assessed"]],
               gly[["Ranked feature-EC links"]])
})

test_that("EC score and determination are the persisted provenance, per (EC, feature)", {
  gev <- ma_gev()
  et  <- gev$ec_table[gev$ec_table$Pathway == "Glycolysis", ]
  sc  <- stats::setNames(et[["EC score"]], et$EmpiricalCompound)
  expect_identical(sc[c("EC0001", "EC0002", "EC0003")],
                   c(EC0001 = 4, EC0002 = 3.2, EC0003 = 4))
  expect_identical(stats::setNames(et[["Score-determining features"]],
                                   et$EmpiricalCompound)[c("EC0001", "EC0002", "EC0003")],
                   c(EC0001 = 1, EC0002 = 1, EC0003 = 1))
  det <- function(ec, f) ft_row(gev, "Glycolysis", ec, f)[["Determines EC score"]]
  expect_true(det("EC0001", "F01"))
  expect_false(det("EC0001", "F02"))
  expect_false(det("EC0002", "0012"))   # two candidate matches, one flag
  expect_true(det("EC0002", "F06"))
  # F01 determines EC0003's score although EC0003 is outside the leading edge:
  # determination is never inferred from leading-edge membership.
  r <- ft_row(gev, "Glycolysis", "EC0003", "F01")
  expect_true(r[["Determines EC score"]])
  expect_false(r[["In leading edge"]])
  expect_identical(r[["EC score"]], 4)
})

test_that("tied maxima are all flagged, and accepted", {
  # F02's input statistic ties F01's at EC0001's score, and both are flagged:
  # consistent provenance, so both are reported as determining it.
  fx <- gev_rewrite(ma_evidence_fixture(), "ma_input.tsv", function(d) {
    d$statistic[d$feature_id == "F02"] <- "4"
    d
  })
  fx <- gev_rewrite(fx, "ma_matched_features.tsv", function(d) {
    d$determines_ec_score[d$feature_id == "F02"] <- "TRUE"
    d
  })
  gev <- ma_gev(fx)
  expect_true(ft_row(gev, "Glycolysis", "EC0001", "F01")[["Determines EC score"]])
  expect_true(ft_row(gev, "Glycolysis", "EC0001", "F02")[["Determines EC score"]])
  et <- gev$ec_table
  expect_identical(et[["Score-determining features"]][
    et$Pathway == "Glycolysis" & et$EmpiricalCompound == "EC0001"], 2)
})

test_that("the EC score is the signed maximum, not the largest magnitude", {
  # "0012" at -5 outweighs F06 (3.2) in magnitude; EC0002's score stays 3.2.
  fx <- gev_rewrite(ma_evidence_fixture(), "ma_input.tsv", function(d) {
    d$statistic[d$feature_id == "0012"] <- "-5"
    d
  })
  gev <- ma_gev(fx)
  expect_true(ft_row(gev, "Glycolysis", "EC0002", "F06")[["Determines EC score"]])
  expect_false(ft_row(gev, "Glycolysis", "EC0002", "0012")[["Determines EC score"]])
})

test_that("provenance that contradicts the input statistics is refused, never repaired", {
  fx0 <- function() ma_evidence_fixture()
  matched <- function(fx, edit) gev_rewrite(fx, "ma_matched_features.tsv", edit)
  inputs  <- function(fx, edit) gev_rewrite(fx, "ma_input.tsv", edit)
  refused <- function(fx, what) {
    msg <- error_message(ma_gev(fx))
    expect_match(msg, "malformed or inconsistent")
    expect_match(msg, "never repaired or reconstructed")
    expect_match(msg, what)
  }
  # A flag on a feature whose statistic is not the score.
  refused(matched(fx0(), function(d) {
    d$determines_ec_score[d$feature_id == "F02"] <- "TRUE"; d
  }), "F02 in EC0001 is flagged TRUE, but its input statistic differs from its EC score")
  # A tied maximum left unflagged.
  refused(inputs(fx0(), function(d) {
    d$statistic[d$feature_id == "F02"] <- "4"; d
  }), "F02 in EC0001 is flagged FALSE, but its input statistic equals its EC score")
  # A score below the maximum, even when internally consistent with its flag.
  refused(matched(fx0(), function(d) {
    k <- d$Empirical.Compound == "EC0001"
    d$ec_score[k] <- "2.5"
    d$determines_ec_score[k] <- ifelse(d$feature_id[k] == "F02", "TRUE", "FALSE")
    d
  }), "the ec_score of EC0001 is not the largest statistic of its features")
  # The largest magnitude instead of the signed maximum.
  refused(matched(inputs(fx0(), function(d) {
    d$statistic[d$feature_id == "0012"] <- "-5"; d
  }), function(d) {
    k <- d$Empirical.Compound == "EC0002"
    d$ec_score[k] <- "-5"
    d$determines_ec_score[k] <- ifelse(d$feature_id[k] == "0012", "TRUE", "FALSE")
    d
  }), "the ec_score of EC0002 is not the largest")
  # A score one double away from its maximum: no tolerance.
  refused(matched(fx0(), function(d) {
    d$ec_score[d$Empirical.Compound == "EC0002"] <- "3.2000000000000006"; d
  }), "the ec_score of EC0002 is not the largest")
  # A non-finite score for an EC whose features have finite statistics.
  refused(matched(fx0(), function(d) {
    k <- d$Empirical.Compound == "EC0003"
    d$ec_score[k] <- "NaN"
    d$determines_ec_score[k] <- "FALSE"
    d
  }), "the ec_score of EC0003 is not the largest")

  # Fail-soft: the section keeps ORA, GSEA and the ORA evidence, and says why.
  fx <- matched(fx0(), function(d) {
    d$determines_ec_score[d$feature_id == "F02"] <- "TRUE"; d
  })
  r <- with_warnings(gev_sections(fx)[["HL_vs_LL"]])
  s <- r$value
  expect_true(any(grepl("no GSEA Evidence built .*flagged TRUE", r$warnings)))
  expect_null(s$gsea_evidence)
  expect_match(s$gsea_evidence_note, "never repaired or reconstructed")
  expect_false(is.null(s$evidence))
  expect_identical(s$gsea, attr(fx$pathways, "ma_gsea"))
})

test_that("EC scores survive the file exactly (base as.numeric, not readr's parser)", {
  # A score with no short decimal form, written the way the engine writes it.
  x <- 1/3
  tmp <- tempfile(fileext = ".tsv")
  readr::write_tsv(data.frame(v = x), tmp)
  txt <- readLines(tmp)[[2]]
  # F06 keeps the largest statistic of EC0002 (with "0012" at -3), so its
  # statistic and the score are the same text, compared exactly.
  fx <- gev_rewrite(ma_evidence_fixture(), "ma_matched_features.tsv", function(d) {
    d$ec_score[d$Empirical.Compound == "EC0002"] <- txt
    d
  })
  fx <- gev_rewrite(fx, "ma_input.tsv", function(d) {
    d$statistic[d$feature_id == "F06"] <- txt
    d
  })
  gev <- ma_gev(fx)
  expect_true(ft_row(gev, "Glycolysis", "EC0002", "F06")[["Determines EC score"]])
  expect_identical(unique(gev$ec_table[["EC score"]][
    gev$ec_table$EmpiricalCompound == "EC0002"]), x)
  prov <- read_mummichog_ma_ec_score_provenance(fx$files)
  expect_identical(unique(prov$ec_score[prov$EID == "EC0002"]), x)
})

# ---- nothing else changes ------------------------------------------------------------

test_that("GSEA Evidence changes no ORA evidence, ORA or GSEA result, or engine file", {
  fx <- ma_evidence_fixture(gsea_only = TRUE)
  before <- tools::md5sum(fx$files)
  ora <- build_mummichog_ma_pathway_evidence(fx$pathways, fx$files, fx$model,
                                             fx$annot, de_table = fx$de)
  s <- gev_sections(fx)[["HL_vs_LL"]]
  expect_false(is.null(s$gsea_evidence))
  expect_null(s$gsea_evidence_note)
  expect_identical(s$evidence, ora)
  expect_null(s$evidence_note)
  expect_identical(s$table, build_mummichog_pathway_table(fx$pathways))
  expect_identical(s$gsea, attr(fx$pathways, "ma_gsea"))
  expect_identical(s$gsea_evidence, ma_gev(fx))
  # Building it twice gives the same result, and no engine file moves.
  expect_identical(tools::md5sum(fx$files), before)
  # Without provenance, the ORA evidence is the same as with it.
  no_prov <- ma_evidence_fixture(provenance = FALSE, gsea_only = TRUE)
  expect_identical(
    build_mummichog_ma_pathway_evidence(no_prov$pathways, no_prov$files,
                                        no_prov$model, no_prov$annot,
                                        de_table = no_prov$de),
    ora)
})

# ---- explicit cases ------------------------------------------------------------------

test_that("results without provenance get no GSEA Evidence and a note to re-run", {
  fx <- ma_evidence_fixture(provenance = FALSE)
  expect_error(ma_gev(fx), "no EC score provenance.*Re-run the mummichog stage")
  expect_warning(s <- gev_sections(fx)[["HL_vs_LL"]],
                 "no GSEA Evidence built .*no EC score provenance")
  expect_null(s$gsea_evidence)
  expect_match(s$gsea_evidence_note, "Re-run the mummichog stage")
  expect_match(s$gsea_evidence_note, "not reconstructed")
  # ORA evidence, ORA and GSEA are kept.
  expect_false(is.null(s$evidence))
  expect_identical(s$gsea, attr(fx$pathways, "ma_gsea"))
})

test_that("malformed or inconsistent provenance is refused, apart from missing provenance", {
  broken <- function(edit) gev_rewrite(ma_evidence_fixture(), "ma_matched_features.tsv", edit)
  refused <- function(fx, what) {
    msg <- error_message(ma_gev(fx))
    expect_match(msg, "malformed or inconsistent")
    expect_match(msg, what)
    expect_false(grepl("no EC score provenance", msg))
  }
  refused(broken(function(d) { d$determines_ec_score <- NULL; d }),
          "only 'ec_score' is present")
  refused(broken(function(d) { d$ec_score[1] <- "four"; d }), "not a number")
  refused(broken(function(d) { d$determines_ec_score[1] <- "yes"; d }),
          "not TRUE or FALSE")
  refused(broken(function(d) { d$ec_score[2] <- "5"; d }),
          "ec_score differs between its matches")
  refused(broken(function(d) {
    d$determines_ec_score[which(d$feature_id == "0012")[1]] <- "TRUE"; d
  }), "differs between its matches in one EC")
  refused(broken(function(d) {
    d$determines_ec_score[d$feature_id == "F01" & d$Empirical.Compound == "EC0001"] <- "FALSE"
    d
  }), "no determining feature, e.g. EC0001")
  refused(broken(function(d) {
    d$ec_score[d$Empirical.Compound == "EC0003"] <- "NaN"; d
  }), "not finite")
})

test_that("a GSEA table that disagrees with the provenance is refused", {
  gsea_edit <- function(edit) gev_rewrite(ma_evidence_fixture(), "ma_gsea_results.tsv", edit)
  refused <- function(fx, what) {
    msg <- error_message(ma_gev(fx))
    expect_match(msg, "does not agree with the matched features")
    expect_match(msg, what)
  }
  refused(gsea_edit(function(d) {
    d[["Leading-edge EmpiricalCompounds"]][1] <- "EC0001; EC0009"; d
  }), "holds an EC outside the pathway")
  refused(gsea_edit(function(d) {
    d$EmpiricalCompounds[1] <- "EC0001; EC0001; EC0002"; d
  }), "lists an EC twice")
  refused(gsea_edit(function(d) { d[["Tested size"]][1] <- "4"; d }),
          "Tested size is 4")
  refused(gsea_edit(function(d) { d[["Tested size"]] <- NULL; d }),
          "lacks Tested size")
  # EC0003 has no candidate in Pyruvate metabolism: the ranked set cannot be traced.
  refused(gsea_edit(function(d) {
    d$EmpiricalCompounds[2] <- "EC0002; EC0003"
    d[["Tested size"]][2] <- "2"
    d
  }), "are not its ranked ECs")
  # A pathway EC that is not a ranked EC (here, matched to nothing).
  refused(gsea_edit(function(d) {
    d$EmpiricalCompounds[1] <- "EC0001; EC0002; EC0009"; d
  }), "EC0009, which has no finite EC score")
  # The ranked universe must be the one the run recorded.
  refused(gev_info(ma_evidence_fixture(), function(i) { i$gsea$n_positions <- 4; i }),
          "the run recorded 4 ranked")
  refused(gev_info(ma_evidence_fixture(), function(i) { i$gsea$n_ec <- 5; i }),
          "the run recorded 5")
  # Missing or malformed counts are refused, not skipped.
  refused(gev_info(ma_evidence_fixture(), function(i) { i$gsea$n_positions <- NULL; i }),
          "GSEA n_positions is missing or not a count")
  refused(gev_info(ma_evidence_fixture(), function(i) { i$gsea$n_positions <- 2.5; i }),
          "GSEA n_positions is missing or not a count")
  refused(gev_info(ma_evidence_fixture(), function(i) { i$gsea$n_ec <- "three"; i }),
          "GSEA n_ec is missing or not a count")
})

test_that("a legacy GSEA result gets no GSEA Evidence, with the reason and no warning", {
  for (edit in list(function(i) { i$gsea$method <- "metaboanalyst_legacy"; i },
                    # A record without a method is the legacy one (06n). Such a
                    # record predates both fields (#456), so it has no label
                    # either.
                    function(i) {
                      i$gsea$method <- NULL
                      i$gsea$method_label <- NULL
                      i
                    })) {
    fx <- gev_info(ma_evidence_fixture(), edit)
    expect_identical(attr(fx$pathways, "ma_gsea")$method, "metaboanalyst_legacy")
    expect_error(ma_gev(fx), "only for the default GSEA method")
    expect_no_warning(s <- gev_sections(fx)[["HL_vs_LL"]])
    expect_null(s$gsea_evidence)
    expect_match(s$gsea_evidence_note, "metaboanalyst_legacy")
    expect_false(is.null(s$evidence))
  }
})

test_that("a contrast without GSEA has no GSEA Evidence and no note", {
  s <- gev_sections(ma_evidence_fixture(with_gsea = FALSE))[["HL_vs_LL"]]
  expect_null(s$gsea)
  expect_null(s$gsea_evidence)
  expect_null(s$gsea_evidence_note)
  expect_null(s$gsea_evidence_log2fc_note)
})

test_that("a pathway without a p-value is kept, marked, and ordered last", {
  fx <- gev_rewrite(ma_evidence_fixture(), "ma_gsea_results.tsv", function(d) {
    d$P.Value[1] <- NA
    d$padj[1] <- NA
    d
  })
  gev <- ma_gev(fx)
  ps <- gev$pathway_summary
  expect_identical(ps$Pathway, c("Pyruvate metabolism", "Glycolysis"))
  expect_identical(ps[["GSEA p-value available"]], c(TRUE, FALSE))
  expect_true(is.na(ps[["GSEA raw p"]][2]))
  expect_identical(ps_row(gev, "Glycolysis")[["Ranked ECs"]], 3)
})

test_that("the leading edge is read from the GSEA result, never from a rounded ES", {
  fx <- gev_rewrite(ma_evidence_fixture(), "ma_gsea_results.tsv", function(d) {
    d[["Leading-edge EmpiricalCompounds"]][2] <- NA   # empty, with ES -0.3
    d$ES[1] <- "0"                                    # rounded ES 0, edge kept
    d
  })
  gev <- ma_gev(fx)
  pyr <- ps_row(gev, "Pyruvate metabolism")
  expect_identical(pyr[["Leading-edge ECs"]], 0)
  expect_identical(pyr[["Leading-edge features"]], 0)
  expect_identical(pyr[["Score-determining leading-edge features"]], 0)
  expect_identical(pyr[["Ranked ECs"]], 1)
  et <- gev$ec_table
  expect_false(any(et[["In leading edge"]][et$Pathway == "Pyruvate metabolism"]))
  expect_identical(ps_row(gev, "Glycolysis")[["Leading-edge ECs"]], 2)
})

test_that("tie sensitivity is the run's record, NA when it recorded none", {
  ties <- list(n_ec = 3, n_tied_ec = 2, prop_tied_ec = 2 / 3, n_tie_groups = 1,
               tie_sensitive_pathways = list("Glycolysis"))
  gev <- ma_gev(ma_evidence_fixture(ties = ties))
  expect_true(ps_row(gev, "Glycolysis")[["Leading edge tie-sensitive"]])
  expect_false(ps_row(gev, "Pyruvate metabolism")[["Leading edge tie-sensitive"]])
  none <- ties
  none$tie_sensitive_pathways <- list()
  gev <- ma_gev(ma_evidence_fixture(ties = none))
  expect_false(any(gev$pathway_summary[["Leading edge tie-sensitive"]]))
  gev <- ma_gev(ma_evidence_fixture())
  expect_true(all(is.na(gev$pathway_summary[["Leading edge tie-sensitive"]])))
})

test_that("the model checks of the ORA evidence apply, in the same words", {
  fx <- ma_evidence_fixture()
  attr(fx$model, "sha256") <- strrep("0", 64)
  expect_error(ma_gev(fx), "not the model this contrast was analysed with")
  bad <- fx$model
  r <- with_warnings(gev_sections(ma_evidence_fixture(), model = bad)[["HL_vs_LL"]])
  s <- r$value
  expect_true(any(grepl("no GSEA Evidence built .*not the model this contrast was analysed with",
                        r$warnings)))
  expect_true(any(grepl("no Pathway Evidence built", r$warnings)))
  expect_null(s$gsea_evidence)
  expect_match(s$gsea_evidence_note, "not the model this contrast was analysed with")
})

test_that("the log2FC note is carried, and not warned a second time", {
  fx <- ma_evidence_fixture()
  other <- list(de_tables = list(A_vs_B = fx$de, C_vs_D = fx$de))
  # One warning, the ORA evidence's; the GSEA Evidence carries the same note.
  r <- with_warnings(gev_sections(fx, de_res = other)[["HL_vs_LL"]])
  s <- r$value
  expect_identical(sum(grepl("No differential-abundance table could be matched",
                             r$warnings)), 1L)
  expect_false(is.null(s$gsea_evidence))
  expect_match(s$gsea_evidence_log2fc_note, "Feature log2FC (DE) column is empty",
               fixed = TRUE)
  expect_true(all(is.na(s$gsea_evidence$feature_table[["Feature log2FC (DE)"]])))
  expect_null(attr(ma_gev(fx), "log2fc_note"))
})

# ---- exports and stale-output cleanup --------------------------------------------

gev_export_paths <- function(dir, slug = "HL_vs_LL") {
  file.path(dir, "mummichog_pinned",
            paste0(rep(.MMC_GSEA_EVIDENCE_STEMS, each = 2), "_", slug,
                   c(".tsv", ".csv")))
}

test_that("the GSEA Evidence exports carry every tested pathway, exactly", {
  fx <- gev_rewrite(ma_evidence_fixture(gsea_only = TRUE), "ma_gsea_results.tsv",
                    function(d) { d$P.Value[2] <- NA; d$padj[2] <- NA; d })
  s <- gev_sections(fx)
  out <- withr::local_tempdir()
  written <- mod_mummichog_exports(s, fx$files, out)
  paths <- gev_export_paths(out)
  expect_true(all(file.exists(paths)))
  expect_true(all(paths %in% written))
  gev <- s[["HL_vs_LL"]]$gsea_evidence
  ps <- readr::read_tsv(paths[1], show_col_types = FALSE, progress = FALSE,
                        col_types = readr::cols(.default = "c"))
  expect_setequal(ps$Pathway, c("Glycolysis", "Pyruvate metabolism", "TCA cycle"))
  ft <- readr::read_tsv(paths[5], show_col_types = FALSE, progress = FALSE,
                        col_types = readr::cols(.default = "c"))
  expect_identical(as.numeric(ft[["EC score"]]), gev$feature_table[["EC score"]])
  expect_identical(ft[["Determines EC score"]] == "TRUE",
                   gev$feature_table[["Determines EC score"]])
  expect_identical(ft[["In leading edge"]] == "TRUE",
                   gev$feature_table[["In leading edge"]])
  expect_true("0012" %in% ft$Feature)
  # The ORA evidence exports are still written beside them.
  expect_true(all(file.exists(file.path(out, "mummichog_pinned", sprintf(
    "mummichog_evidence_%s_HL_vs_LL.tsv",
    c("pathways", "empirical_compounds", "features"))))))
})

test_that("a rerun without GSEA Evidence takes its stale exports with it", {
  out <- withr::local_tempdir()
  gev <- ma_gev()
  save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                         gsea_evidence = gev)
  save_mummichog_exports(NULL, NULL, out, contrast_label = "ML_vs_LL",
                         gsea_evidence = gev)
  expect_true(all(file.exists(gev_export_paths(out))))
  written <- save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL")
  expect_length(written, 0L)
  expect_false(any(file.exists(gev_export_paths(out))))
  # Another contrast's files are not this one's business.
  expect_true(all(file.exists(gev_export_paths(out, "ML_vs_LL"))))

  # Driven through the sections: results without provenance give none.
  fx <- ma_evidence_fixture(provenance = FALSE)
  s <- suppressWarnings(gev_sections(fx))
  save_mummichog_exports(NULL, NULL, out, contrast_label = "HL_vs_LL",
                         gsea_evidence = gev)
  mod_mummichog_exports(s, fx$files, out)
  expect_false(any(file.exists(gev_export_paths(out))))
})

test_that("orphaned and failed contrasts lose their GSEA Evidence exports", {
  dir <- withr::local_tempdir()
  ma_evidence_fixture(dir, contrast = "HL_vs_LL")
  ma_evidence_fixture(dir, contrast = "LL_vs_DD")
  write_mummichog_ma_failure(
    file.path(dir, "mummichog_pinned", "DD_vs_HL", "metaboanalyst"),
    "DD_vs_HL", "synthetic failure")
  files <- list.files(file.path(dir, "mummichog_pinned"), recursive = TRUE,
                      full.names = TRUE)
  f0  <- ma_evidence_fixture()
  gev <- ma_gev(f0)
  ora <- build_mummichog_ma_pathway_evidence(f0$pathways, f0$files, f0$model,
                                             f0$annot)
  for (slug in c("HL_vs_LL", "LL_vs_DD", "DD_vs_HL")) {
    save_mummichog_exports(NULL, NULL, dir, contrast_label = slug,
                           evidence = ora, gsea_evidence = gev)
  }
  ora_paths <- function(slug) file.path(dir, "mummichog_pinned", sprintf(
    "mummichog_evidence_%s_%s.tsv",
    c("pathways", "empirical_compounds", "features"), slug))
  # Only HL_vs_LL has a live section. LL_vs_DD is an orphan (no section);
  # DD_vs_HL failed.
  live <- list(HL_vs_LL = list(slug = "HL_vs_LL"))
  gone <- clear_orphan_mummichog_gsea_exports(files, live, dir)
  expect_true(all(file.exists(gev_export_paths(dir, "HL_vs_LL"))))
  expect_false(any(file.exists(gev_export_paths(dir, "LL_vs_DD"))))
  expect_false(any(file.exists(gev_export_paths(dir, "DD_vs_HL"))))
  expect_true(all(gev_export_paths(dir, "LL_vs_DD") %in% gone))
  # The orphan keeps its ORA evidence (narrow sweep); the failed one does not.
  expect_true(all(file.exists(ora_paths("LL_vs_DD"))))
  expect_false(any(file.exists(ora_paths("DD_vs_HL"))))
  # The all-contrasts-failed sweep in the engine stage uses the same list.
  expect_true(all(gev_export_paths(dir, "X") %in% .mmc_contrast_export_paths(
    file.path(dir, "mummichog_pinned"), "X", all = TRUE)))
})
