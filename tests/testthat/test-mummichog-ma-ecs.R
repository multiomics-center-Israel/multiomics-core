# tests/testthat/test-mummichog-ma-ecs.R
#
# MetaboAnalyst-compatible mummichog, component 3: empirical compounds and
# their pathway sets (06l). Unit tests on small synthetic inputs, plus parity
# against the pinned MetaboAnalystR (fixtures/mummichog_ma_parity/
# generate_ecs_reference.R). All data synthetic.

PROTON <- 1.00727646677
MW_A <- 180.063388   # C90001
MW_B <- 146.105528   # C90002

ma_ec_lib <- function() {
  cpd <- data.frame(id = sprintf("C9000%d", 1:5),
                    name = sprintf("syn %d", 1:5),
                    mw = c(MW_A, MW_B, 300.9995, 400.5, 500.25),
                    stringsAsFactors = FALSE)
  mmc_ma_library_from_model(ma_write_model(cpd, list(
    syn01 = c("C90001", "C90002", "C90003"),
    syn02 = c("C90001", "C90002"),                 # 2 compounds: < minLib
    syn03 = c("C90003", "C90004", "C90005"))))     # no detected compound
}

# Run prepare -> match -> ECs on a small peak list.
ma_ecs_for <- function(pk, mode = "mixed", rt_frac = 0.02, rt_tol = NA,
                       force_primary_ion = TRUE, sig = NULL) {
  prep <- mmc_ma_prepare_peaks(pk, mode, rt_frac = rt_frac, rt_tol = rt_tol,
                               min_features = 1)
  matched <- mmc_ma_match_peaks(prep, ma_ec_lib(), ppm = 10)
  mmc_ma_build_ecs(matched, prep, sig %||% prep$ref_mzlist[1],
                   force_primary_ion = force_primary_ion)
}

# The EC(s) of one compound. Selected by compound, not by ion form: several
# compounds can share a form (both compounds of pk_both have an [M+H]+).
ec_of <- function(ecs, cpd) {
  unique(ecs$matched_res$Empirical.Compound[
    ecs$matched_res$Matched.Compound == cpd])
}

pk_both <- data.frame(
  feature_id = c("A_pos", "A_neg", "B_pos"),
  mz = c(MW_A + PROTON, MW_A - PROTON, MW_B + PROTON),
  rt = c(4, 4.05, 20), p_value = c(0.01, 0.02, 0.5), statistic = c(2, -3, 1),
  polarity = c("positive", "negative", "positive"), stringsAsFactors = FALSE)

# ---- grouping across polarities -------------------------------------------------

test_that("a positive and a negative ion of one compound at one RT form one EC", {
  ecs <- ma_ecs_for(pk_both)
  a <- ecs$matched_res[ecs$matched_res$Matched.Compound == "C90001", ]
  expect_setequal(a$Matched.Form, c("M+H[1+]", "M-H[-]"))
  expect_length(unique(a$Empirical.Compound), 1L)
  expect_length(ecs$total_matched_ecpds, 2L)            # C90001's EC, C90002's
})

test_that("read as one polarity, the other polarity's ion joins no EC", {
  ecs <- ma_ecs_for(pk_both, mode = "positive")
  expect_false("M-H[-]" %in% ecs$matched_res$Matched.Form)
})

pk_far <- data.frame(
  feature_id = c("A_early", "B_mid", "A_late"),
  mz = c(MW_A + PROTON, MW_B + PROTON, MW_A + PROTON + 1e-6),
  rt = c(2, 15, 28), p_value = c(0.01, 0.02, 0.03), statistic = 1,
  polarity = "positive", stringsAsFactors = FALSE)

test_that("one compound at distant retention times gives two ECs", {
  ecs <- ma_ecs_for(pk_far)
  a <- ecs$matched_res[ecs$matched_res$Matched.Compound == "C90001", ]
  expect_identical(nrow(a), 2L)
  expect_length(unique(a$Empirical.Compound), 2L)
})

test_that("an RT cut needs both the RT gap and the RT-rank gap", {
  # RT gap 26 > rt_tol 1, but rank gap 2 <= 3 features * 0.9 = 2.7: no cut.
  ecs <- ma_ecs_for(pk_far, rt_frac = 0.9, rt_tol = 1)
  a <- ecs$matched_res[ecs$matched_res$Matched.Compound == "C90001", ]
  expect_length(unique(a$Empirical.Compound), 1L)
})

# ---- primary-ion rule ----------------------------------------------------------

pk_rescue <- data.frame(
  feature_id = c("A_k", "A_neg", "B_pos"),
  mz = c(MW_A + 37.9555 + PROTON, MW_A - PROTON, MW_B + PROTON),
  rt = c(4, 4.05, 20), p_value = c(0.01, 0.02, 0.5), statistic = 1,
  polarity = c("positive", "negative", "positive"), stringsAsFactors = FALSE)

test_that("a negative primary ion keeps an EC whose positive ion is not primary", {
  ecs <- ma_ecs_for(pk_rescue)
  a <- ecs$matched_res[ecs$matched_res$Matched.Compound == "C90001", ]
  expect_setequal(a$Matched.Form, c("M+K[1+]", "M-H[-]"))
  expect_length(unique(a$Empirical.Compound), 1L)
})

test_that("without a primary ion the EC is dropped, unless the rule is off", {
  k_only <- pk_rescue[pk_rescue$feature_id != "A_neg", ]
  expect_false("C90001" %in% ma_ecs_for(k_only)$matched_res$Matched.Compound)
  off <- ma_ecs_for(k_only, force_primary_ion = FALSE)
  expect_true("M+K[1+]" %in% off$matched_res$Matched.Form)
})

test_that("an EC set with no primary ion at all stops with a clear message", {
  k_only <- pk_rescue[pk_rescue$feature_id == "A_k", ]
  expect_error(ma_ecs_for(k_only), "no empirical compound contains a primary ion")
})

# ---- dictionaries and outputs ---------------------------------------------------

test_that("EC statistic is the max of its members; significant ECs follow the m/z", {
  ecs <- ma_ecs_for(pk_both, sig = as.character(MW_B + PROTON))
  ec_a <- ec_of(ecs, "C90001")             # members: A_pos (2), A_neg (-3)
  ec_b <- ec_of(ecs, "C90002")             # member:  B_pos (1)
  expect_length(ec_a, 1L)
  expect_length(ec_b, 1L)
  expect_identical(unname(ecs$ec_exp[ec_a]), 2)
  expect_identical(unname(ecs$ec_exp[ec_b]), 1)
  expect_identical(ecs$input_ecpdlist, ec_b)
  expect_setequal(ecs$total_matched_ecpds, c(ec_a, ec_b))
  expect_setequal(names(ecs$mz2ec_dict), unique(ecs$matched_res$Query.Mass))
  expect_named(ecs$matched_res, c("Query.Mass", "Matched.Compound",
                                  "Matched.Form", "Retention.Time",
                                  "Mass.Diff", "Empirical.Compound"))
})

test_that("ECs are labelled EC000<n> in first-appearance order", {
  ecs <- ma_ecs_for(pk_both)
  expect_identical(unique(ecs$matched_res$Empirical.Compound),
                   paste0("EC000", seq_along(ecs$total_matched_ecpds)))
})

test_that("pathways keep >= min_lib compounds and at least one EC", {
  ecs <- ma_ecs_for(pk_both)
  pw <- mmc_ma_pathway_ecs(ma_ec_lib(), ecs, min_lib = 3)
  expect_identical(pw$id, "syn01")
  expect_named(pw, c("cpds", "name", "emp_cpds", "id"))
  expect_setequal(pw$emp_cpds[[1]], ecs$total_matched_ecpds)
  expect_identical(mmc_ma_pathway_ecs(ma_ec_lib(), ecs, min_lib = 2)$id,
                   c("syn01", "syn02"))
})

# ---- EC score provenance (#458) ----------------------------------------------------
#
# ec_score_by_match says which match set its EC's score (the signed maximum
# GSEA ranks). The peak lists below were checked to match only as stated in
# their comments.

# The library above plus extra compounds (id -> mw), all in pathway syn01.
ma_ec_lib_plus <- function(extra) {
  cpd <- data.frame(id = c(sprintf("C9000%d", 1:5), names(extra)),
                    name = c(sprintf("syn %d", 1:5), names(extra)),
                    mw = c(MW_A, MW_B, 300.9995, 400.5, 500.25, unname(extra)),
                    stringsAsFactors = FALSE)
  mmc_ma_library_from_model(ma_write_model(cpd, list(
    syn01 = c("C90001", "C90002", "C90003", names(extra)),
    syn03 = c("C90003", "C90004", "C90005"))))
}

# Prepare -> match -> ECs, and the provenance with each match's feature id.
ma_prov_for <- function(pk, lib = ma_ec_lib(), mode = "mixed") {
  prep <- mmc_ma_prepare_peaks(pk, mode, min_features = 1)
  ecs <- mmc_ma_build_ecs(mmc_ma_match_peaks(prep, lib, ppm = 10), prep,
                          prep$ref_mzlist[1])
  p <- ecs$ec_score_by_match
  p$feature_id <- prep$table$feature_id[match(p$Query.Mass, prep$table$mz)]
  p$compound <- ecs$matched_res$Matched.Compound
  list(prep = prep, ecs = ecs, prov = p)
}

# The flag(s) of one feature in one EC (one value when consistent).
flag_in <- function(p, feature, ec) {
  unique(p$determines_ec_score[p$feature_id == feature & p$Empirical.Compound == ec])
}

with_stats <- function(pk, s) { pk$statistic <- s; pk }

test_that("the EC score is the signed maximum, not the largest magnitude", {
  r <- ma_prov_for(pk_both)                    # C90001: A_pos 2, A_neg -3
  ec <- ec_of(r$ecs, "C90001")
  p <- r$prov
  expect_identical(unique(p$ec_score[p$Empirical.Compound == ec]), 2)
  expect_identical(flag_in(p, "A_pos", ec), TRUE)
  expect_identical(flag_in(p, "A_neg", ec), FALSE)
  # the score is ec_exp itself, row for row, and ec_exp is unchanged
  expect_identical(p$ec_score, unname(r$ecs$ec_exp[p$Empirical.Compound]))
  expect_identical(unname(r$ecs$ec_exp[ec]), 2)
  expect_true(.mmc_ma_check_ec_score_provenance(r$ecs, r$prep))
})

test_that("with only negative statistics, the least negative sets the score", {
  r <- ma_prov_for(with_stats(pk_both, c(-2, -3, -1)))
  ec <- ec_of(r$ecs, "C90001")
  expect_identical(unique(r$prov$ec_score[r$prov$Empirical.Compound == ec]), -2)
  expect_identical(flag_in(r$prov, "A_pos", ec), TRUE)
  expect_identical(flag_in(r$prov, "A_neg", ec), FALSE)
})

test_that("every tied maximum determines the score; a lower member does not", {
  # C90001 at one RT: A_pos [M+H]+ 2, A_neg [M-H]- 2, A_na [M+Na]+ 0.5
  pk <- rbind(pk_both, data.frame(
    feature_id = "A_na", mz = MW_A + 21.9820 + PROTON, rt = 4.02,
    p_value = 0.3, statistic = 0.5, polarity = "positive"))
  pk$statistic[pk$feature_id == "A_neg"] <- 2
  r <- ma_prov_for(pk)
  ec <- ec_of(r$ecs, "C90001")
  expect_length(ec, 1L)
  expect_identical(flag_in(r$prov, "A_pos", ec), TRUE)
  expect_identical(flag_in(r$prov, "A_neg", ec), TRUE)
  expect_identical(flag_in(r$prov, "A_na", ec), FALSE)
  # a tie across polarities: one positive and one negative feature
  expect_setequal(r$prov$feature_id[r$prov$Empirical.Compound == ec &
                                      r$prov$determines_ec_score],
                  c("A_pos", "A_neg"))
})

test_that("a feature's several candidate matches in one EC carry one flag", {
  # C90006 is isobaric with C90001: A_pos and A_neg each match both compounds.
  r <- ma_prov_for(pk_both, ma_ec_lib_plus(c(C90006 = MW_A)))
  p <- r$prov
  expect_gt(sum(p$feature_id == "A_pos"), 1L)
  pair <- paste(p$Empirical.Compound, p$feature_id)
  expect_true(all(tapply(p$determines_ec_score, pair,
                         function(x) length(unique(x)) == 1L)))
  expect_true(all(tapply(p$ec_score, p$Empirical.Compound,
                         function(x) length(unique(x)) == 1L)))
  expect_true(.mmc_ma_check_ec_score_provenance(r$ecs, r$prep))
})

test_that("a feature in two ECs is judged against each EC's own score", {
  # A_pos is [M+H]+ of C90001 and [M+Na]+ of C90007. C90001's EC also holds
  # A_neg (5 > 2); C90007's EC holds A_pos alone.
  pk <- with_stats(pk_both, c(2, 5, 1))
  r <- ma_prov_for(pk, ma_ec_lib_plus(c(C90007 = MW_A - 21.9820)))
  ec_x <- ec_of(r$ecs, "C90001")
  ec_y <- ec_of(r$ecs, "C90007")
  expect_length(ec_x, 1L)
  expect_length(ec_y, 1L)
  expect_false(identical(ec_x, ec_y))
  expect_identical(flag_in(r$prov, "A_pos", ec_x), FALSE)   # A_neg's 5 wins
  expect_identical(flag_in(r$prov, "A_neg", ec_x), TRUE)    # negative ion, positive members
  expect_identical(flag_in(r$prov, "A_pos", ec_y), TRUE)
  expect_identical(unname(r$ecs$ec_exp[c(ec_x, ec_y)]), c(5, 2))
})

test_that("only retained features enter the provenance (duplicate m/z dropped)", {
  # B_dup repeats B_pos's m/z with a larger p and a larger statistic. The
  # engine keeps the lower-p feature of a duplicate m/z, whatever its polarity.
  pk <- rbind(pk_both, data.frame(
    feature_id = "B_dup", mz = MW_B + PROTON, rt = 20, p_value = 0.9,
    statistic = 9, polarity = "negative"))
  r <- ma_prov_for(pk)
  expect_identical(unname(r$prep$removed["duplicate_mz"]), 1L)
  expect_false("B_dup" %in% r$prov$feature_id)
  ec <- ec_of(r$ecs, "C90002")
  expect_identical(unique(r$prov$ec_score[r$prov$Empirical.Compound == ec]), 1)
  expect_identical(flag_in(r$prov, "B_pos", ec), TRUE)
})

test_that("a non-finite EC score marks no member; the engine refuses one first", {
  p <- .mmc_ma_ec_score_provenance(
    query_mass = c("1", "2", "3", "4", "5", "6"),
    ec = c("E1", "E1", "E2", "E3", "E3", "E4"),
    statistic = c(1, NA, 2, Inf, 1, NaN),
    ec_exp = c(E1 = NA, E2 = 2, E3 = Inf, E4 = NaN))
  expect_identical(p$ec_score, c(NA, NA, 2, Inf, Inf, NaN))
  expect_identical(p$determines_ec_score, c(FALSE, FALSE, TRUE, FALSE, FALSE, FALSE))
  # unchanged upstream of it: a non-finite statistic stops the peak list
  bad <- pk_both
  bad$statistic[1] <- Inf
  expect_error(mmc_ma_prepare_peaks(bad, "mixed", min_features = 1),
               "no usable 'statistic'")
})

test_that("misaligned or inconsistent provenance is refused before writing", {
  r <- ma_prov_for(with_stats(pk_both, c(2, 5, 1)))
  ok <- r$ecs
  expect_true(.mmc_ma_check_ec_score_provenance(ok, r$prep))
  refused <- function(ecs, prep = r$prep) {
    expect_error(.mmc_ma_check_ec_score_provenance(ecs, prep),
                 "EC score provenance is inconsistent")
  }
  shuffled <- ok
  shuffled$ec_score_by_match <- ok$ec_score_by_match[rev(seq_len(nrow(
    ok$ec_score_by_match))), ]
  refused(shuffled)
  short <- ok
  short$ec_score_by_match <- ok$ec_score_by_match[-1, ]
  refused(short)
  missing <- ok
  missing$ec_score_by_match <- NULL
  refused(missing)
  wrong_score <- ok
  wrong_score$ec_score_by_match$ec_score[1] <- wrong_score$ec_score_by_match$ec_score[1] + 1
  refused(wrong_score)
  wrong_flag <- ok
  wrong_flag$ec_score_by_match$determines_ec_score <-
    !wrong_flag$ec_score_by_match$determines_ec_score
  refused(wrong_flag)
  wrong_stat <- ok
  wrong_stat$ec_score_by_match$statistic[1] <- 99
  refused(wrong_stat)
})

# ---- parity with the pinned MetaboAnalystR ---------------------------------------

ma_ecs_ref <- function() {
  ref_file <- file.path(ma_fixture_dir, "ecs_reference.rds")
  skip_if_not(file.exists(ref_file), "EC parity reference not generated yet")
  ref <- readRDS(ref_file)
  expect_identical(ref$metaboanalystr_commit,
                   "398476ae2a0c996e390925fa62adc46b5ecde334")
  # EC labels follow locale collation (see 06l): compare under the same one.
  skip_if_not(identical(Sys.getlocale("LC_COLLATE"), ref$locale_collate),
              paste0("EC reference generated under LC_COLLATE '",
                     ref$locale_collate, "'"))
  ref
}

for (case in c("mixed", "positive", "negative", "mixed_no_primary")) {
  test_that(sprintf("EC construction matches MetaboAnalystR (%s)", case), {
    ref <- ma_ecs_ref()
    up <- ref$cases[[case]]
    inp <- ref$inputs
    lib <- mmc_ma_library_from_model(ma_write_model(
      inp$compounds, inp$pathways, pathway_names = inp$pathway_names))
    prep <- mmc_ma_prepare_peaks(inp$peaks, up$mode, rt_frac = inp$rt_frac)
    matched <- mmc_ma_match_peaks(prep, lib, ppm = inp$ppm)
    ecs <- mmc_ma_build_ecs(matched, prep, mmc_ma_input_mzlist(prep, inp$cutoff),
                            force_primary_ion = identical(up$primary_ion, "yes"))

    expect_identical(ecs$initial_ecs, up$initial_ecs)
    expect_identical(ecs$matched_res, up$matched_res)
    for (d in c("ec_exp_dict", "cpd_exp_dict", "ec_exp", "mz2cpd_dict",
                "mz2ec_dict", "ec2mz_dict", "ecpd_cpd_dict", "cpd_ecpd_dict",
                "cpd_ecpd_counts", "cpd_form_dict", "input_ecpdlist",
                "total_matched_ecpds")) {
      expect_identical(ecs[[d]], up[[d]], label = d)
    }
    # The provenance added beside upstream's outputs is consistent on them.
    expect_true(.mmc_ma_check_ec_score_provenance(ecs, prep))

    pw <- mmc_ma_pathway_ecs(lib, ecs, min_lib = ref$min_lib)
    expect_identical(pw$cpds, up$pathways$cpds)
    expect_identical(pw$name, up$pathways$name)
    expect_identical(pw$emp_cpds, up$pathways$emp_cpds)
  })
}
