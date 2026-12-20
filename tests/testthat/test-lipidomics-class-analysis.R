# tests/testthat/test-lipidomics-class-analysis.R
#
# Lipid class analysis: shorthand annotation and chain parser, category totals,
# per-contrast statistics, directional class ORA, structure map, and the
# module's single-source outputs.
#
# Expected values are worked out by hand or with the underlying package
# (limma, stats) called directly, never with the functions under test.
# All data are synthetic.


.class_contrast <- function() {
  data.frame(label = "B_vs_A", expression = "B - A", num = "B", den = "A",
             stringsAsFactors = FALSE)
}

#' Six samples (A x 3, B x 3) and four lipids with easy-to-sum intensities.
.class_ctx <- function() {
  mat <- rbind("PC 16:0_16:0" = c(1, 2, 3, 4, 5, 6),
               "PC 16:0_18:1" = c(10, 20, 30, 40, 50, 60),
               "TG 16:0_18:1_18:2" = c(100, 110, 90, 200, 210, 190),
               "SPB 18:1;O2" = c(7, 8, 6, 7, 9, 7))
  colnames(mat) <- c("A1", "A2", "A3", "B1", "B2", "B3")
  list(mat = mat, condition = rep(c("A", "B"), each = 3), groups = c("A", "B"),
       contrasts = .class_contrast())
}

.class_annotation <- function(ctx = .class_ctx()) {
  data.frame(feature_id = rownames(ctx$mat), shorthand_name = rownames(ctx$mat),
             lipid_class = sub("\\s.*", "", rownames(ctx$mat)), stringsAsFactors = FALSE)
}


# --- chain parser ---------------------------------------------------------------

test_that("parse_shorthand_chains() reads chains and their types", {
  chains <- function(name, cls = NULL) {
    out <- parse_shorthand_chains(name, cls)
    expect_identical(attr(out, "status"), "resolved", info = name)
    paste(out$type, out$chain, collapse = " + ")
  }
  expect_identical(chains("PC 16:0_18:1"), "acyl 16:0 + acyl 18:1")
  expect_identical(chains("  PC 16:0_18:1 "), "acyl 16:0 + acyl 18:1")
  expect_identical(chains("TG 16:0_18:1_18:2"), "acyl 16:0 + acyl 18:1 + acyl 18:2")
  # Ether and plasmalogen chains.
  expect_identical(chains("PE O-18:1/20:4"), "ether (O-) 18:1 + acyl 20:4")
  expect_identical(chains("PE P-18:0/22:6"), "plasmalogen (P-) 18:0 + acyl 22:6")
  expect_identical(chains("LPC O-16:0"), "ether (O-) 16:0")
  # Sphingoid bases, current and older notation; a hydroxylated N-acyl chain.
  expect_identical(chains("Cer 18:1;O2/16:0"), "sphingoid base 18:1 + acyl 16:0")
  expect_identical(chains("SM d18:1/24:1"), "sphingoid base 18:1 + acyl 24:1")
  expect_identical(chains("HexCer 18:1;O2/24:0;O"), "sphingoid base 18:1 + acyl 24:0")
  expect_identical(chains("SPB 18:1;O2"), "sphingoid base 18:1")
  # Gangliosides are sphingolipids: their base is not a fatty chain.
  expect_identical(chains("GM1 18:1;O2/16:0"), "sphingoid base 18:1 + acyl 16:0")
  expect_identical(chains("GD1a 18:1;O2/18:0"), "sphingoid base 18:1 + acyl 18:0")
  expect_identical(parse_shorthand_chains("Cer 18:1;O2/16:0")$mod, c(";O2", ""))
  # Sterols.
  expect_identical(chains("SE 27:1/18:1"), "sterol 27:1 + acyl 18:1")
  expect_identical(chains("ST 27:1;O"), "sterol 27:1")
  expect_identical(chains("CE 18:2"), "acyl 18:2")
  # Single-chain classes.
  expect_identical(chains("CAR 14:0"), "acyl 14:0")
  expect_identical(chains("LPC 18:1"), "acyl 18:1")
  # A repeated chain is two chains.
  expect_identical(chains("PC 16:0_16:0"), "acyl 16:0 + acyl 16:0")
  # The class decides, not the name's first token, when it is given.
  expect_identical(attr(parse_shorthand_chains("X 18:1", "LPC"), "status"), "resolved")
  expect_identical(attr(parse_shorthand_chains("X 18:1", "PC"), "status"), "sum_composition")
})

test_that("sum compositions and non-shorthand names resolve to nothing, with the reason", {
  status <- function(name) {
    out <- parse_shorthand_chains(name)
    expect_identical(nrow(out), 0L, info = name)
    attr(out, "status")
  }
  for (name in c("PC 34:1", "TG 52:3", "Cer 34:1;O2", "PC O-34:1", "CL 72:4")) {
    expect_identical(status(name), "sum_composition", info = name)
  }
  for (name in c("Co(Q8)", "PC(16:0_18:1)", "PC(16:0_18:1)+H", "", NA)) {
    expect_identical(status(name), "not_shorthand", info = name)
  }
})

test_that("a name is parsed whole or not at all", {
  # One part that is not a chain: before, the readable chains were kept and the
  # molecule was counted as if it had only those.
  for (name in c("PC 16:0_18:1(d7)", "TG 16:0_18:1_x", "PC 16:0__18:1",
                 "PC 16:0_18:1_1", "TG 16:0_18:1_18", "PE-N(FA 16:0) 16:0_18:1",
                 "Cer 18:1;O2/16:0 isomer")) {
    out <- parse_shorthand_chains(name)
    expect_identical(nrow(out), 0L, info = name)
    expect_identical(attr(out, "status"), "unparsed_part", info = name)
  }
})

test_that("a zero-carbon placeholder is never a chain", {
  lpc <- parse_shorthand_chains("LPC 16:0/0:0")
  expect_identical(lpc$chain, "16:0")
  expect_identical(attr(lpc, "status"), "resolved")
  expect_identical(parse_shorthand_chains("LPC 0:0/16:0")$chain, "16:0")
  expect_identical(parse_shorthand_chains("DG 16:0/0:0/18:1")$chain, c("16:0", "18:1"))
  # Position-resolved, so not a sum composition even with one real chain.
  expect_identical(parse_shorthand_chains("PC 16:0/0:0")$chain, "16:0")
  # Types are assigned by position before the placeholder is dropped.
  expect_identical(parse_shorthand_chains("Cer 18:1;O2/0:0")$type, "sphingoid base")
  # Nothing but placeholders is not a lipid with chains.
  expect_identical(nrow(parse_shorthand_chains("LPC 0:0")), 0L)
  expect_false(any(lipid_chain_table(data.frame(
    feature_id = "F1", shorthand_name = "LPC 16:0/0:0", lipid_class = "LPC",
    stringsAsFactors = FALSE))$carbons == 0))
})

test_that("chain categories follow the standard cut-offs", {
  expect_identical(chain_length_category(c(4, 5, 6, 12, 13, 21, 22, NA)),
                   c("SCFA (<=5 C)", "SCFA (<=5 C)", "MCFA (6-12 C)", "MCFA (6-12 C)",
                     "LCFA (13-21 C)", "LCFA (13-21 C)", "VLCFA (>=22 C)", NA))
  expect_identical(chain_saturation_category(c(0, 1, 2, 6, NA)),
                   c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)", "PUFA (>=2 DB)", NA))
})


# --- annotation resolution ------------------------------------------------------

test_that("the shorthand source follows a fixed precedence, not the content", {
  rd <- data.frame(feature_id = c("F1", "F2"),
                   Name = c("PC 16:0_18:1", "PE 18:0_20:4"),
                   Metabolite = c("TG 16:0_18:1_18:2", "DG 16:0_18:1"),
                   Name_Shorthand = c("PI 18:0_20:4", "PS 18:0_18:1"),
                   stringsAsFactors = FALSE)
  expect_identical(attr(resolve_lipid_annotation(rd), "source"), "Name_Shorthand")
  expect_identical(attr(resolve_lipid_annotation(rd[, -4]), "source"), "Metabolite")
  expect_identical(attr(resolve_lipid_annotation(rd[, 1:2]), "source"), "Name")
  expect_identical(attr(resolve_lipid_annotation(rd[, 1, drop = FALSE]), "source"), "feature_id")

  # A preferred column that holds no shorthand is still the source: a column
  # further down is not picked because it happens to parse better.
  rd$Name_Shorthand <- c("PC(16:0_18:1)", "PE(18:0_20:4)")
  ann <- resolve_lipid_annotation(rd)
  expect_identical(attr(ann, "source"), "Name_Shorthand")
  expect_identical(ann$shorthand_name, rd$Name_Shorthand)
})

test_that("a configured shorthand column wins, and must exist", {
  rd <- data.frame(feature_id = c("F1", "F2"),
                   Name_Shorthand = c("PC 16:0_18:1", "PE 18:0_20:4"),
                   my_names = c("TG 16:0_18:1_18:2", "DG 16:0_18:1"),
                   stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd, list(id_columns = list(shorthand_col = "my_names")))
  expect_identical(attr(ann, "source"), "my_names")
  expect_identical(ann$lipid_class, c("TG", "DG"))
  expect_error(
    resolve_lipid_annotation(rd, list(id_columns = list(shorthand_col = "absent"))),
    "shorthand_col")
})

test_that("the lipid class follows the shorthand nomenclature", {
  rd <- data.frame(
    feature_id     = c("F001", "F002", "F003", "F004", "F005"),
    Name_Shorthand = c("PC 16:0_18:1", "HexCer 18:1;O2/16:0", "Co(Q8)", "SPB 18:1;O2", "Co(Q6)"),
    lipid_class    = c("PC", "Hex1Cer", "Co", "SPH", "Co"),
    stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_identical(ann$feature_id, rd$feature_id)
  expect_identical(ann$shorthand_name, rd$Name_Shorthand)
  # First token of the shorthand; a name without a class prefix is its own class.
  expect_identical(ann$lipid_class, c("PC", "HexCer", "Co(Q8)", "SPB", "Co(Q6)"))

  # A Family column names the class of a name without a prefix, and only that.
  rd$Family <- c("ignored", "ignored", "Coenzyme Q", "ignored", "Coenzyme Q")
  expect_identical(resolve_lipid_annotation(rd)$lipid_class,
                   c("PC", "HexCer", "Coenzyme Q", "SPB", "Coenzyme Q"))
})

test_that("a table that is not in shorthand keeps its classes and says so", {
  rd <- data.frame(feature_id = c("PC(16:0_18:1)+H", "TG(52:3)+NH4"),
                   lipid_class = c("PC", "TG"), stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_identical(attr(ann, "source"), "feature_id")
  expect_identical(ann$lipid_class, c("PC", "TG"))
  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_resolved"), 0L)
  expect_identical(unique(attr(chains, "coverage")$chain_status), "not LIPID MAPS shorthand")
})

test_that("duplicate lipid names keep distinct identities and the same chemistry", {
  # With a name column: feature_id was made unique, the name was not.
  rd <- data.frame(feature_id = c("PC 16:0_18:1", "PC 16:0_18:1_1", "LPC 16:0"),
                   Name = c("PC 16:0_18:1", "PC 16:0_18:1", "LPC 16:0"),
                   stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_identical(ann$feature_id, rd$feature_id)
  expect_identical(ann$shorthand_name, rd$Name)
  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_contributing"), 3L)
  expect_identical(chains$chain[chains$feature_id == "PC 16:0_18:1_1"], c("16:0", "18:1"))

  # feature_id as the only source: the make.unique() suffix is taken off, but
  # only where its stem is another feature.
  ids <- c("PC 16:0_18:1", "PC 16:0_18:1_1", "PC 16:0_18:1_2", "FA 18:1_7")
  ann <- resolve_lipid_annotation(data.frame(feature_id = ids, stringsAsFactors = FALSE))
  expect_identical(ann$feature_id, ids)
  expect_identical(ann$shorthand_name, c(rep("PC 16:0_18:1", 3), "FA 18:1_7"))
  expect_identical(attr(lipid_chain_table(ann), "coverage")$chain_status,
                   c(rep("contributes fatty chains", 3),
                     "not parsed: a part of the name is not a chain"))
})

test_that("lipid_annotation() reads the stored annotation and refuses an old pre", {
  rd <- data.frame(feature_id = "F1", shorthand_name = "PC 16:0_18:1", lipid_class = "PC",
                   Name = "Phosphatidylcholine (16:0_18:1)", stringsAsFactors = FALSE)
  expect_identical(lipid_annotation(rd),
                   data.frame(feature_id = "F1", shorthand_name = "PC 16:0_18:1",
                              lipid_class = "PC", stringsAsFactors = FALSE))
  expect_error(lipid_annotation(rd[, c("feature_id", "lipid_class")]), "Rebuild lipid_pre")
})


# --- coverage -------------------------------------------------------------------

test_that("resolved lipids and lipids contributing fatty chains are counted apart", {
  ann <- data.frame(
    feature_id     = paste0("F", 1:8),
    shorthand_name = c("PC 16:0_16:0",       # two fatty chains
                       "Cer 18:1;O2/16:0",   # base + one fatty chain
                       "SPB 18:1;O2",        # base only: resolved, contributes nothing
                       "ST 27:1;O",          # sterol only: resolved, contributes nothing
                       "PC 34:1",            # sum composition: not resolved
                       "OAHFA 18:1/32:1",    # resolved, but the class is left out
                       "Co(Q8)",             # not shorthand
                       "PC 16:0_18:1(d7)"),  # a part is not a chain
    lipid_class    = c("PC", "Cer", "SPB", "ST", "PC", "OAHFA", "Co(Q8)", "PC"),
    stringsAsFactors = FALSE)
  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_lipids"), 8L)
  expect_identical(attr(chains, "n_resolved"), 5L)
  expect_identical(attr(chains, "n_contributing"), 2L)
  expect_identical(attr(chains, "n_chain_occurrences"), 3L)
  expect_false(any(chains$fatty[chains$lipid_class == "OAHFA"]))
  expect_identical(chains$feature_id[chains$fatty], c("F1", "F1", "F2"))

  coverage <- attr(chains, "coverage")
  expect_identical(coverage$feature_id, ann$feature_id)
  expect_identical(coverage$chain_status, c(
    "contributes fatty chains",
    "contributes fatty chains",
    "resolved, no fatty chain (sphingoid base or sterol only)",
    "resolved, no fatty chain (sphingoid base or sterol only)",
    "sum composition (chains not resolved)",
    "resolved, class left out of chain-level analyses",
    "not LIPID MAPS shorthand",
    "not parsed: a part of the name is not a chain"))
})

test_that("writing a base-only lipid differently changes the resolved count only", {
  # The same three lipids under two annotations: one writes the free sphingoid
  # base in shorthand, the other does not. Fewer lipids are resolved; the
  # contributing lipids and every chain are identical.
  one <- data.frame(feature_id = c("F1", "F2", "F3"),
                    shorthand_name = c("PC 16:0_16:0", "Cer 18:1;O2/16:0", "SPB 18:1;O2"),
                    lipid_class = c("PC", "Cer", "SPB"), stringsAsFactors = FALSE)
  two <- one
  two$shorthand_name[3] <- "SPH(d18:1)"
  a <- lipid_chain_table(one); b <- lipid_chain_table(two)
  expect_identical(attr(a, "n_resolved"), 3L)
  expect_identical(attr(b, "n_resolved"), 2L)
  expect_identical(attr(a, "n_contributing"), attr(b, "n_contributing"))
  cols <- c("feature_id", "lipid_class", "chain", "type")
  expect_equal(a[a$fatty, cols], b[b$fatty, cols], ignore_attr = TRUE)
})


# --- totals ---------------------------------------------------------------------

test_that("category_totals() adds a lipid once per membership row", {
  ctx <- .class_ctx()
  membership <- data.frame(
    feature_id = c("PC 16:0_16:0", "PC 16:0_16:0", "PC 16:0_18:1", "PC 16:0_18:1", "absent"),
    category   = c("16:0", "16:0", "16:0", "18:1", "16:0"),
    stringsAsFactors = FALSE)
  totals <- category_totals(ctx$mat, membership)
  expect_identical(rownames(totals), c("16:0", "18:1"))
  # 16:0 = twice the first lipid + once the second.
  expect_equal(unname(totals["16:0", ]), 2 * c(1, 2, 3, 4, 5, 6) + c(10, 20, 30, 40, 50, 60))
  expect_equal(unname(totals["18:1", ]), c(10, 20, 30, 40, 50, 60))
})

test_that("chain saturation, length and per-class totals match a hand calculation", {
  skip_if_not_installed("limma")
  ctx    <- .class_ctx()
  chains <- lipid_chain_table(.class_annotation(ctx))
  pc1 <- ctx$mat["PC 16:0_16:0", ]; pc2 <- ctx$mat["PC 16:0_18:1", ]
  tg  <- ctx$mat["TG 16:0_18:1_18:2", ]

  # One chain type only, so no "all chain types" panel. The free sphingoid
  # base contributes to nothing.
  sat <- chain_saturation_analysis(ctx, chains)
  expect_setequal(rownames(sat$totals),
                  paste("acyl", c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)"), sep = " | "))
  expect_equal(sat$totals["acyl | SFA (0 DB)", ], 2 * pc1 + pc2 + tg)
  expect_equal(sat$totals["acyl | MUFA (1 DB)", ], pc2 + tg)
  expect_equal(sat$totals["acyl | PUFA (>=2 DB)", ], tg)
  expect_identical(unique(as.character(sat$long$panel)), "acyl")

  len <- chain_length_analysis(ctx, chains)
  expect_identical(rownames(len$totals), "LCFA (13-21 C)")
  expect_equal(len$totals["LCFA (13-21 C)", ], 2 * pc1 + 2 * pc2 + 3 * tg)
  expect_identical(rownames(len$totals_c), c("C16", "C18"))
  expect_equal(len$totals_c["C16", ], 2 * pc1 + pc2 + tg)
  expect_equal(len$totals_c["C18", ], pc2 + 2 * tg)

  pc <- per_class_chain_analysis(ctx, chains)
  expect_identical(names(pc), c("PC", "TG"))
  expect_identical(rownames(pc$PC$totals), c("16:0", "18:1"))
  expect_equal(pc$PC$totals["16:0", ], 2 * pc1 + pc2)
  expect_identical(rownames(pc$TG$totals), c("16:0", "18:1", "18:2"))
})

test_that("an 'all chain types' panel is added when chain types are mixed", {
  skip_if_not_installed("limma")
  mat <- rbind("PE 18:0_20:4" = c(1, 2, 3, 5), "PE O-18:1/20:4" = c(10, 12, 20, 23))
  colnames(mat) <- c("A1", "A2", "B1", "B2")
  ctx <- list(mat = mat, condition = c("A", "A", "B", "B"), groups = c("A", "B"),
              contrasts = .class_contrast())
  chains <- lipid_chain_table(data.frame(
    feature_id = rownames(mat), shorthand_name = rownames(mat), lipid_class = "PE",
    stringsAsFactors = FALSE))
  sat <- chain_saturation_analysis(ctx, chains)
  expect_identical(levels(sat$long$panel), c("all chain types", "acyl", "ether (O-)"))
  expect_equal(unname(sat$totals["all chain types | PUFA (>=2 DB)", ]),
               c(1, 2, 3, 5) + c(10, 12, 20, 23))
  expect_equal(unname(sat$totals["ether (O-) | MUFA (1 DB)", ]), c(10, 12, 20, 23))
})


# --- statistics -----------------------------------------------------------------

test_that("category_contrast_stats() equals limma called directly, BH per contrast", {
  skip_if_not_installed("limma")
  totals <- withr::with_seed(510, rbind(
    up   = c(stats::rnorm(4, 100, 5), stats::rnorm(4, 200, 5)),
    flat = stats::rnorm(8, 100, 5),
    down = c(stats::rnorm(4, 300, 20), stats::rnorm(4, 250, 20)),
    constant = rep(50, 8)))
  colnames(totals) <- paste0("s", 1:8)
  condition <- rep(c("A", "B"), each = 4)
  res <- category_contrast_stats(totals, condition, .class_contrast())

  # A category without variation is not tested.
  expect_identical(res$category, c("up", "flat", "down"))
  expect_identical(unique(res$contrast), "B_vs_A")

  y <- log2(totals[c("up", "flat", "down"), ] + 1)
  group  <- factor(condition)
  design <- stats::model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  fit <- limma::eBayes(limma::contrasts.fit(
    limma::lmFit(y, design), limma::makeContrasts(B - A, levels = design)))
  expect_equal(res$log2FC, unname(fit$coefficients[, 1]))
  expect_equal(res$p_value, unname(fit$p.value[, 1]))
  expect_equal(res$fdr, stats::p.adjust(res$p_value, method = "BH"))
  expect_equal(res$log2FC[1], mean(y["up", 5:8]) - mean(y["up", 1:4]))
})

test_that("a one-row family keeps its category label", {
  skip_if_not_installed("limma")
  totals <- matrix(c(10, 12, 11, 13, 20, 23, 21, 24), nrow = 1,
                   dimnames = list("17:0", paste0("s", 1:8)))
  condition <- rep(c("A", "B"), each = 4)
  res <- category_contrast_stats(totals, condition, .class_contrast())
  expect_identical(res$category, "17:0")
  # One test: nothing to moderate towards and nothing to adjust for, so it is
  # the pooled-variance t-test.
  y <- log2(totals[1, ] + 1)
  tt <- stats::t.test(y[5:8], y[1:4], var.equal = TRUE)
  expect_equal(res$p_value, tt$p.value)
  expect_equal(res$fdr, res$p_value)
})

test_that("group names that sanitize to the same design name stay distinct", {
  skip_if_not_installed("limma")
  totals <- matrix(c(10, 12, 11, 20, 23, 21,
                     50, 55, 52, 51, 54, 53), nrow = 2, byrow = TRUE,
                   dimnames = list(c("x", "y"), paste0("s", 1:6)))
  condition <- rep(c("A-B", "A.B"), each = 3)
  contrasts <- data.frame(label = "A.B_vs_A-B", expression = "A.B - A-B",
                          num = "A.B", den = "A-B", stringsAsFactors = FALSE)
  res <- category_contrast_stats(totals, condition, contrasts)
  y <- log2(totals + 1)
  expect_equal(res$log2FC, unname(rowMeans(y[, 4:6]) - rowMeans(y[, 1:3])))
  # Ordinary names give the same numbers: the mapping changes nothing else.
  plain <- category_contrast_stats(totals, rep(c("A", "B"), each = 3), .class_contrast())
  expect_equal(res$p_value, plain$p_value)
})

test_that("without replicates the totals are reported without tests", {
  skip_if_not_installed("limma")
  totals <- matrix(c(10, 20, 50, 51), nrow = 2, byrow = TRUE,
                   dimnames = list(c("x", "y"), c("s1", "s2")))
  expect_warning(res <- category_contrast_stats(totals, c("A", "B"), .class_contrast()),
                 "no residual degrees of freedom")
  expect_null(res)
})

test_that("statistics are NULL without a contrast and cover every contrast with three groups", {
  skip_if_not_installed("limma")
  totals <- withr::with_seed(512, matrix(stats::rnorm(18, 100, 10), nrow = 2,
                                         dimnames = list(c("x", "y"), paste0("s", 1:9))))
  condition <- rep(c("A", "B", "C"), each = 3)
  expect_null(category_contrast_stats(totals, condition, .class_contrast()[0, ]))
  contrasts <- data.frame(label = c("B_vs_A", "C_vs_A"), expression = c("B - A", "C - A"),
                          num = c("B", "C"), den = c("A", "A"), stringsAsFactors = FALSE)
  res <- category_contrast_stats(totals, condition, contrasts)
  expect_identical(res$contrast, rep(c("B_vs_A", "C_vs_A"), each = 2))
  expect_identical(res$category, rep(c("x", "y"), 2))
})


# --- brackets -------------------------------------------------------------------

test_that("brackets are drawn for FDR < 0.05, never for a raw p-value", {
  skip_if_not_installed("ggplot2")
  long <- data.frame(category = rep(c("x", "y"), each = 6),
                     group = rep(rep(c("A", "B"), each = 3), 2),
                     value = c(1, 2, 3, 4, 5, 6, 3, 2, 1, 3, 2, 1),
                     stringsAsFactors = FALSE)
  stats <- data.frame(category = c("x", "y"), contrast = "B_vs_A", num = "B", den = "A",
                      log2FC = c(1, 0), p_value = c(0.01, 0.04), fdr = c(0.2, 0.08),
                      stringsAsFactors = FALSE)
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))

  p <- plot_group_bars_stats(long, stats, "t", "y")
  expect_false("GeomSegment" %in% geoms(p))

  stats$fdr <- c(0.004, 0.08)
  p <- plot_group_bars_stats(long, stats, "t", "y")
  expect_true("GeomSegment" %in% geoms(p))
  text_layer <- p$layers[[which(geoms(p) == "GeomText")]]
  expect_identical(text_layer$data$lab, "**")
  expect_identical(as.character(text_layer$data$category), "x")

  expect_identical(fdr_stars(c(0.0005, 0.005, 0.03, 0.05, NA)), c("***", "**", "*", "", ""))
})

test_that("one class FDR cutoff, unchanged at 0.05, draws brackets and colours the ORA plot", {
  skip_if_not_installed("ggplot2")
  expect_identical(lipid_class_fdr_cutoff(), 0.05)

  # The cutoff is strict: an FDR equal to it is not significant.
  long <- data.frame(category = rep(c("x", "y"), each = 6),
                     group = rep(rep(c("A", "B"), each = 3), 2),
                     value = c(1, 2, 3, 4, 5, 6, 3, 2, 1, 3, 2, 1),
                     stringsAsFactors = FALSE)
  stats <- data.frame(category = c("x", "y"), contrast = "B_vs_A", num = "B", den = "A",
                      log2FC = c(1, 1), p_value = c(0.01, 0.01), fdr = c(0.049, 0.05),
                      stringsAsFactors = FALSE)
  p <- plot_group_bars_stats(long, stats, "t", "y")
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  text_layer <- p$layers[[which(geoms == "GeomText")]]
  expect_identical(as.character(text_layer$data$category), "x")

  # The ORA colours keep their labels.
  ora <- data.frame(contrast = "B_vs_A", expression = "B - A",
                    direction = c("Up", "Up", "Down"), lipid_class = c("PC", "PE", "TG"),
                    n_class = 5L, n_changed = c(3L, 1L, 2L), n_changed_total = 6L,
                    pct_class_changed = 20, expected = 1, odds_ratio = 2,
                    p_value = c(0.001, 0.03, 0.5), fdr = c(0.01, 0.2, 0.6),
                    stringsAsFactors = FALSE)
  p_ora <- plot_class_ora_contrast(ora, "t")
  expect_identical(as.character(p_ora$data$sig),
                   c("FDR < 0.05", "p < 0.05 (FDR >= 0.05)", "n.s."))
})

test_that("a bracket sits on its own category when a listed category is absent", {
  skip_if_not_installed("ggplot2")
  # Real data rarely has short chains: two of the four length categories occur.
  present <- c("LCFA (13-21 C)", "VLCFA (>=22 C)")
  long <- data.frame(category = rep(present, each = 6),
                     group = rep(rep(c("A", "B"), each = 3), 2),
                     value = c(1, 2, 3, 4, 5, 6, 3, 2, 1, 3, 2, 1),
                     stringsAsFactors = FALSE)
  stats <- data.frame(category = present, contrast = "B_vs_A", num = "B", den = "A",
                      log2FC = c(1, 0), p_value = c(0.001, 0.9), fdr = c(0.002, 0.9),
                      stringsAsFactors = FALSE)
  p <- plot_group_bars_stats(long, stats, "t", "y", cat_levels = .chain_length_levels)
  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  seg <- p$layers[[which(geoms == "GeomSegment")]]$data
  # LCFA is the first category drawn, so its bracket spans x = 1 -/+ 0.2.
  expect_equal(c(seg$xmin, seg$xmax), c(1.2, 0.8))
  expect_identical(levels(p$data$category), present)
})


# --- context --------------------------------------------------------------------

test_that("lipid_class_context() uses the DE labels and refuses what it cannot match", {
  ctx0 <- .class_ctx()
  pre <- list(expr_norm_lin = ctx0$mat,
              meta = data.frame(sample_id = colnames(ctx0$mat), condition = ctx0$condition,
                                stringsAsFactors = FALSE))
  config <- function(contrasts) list(modes = list(lipidomics = list(
    effects = list(samples = "sample_id"),
    de = list(condition_column = "condition", contrasts = contrasts))))

  ctx <- lipid_class_context(pre, config(list("B - A")))
  expect_identical(ctx$contrasts, .class_contrast())
  expect_identical(ctx$condition, ctx0$condition)

  expect_error(lipid_class_context(pre, config(list("C - A"))), "not found")
  expect_error(lipid_class_context(pre, config(list("B - A")),
                                   de_res = list(de_tables = list(other = 1))),
               "without a differential-analysis table")
  expect_identical(nrow(lipid_class_context(pre, config(NULL))$contrasts), 0L)
  # Differential analysis switched off returns no tables: nothing to match.
  expect_identical(
    lipid_class_context(pre, config(list("B - A")),
                        de_res = list(summary_df = NULL, method = NULL))$contrasts,
    .class_contrast())

  # Never the raw matrix.
  pre$expr_norm_lin <- NULL
  pre$expr_filt <- ctx0$mat
  expect_error(lipid_class_context(pre, config(list("B - A"))), "expr_norm_lin")
})


# --- directional ORA ------------------------------------------------------------

#' Twelve lipids: PC x 5 (three up), PE x 4 (one down), TG x 3 (none).
.class_ora_inputs <- function() {
  ids <- c(paste0("PC", 1:5), paste0("PE", 1:4), paste0("TG", 1:3))
  pass <- c(1, 1, 1, 0, 0,  1, 0, 0, 0,  0, 0, 0)
  fc   <- c(2, 3, 2, 1.1, -1.1,  -4, 1.2, -1.2, 1.1,  1.1, -1.1, 1.2)
  list(
    de_res = list(summary_df = data.frame(feature_id = ids, `pass.B_vs_A` = pass,
                                          `linearFC.B_vs_A` = fc, check.names = FALSE,
                                          stringsAsFactors = FALSE)),
    annotation = data.frame(feature_id = ids, lipid_class = sub("[0-9]+$", "", ids),
                            stringsAsFactors = FALSE))
}

test_that("the directional class ORA matches the hypergeometric tail", {
  inp <- .class_ora_inputs()
  ora <- lipid_class_ora_by_contrast(inp$de_res, inp$annotation, .class_contrast())
  expect_identical(nrow(ora), 6L)   # 3 classes x 2 directions
  row <- function(dir, cl) ora[ora$direction == dir & ora$lipid_class == cl, ]

  pc_up <- row("Up", "PC")
  expect_identical(pc_up$n_class, 5L)
  expect_identical(pc_up$n_changed, 3L)
  expect_identical(pc_up$n_changed_total, 3L)
  expect_equal(pc_up$expected, 1.25)
  # P(X >= 3) drawing 3 of 12 with 5 in the class = C(5,3) / C(12,3).
  expect_equal(pc_up$p_value, 10 / 220)
  expect_equal(pc_up$p_value, stats::phyper(2, 5, 7, 3, lower.tail = FALSE))
  # The other two Up tests have no hit (p = 1): BH over the three classes.
  expect_equal(pc_up$fdr, 3 * 10 / 220)

  pe_down <- row("Down", "PE")
  expect_identical(pe_down$n_changed, 1L)
  expect_equal(pe_down$p_value, stats::phyper(0, 4, 8, 1, lower.tail = FALSE))
  expect_identical(row("Down", "PC")$n_changed, 0L)

  # A class below the minimum size is not tested but stays in the universe.
  ora5 <- lipid_class_ora_by_contrast(inp$de_res, inp$annotation, .class_contrast(),
                                      min_class = 4)
  expect_setequal(ora5$lipid_class, c("PC", "PE"))
  expect_equal(ora5$p_value[ora5$direction == "Up" & ora5$lipid_class == "PC"], 10 / 220)
})

test_that("the ORA and the structure map refuse a contrast the DE summary lacks", {
  inp <- .class_ora_inputs()
  other <- data.frame(label = "B-A", expression = "B - A", num = "B", den = "A",
                      stringsAsFactors = FALSE)
  expect_error(lipid_class_ora_by_contrast(inp$de_res, inp$annotation, other), "B-A")
  expect_null(lipid_class_ora_by_contrast(inp$de_res, inp$annotation, other[0, ]))
  row_data <- data.frame(feature_id = inp$annotation$feature_id, total_carbons = 34,
                         total_double_bonds = 1)
  expect_error(lipid_structure_map_data(inp$de_res, "B-A", row_data, inp$annotation), "B-A")
})


# --- structure map --------------------------------------------------------------

test_that("the structure map takes 'changed' from the DE pass flag", {
  inp <- .class_ora_inputs()
  sdf <- inp$de_res$summary_df
  # Significant-looking statistics that the pass flag does not follow: the map
  # must not re-derive significance from them.
  sdf[["pvalue.B_vs_A"]]  <- 1e-6
  sdf[["padj.B_vs_A"]]    <- 1e-6
  fc <- sdf[["linearFC.B_vs_A"]]
  de_res <- list(summary_df = sdf, de_tables = list(B_vs_A = data.frame(
    feature_id = sdf$feature_id, logFC = sign(fc) * log2(abs(fc)),
    P.Value = 1e-6, adj.P.Val = 1e-6, stringsAsFactors = FALSE)))
  row_data <- data.frame(feature_id = sdf$feature_id,
                         total_carbons = c(32, 34, 36, 38, 40, 34, 36, 38, 40, 50, 52, NA),
                         total_double_bonds = c(0, 1, 2, 4, 6, 1, 2, 4, 6, 1, 2, 3),
                         stringsAsFactors = FALSE)
  map <- lipid_structure_map_data(de_res, "B_vs_A", row_data, inp$annotation)
  # TG has no changed lipid (and one lipid without chain totals): not shown.
  expect_setequal(unique(map$lipid_class), c("PC", "PE"))
  expect_identical(map$changed, sdf[["pass.B_vs_A"]][match(map$feature_id, sdf$feature_id)] == 1)
  expect_equal(map$logFC[map$feature_id == "PC2"], log2(3))
  expect_equal(map$logFC[map$feature_id == "PE1"], -2)

  skip_if_not_installed("ggplot2")
  p <- plot_lipid_structure_map(map, title = "t")
  expect_s3_class(p, "ggplot")
  expect_identical(attr(p, "n_panels"), 2L)
  expect_null(plot_lipid_structure_map(NULL))
})

test_that("the structure map keeps the full-precision logFC and joins by feature_id", {
  ids <- paste0("PC", 1:4)
  # Log2 fold changes that three significant digits of a linear fold change
  # cannot carry, in a DE table whose rows are in another order than the
  # summary and the annotations.
  exact <- stats::setNames(c(1.23456789, -0.98765432, 0.31415926, -2.71828182), ids)
  linear <- signif(ifelse(exact >= 0, 2^exact, -(2^abs(exact))), 3)
  expect_gt(max(abs(sign(linear) * log2(abs(linear)) - exact)), 1e-4)

  de_res <- list(
    summary_df = data.frame(feature_id = ids, `linearFC.B_vs_A` = unname(linear),
                            `pass.B_vs_A` = c(1, 0, 0, 1), check.names = FALSE,
                            stringsAsFactors = FALSE),
    de_tables = list(B_vs_A = data.frame(feature_id = rev(ids), logFC = unname(rev(exact)),
                                         stringsAsFactors = FALSE)))
  shuffled <- c(3, 1, 4, 2)
  row_data <- data.frame(feature_id = ids[shuffled], total_carbons = c(36, 32, 38, 34),
                         total_double_bonds = c(2, 0, 4, 1), stringsAsFactors = FALSE)
  annotation <- data.frame(feature_id = ids[c(2, 4, 1, 3)], lipid_class = "PC",
                           stringsAsFactors = FALSE)

  map <- lipid_structure_map_data(de_res, "B_vs_A", row_data, annotation)
  by_id <- function(col) stats::setNames(map[[col]], map$feature_id)[ids]
  expect_identical(by_id("logFC"), exact)
  expect_identical(by_id("changed"), stats::setNames(c(TRUE, FALSE, FALSE, TRUE), ids))
  expect_identical(by_id("total_carbons"), stats::setNames(c(32, 34, 36, 38), ids))
  expect_identical(by_id("total_double_bonds"), stats::setNames(c(0, 1, 2, 4), ids))

  # A DE summary without the contrast's table is refused, not approximated.
  expect_error(lipid_structure_map_data(list(summary_df = de_res$summary_df), "B_vs_A",
                                        row_data, annotation), "B_vs_A")
})


# --- class correlation ----------------------------------------------------------

test_that("class correlation is computed on the class abundance totals", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("limma")
  ctx <- .class_ctx()
  ab  <- class_abundance_analysis(ctx, .class_annotation(ctx))
  expect_identical(rownames(ab$totals), c("PC", "SPB", "TG"))
  expect_equal(ab$totals["PC", ], ctx$mat[1, ] + ctx$mat[2, ])
  expect_identical(ab$n_lipids$n_lipids, c(2L, 1L, 1L))

  res <- lipid_class_correlation(ab$totals)
  expect_equal(res$cor, stats::cor(t(log2(ab$totals + 1))))
  expect_s3_class(res$plot, "ggplot")
  expect_null(suppressMessages(lipid_class_correlation(ab$totals[1, , drop = FALSE])))
})

.cor_totals <- function() {
  withr::with_seed(3, matrix(stats::rlnorm(5 * 8, meanlog = 5), nrow = 5,
                             dimnames = list(paste0("C", 1:5), paste0("s", 1:8))))
}

.dendro_layers <- function(p) {
  Filter(function(l) "dendro" %in% names(l$data), p$layers)
}

test_that("class correlation is ordered by complete-linkage clustering on 1 - r", {
  skip_if_not_installed("ggplot2")
  totals <- .cor_totals()
  res <- lipid_class_correlation(totals)
  r  <- stats::cor(t(log2(totals + 1)))
  hc <- stats::hclust(stats::as.dist(1 - r), method = "complete")

  # The matrix is the one computed, in input order; only the figure is reordered.
  expect_equal(res$cor, r)
  expect_true(res$clustered)
  expect_identical(res$excluded, character(0))
  expect_s3_class(res$plot, "ggplot")
  ord <- rownames(r)[hc$order]
  expect_identical(levels(res$plot$data$Class1), ord)
  expect_identical(levels(res$plot$data$Class2), rev(ord))
})

test_that("dendrogram leaves sit on the heatmap tiles on both axes", {
  skip_if_not_installed("ggplot2")
  totals <- .cor_totals()
  res <- lipid_class_correlation(totals)
  d   <- res$plot$data
  dendro <- .dendro_layers(res$plot)
  expect_length(dendro, 2)
  top   <- dendro[[1]]$data
  right <- dendro[[2]]$data
  n <- nrow(totals)

  # One leg per class starts at the tree's base, one at each tile position.
  expect_equal(sort(top$x[top$y == min(top$y)]), seq_len(n))
  expect_equal(sort(right$y[right$x == min(right$x)]), seq_len(n))
  # Both trees lie outside the tiles (top above, right to the right).
  expect_true(all(c(top$y, top$yend) > n + 0.5))
  expect_true(all(c(right$x, right$xend) > n + 0.5))

  # The first two classes merged are joined where their tiles are, on each
  # axis; the y axis runs in reverse, so this also checks the reversal.
  hc   <- stats::hclust(stats::as.dist(1 - res$cor), method = "complete")
  pair <- rownames(res$cor)[-hc$merge[1, ]]
  bar_top <- top[top$y == top$yend, ]
  bar_top <- bar_top[which.min(bar_top$y), ]
  expect_equal(sort(c(bar_top$x, bar_top$xend)), sort(match(pair, levels(d$Class1))))
  bar_right <- right[right$x == right$xend, ]
  bar_right <- bar_right[which.min(bar_right$x), ]
  expect_equal(sort(c(bar_right$y, bar_right$yend)), sort(match(pair, levels(d$Class2))))
})

test_that("a class without a defined correlation is set aside, the rest still clustered", {
  skip_if_not_installed("ggplot2")
  totals <- .cor_totals()[1:4, ]
  totals["C2", ] <- 50  # constant total: no correlation with anything
  res <- suppressWarnings(lipid_class_correlation(totals))

  # Nothing is invented: the matrix keeps its NA, and so do the cells drawn.
  # Same `use` as the function: with the default ("everything") stats::cor()
  # puts 1 on the diagonal of a constant class, pairwise leaves it NA.
  expect_equal(res$cor, suppressWarnings(stats::cor(t(log2(totals + 1)),
                                                    use = "pairwise.complete.obs")))
  expect_true(all(is.na(res$cor["C2", ])))
  d <- res$plot$data
  expect_true(all(is.na(d$correlation[d$Class1 == "C2" | d$Class2 == "C2"])))

  keep <- c("C1", "C3", "C4")
  hc <- stats::hclust(stats::as.dist(1 - res$cor[keep, keep]), method = "complete")
  expect_true(res$clustered)
  expect_identical(res$excluded, "C2")
  expect_identical(levels(d$Class1), c(keep[hc$order], "C2"))
  # The trees have a leaf for each clustered class only.
  top <- .dendro_layers(res$plot)[[1]]$data
  expect_equal(sort(top$x[top$y == min(top$y)]), seq_along(keep))

  # One class left to cluster: no clustering, no trees, input order.
  two <- suppressWarnings(lipid_class_correlation(totals[c("C1", "C2"), ]))
  expect_false(two$clustered)
  expect_identical(two$excluded, "C2")
  expect_identical(levels(two$plot$data$Class1), c("C1", "C2"))
  expect_length(.dendro_layers(two$plot), 0)
})


# --- per-contrast figures -------------------------------------------------------

test_that("with more than two groups each contrast gets its own figure", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("limma")
  totals <- withr::with_seed(8, matrix(stats::rnorm(18, 100, 10), nrow = 2,
                                       dimnames = list(c("x", "y"), paste0("s", 1:9))))
  totals["x", 7:9] <- totals["x", 7:9] * 4
  ctx <- list(condition = rep(c("A", "B", "C"), each = 3), groups = c("A", "B", "C"),
              contrasts = data.frame(label = c("B_vs_A", "C_vs_A"),
                                     expression = c("B - A", "C - A"),
                                     num = c("B", "C"), den = c("A", "A"),
                                     stringsAsFactors = FALSE))
  stats <- category_contrast_stats(totals, ctx$condition, ctx$contrasts)
  make_plot <- function(long, stats, suffix) {
    plot_group_bars_stats(long, stats, paste0("t", suffix), "y")
  }
  figs <- .class_bar_figs(category_long(totals, ctx$condition), stats, ctx, make_plot,
                          size = c(6, 4))
  expect_identical(names(figs), c("all", "B_vs_A", "C_vs_A"))
  expect_identical(levels(figs$all$plot$data$group), c("A", "B", "C"))
  # Only the two groups of the contrast, numerator first, with its own title.
  expect_identical(levels(figs$C_vs_A$plot$data$group), c("C", "A"))
  expect_identical(figs$C_vs_A$plot$labels$title, "t - C - A")
  # Brackets come from that contrast's FDR only.
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))
  sig <- stats$fdr < 0.05
  expect_identical("GeomSegment" %in% geoms(figs$C_vs_A$plot), any(sig[stats$contrast == "C_vs_A"]))
  expect_identical("GeomSegment" %in% geoms(figs$B_vs_A$plot), any(sig[stats$contrast == "B_vs_A"]))

  # Two groups: the all-groups figure is the contrast.
  ctx2 <- list(groups = c("A", "B"), contrasts = ctx$contrasts[1, ])
  two <- category_long(totals[, 1:6], ctx$condition[1:6])
  expect_identical(names(.class_bar_figs(two, NULL, ctx2, make_plot, size = c(6, 4))), "all")
})

test_that("faceted bars can show each sample as a point, jittered sideways only", {
  skip_if_not_installed("ggplot2")
  totals <- rbind(PC = c(100, 105, 95, 300, 310, 600),
                  TG = c(50, 52, 48, 51, 49, 50))
  colnames(totals) <- paste0("s", 1:6)
  long  <- category_long(totals, rep(c("A", "B"), each = 3))
  # Hand-made statistics: only PC carries a bracket.
  stats <- data.frame(category = "PC", contrast = "B_vs_A", num = "B", den = "A",
                      fdr = 0.001, stringsAsFactors = FALSE)
  geoms <- function(p) vapply(p$layers, function(l) class(l$geom)[1], character(1))

  plain <- plot_group_bars_stats(long, stats, "t", "y", x_is_category = FALSE)
  p     <- plot_group_bars_stats(long, stats, "t", "y", x_is_category = FALSE, points = TRUE)
  expect_false("GeomPoint" %in% geoms(plain))
  expect_true("GeomPoint" %in% geoms(p))
  # The bars still show the same group means and SE.
  expect_equal(p$data, plain$data)

  i  <- which(geoms(p) == "GeomPoint")
  b1 <- ggplot2::layer_data(p, i)
  b2 <- ggplot2::layer_data(p, i)
  expect_identical(b1$x, b2$x)                      # seeded: the same every time
  expect_equal(sort(b1$y), sort(long$value))        # no vertical jitter
  expect_true(all(abs(b1$x - round(b1$x)) <= 0.15)) # stays on its own bar
  expect_true(all(is.na(b1$colour) | b1$colour == "black"))

  # The bracket clears the highest sample once the samples are drawn.
  seg <- function(q) ggplot2::layer_data(q, which(geoms(q) == "GeomSegment"))
  expect_true(all(seg(p)$y > max(totals["PC", ])))
  expect_true(all(seg(p)$y > seg(plain)$y))

  # Dodged bars have no point overlay.
  expect_error(plot_group_bars_stats(long, NULL, "t", "y", points = TRUE), "faceted")
})


# --- module: one source for tables, figures and files ---------------------------

test_that("the module computes each analysis once and writes what it returns", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("limma")
  config <- load_config(testthat::test_path("fixtures", "test_lipidomics_config.yaml"))
  config$project$dir <- normalizePath(testthat::test_path("..", ".."))
  out_dir <- withr::local_tempdir()
  pre    <- suppressMessages(preprocess_lipidomics(load_lipidomics_inputs(config), config))
  de_res <- suppressMessages(mod_lipidomics_de(pre, config, out_dir))
  res    <- suppressMessages(mod_lipidomics_class_analysis(pre, de_res, config, out_dir))

  # No legacy result alongside the new one.
  expect_false(any(c("class_comp", "chain_sat", "chain_len", "chain_profiles",
                     "class_ora", "plots", "v2") %in% names(res)))

  # Every file is written once, under its own name.
  expect_true(all(file.exists(res$files)))
  expect_identical(anyDuplicated(basename(res$files)), 0L)

  # The TSV is the table the figure was drawn from.
  on_disk <- as.data.frame(readr::read_tsv(
    res$files[basename(res$files) == "lipid_class_abundance_stats.tsv"],
    show_col_types = FALSE))
  expect_identical(on_disk$category, res$abundance$stats$category)
  expect_equal(on_disk$fdr, res$abundance$stats$fdr)
  # ... and the figure shows the means of the totals that were tested.
  drawn <- res$abundance$figs$all$plot$data
  expect_s3_class(res$abundance$figs$all$plot, "ggplot")
  cl <- rownames(res$abundance$totals)[1]
  for (g in unique(res$abundance$long$group)) {
    samples <- unique(res$abundance$long$sample[res$abundance$long$group == g])
    expect_equal(drawn$mean[drawn$category == cl & drawn$group == g],
                 mean(res$abundance$totals[cl, samples]), info = g)
  }
  # Class abundance, and only it, shows the samples: those of the totals.
  has_points <- function(p) any(vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"),
                                       logical(1)))
  for (nm in names(res$abundance$figs)) {
    expect_true(has_points(res$abundance$figs[[nm]]$plot), info = nm)
  }
  pts <- Filter(function(l) inherits(l$geom, "GeomPoint"),
                res$abundance$figs$all$plot$layers)[[1]]$data
  expect_setequal(pts$sample, colnames(res$abundance$totals))
  if (!is.null(res$saturation)) expect_false(has_points(res$saturation$figs$all$plot))
  # The correlation is computed on those same totals.
  expect_equal(res$correlation$cor, stats::cor(t(log2(res$abundance$totals + 1))))

  # The contrast carries the label differential analysis used.
  expect_true(all(res$contrasts$label %in% names(de_res$de_tables)))
  expect_identical(unique(res$abundance$stats$contrast), res$contrasts$label)

  # One class vocabulary: the module's classes are the ones stored in
  # row_data, which is what the final results workbook exports. Replacing Name
  # with display names (annotate_lipid_row_data()) does not move them.
  expect_true(all(c("shorthand_name", "lipid_class") %in% colnames(pre$row_data)))
  expect_setequal(res$class_summary$lipid_class, unique(pre$row_data$lipid_class))
  expect_identical(lipid_annotation(annotate_lipid_row_data(pre$row_data)), res$annotation)
  expect_identical(res$coverage$shorthand_source, pre$info$shorthand_source)

  # Coverage: every lipid is accounted for, and contributing lipids are a
  # subset of resolved ones.
  cov <- res$coverage
  expect_identical(sum(cov$by_status$n_lipids), cov$n_lipids)
  expect_lte(cov$n_contributing, cov$n_resolved)
  expect_lte(cov$n_resolved, cov$n_lipids)
  expect_identical(cov$n_chain_occurrences, sum(res$chains$fatty))

  # Summary consumers read these two.
  expect_identical(nrow(res$class_summary), nrow(res$abundance$totals))
  stats <- suppressMessages(collect_lipid_pipeline_stats(
    config, pre, de_res, feature_sel_res = NULL, class_res = res))
  expect_identical(stats$lipid_class$n_classes, nrow(res$abundance$totals))
})
