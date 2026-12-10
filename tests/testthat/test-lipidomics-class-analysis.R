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
  resolve_lipid_annotation(data.frame(feature_id = rownames(ctx$mat),
                                      stringsAsFactors = FALSE))
}


# --- chain parser ---------------------------------------------------------------

test_that("parse_shorthand_chains() reads chains, types and sum compositions", {
  chains <- function(name, cls = NULL) {
    out <- parse_shorthand_chains(name, cls)
    paste(out$type, out$chain, collapse = " + ")
  }
  expect_identical(chains("PC 16:0_18:1"), "acyl 16:0 + acyl 18:1")
  expect_identical(chains("TG 16:0_18:1_18:2"), "acyl 16:0 + acyl 18:1 + acyl 18:2")
  expect_identical(chains("PE O-18:1/20:4"), "ether (O-) 18:1 + acyl 20:4")
  expect_identical(chains("PE P-18:0/22:6"), "plasmalogen (P-) 18:0 + acyl 22:6")
  expect_identical(chains("Cer 18:1;O2/16:0"), "sphingoid base 18:1 + acyl 16:0")
  expect_identical(chains("SM d18:1/24:1"), "sphingoid base 18:1 + acyl 24:1")
  expect_identical(chains("HexCer 18:1;O2/24:0;O"), "sphingoid base 18:1 + acyl 24:0")
  expect_identical(chains("SE 27:1/18:1"), "sterol 27:1 + acyl 18:1")
  expect_identical(chains("ST 27:1;O"), "sterol 27:1")
  expect_identical(chains("SPB 18:1;O2"), "sphingoid base 18:1")
  expect_identical(chains("CAR 14:0"), "acyl 14:0")
  expect_identical(chains("LPC 18:1"), "acyl 18:1")
  # A repeated chain is two chains.
  expect_identical(chains("PC 16:0_16:0"), "acyl 16:0 + acyl 16:0")
  # A make.unique() suffix is not a chain.
  expect_identical(chains("PC 16:0_18:1_1"), "acyl 16:0 + acyl 18:1")

  # Sum composition of a multi-chain class, and names that are not shorthand.
  for (name in c("PC 34:1", "TG 52:3", "Cer 34:1;O2", "Co(Q8)", "PC(16:0_18:1)", "", NA)) {
    out <- parse_shorthand_chains(name)
    expect_identical(nrow(out), 0L, info = name)
    expect_false(attr(out, "resolved"), info = name)
  }
  expect_true(attr(parse_shorthand_chains("PC 16:0_18:1"), "resolved"))
  expect_identical(parse_shorthand_chains("Cer 18:1;O2/16:0")$mod, c(";O2", ""))
})

test_that("chain categories follow the standard cut-offs", {
  expect_identical(chain_length_category(c(4, 5, 6, 12, 13, 21, 22, NA)),
                   c("SCFA (<=5 C)", "SCFA (<=5 C)", "MCFA (6-12 C)", "MCFA (6-12 C)",
                     "LCFA (13-21 C)", "LCFA (13-21 C)", "VLCFA (>=22 C)", NA))
  expect_identical(chain_saturation_category(c(0, 1, 2, 6, NA)),
                   c("SFA (0 DB)", "MUFA (1 DB)", "PUFA (>=2 DB)", "PUFA (>=2 DB)", NA))
})


# --- annotation resolution ------------------------------------------------------

test_that("resolve_lipid_annotation() finds the shorthand column without requiring one", {
  # An identifier as feature_id and display names in Name: neither is parsed.
  rd <- data.frame(
    feature_id     = c("F001", "F002", "F003", "F004"),
    Name           = c("Phosphatidylcholine (16:0_18:1)", "Hexosylceramide (18:1;O2/16:0)",
                       "Co(Q8)", "Sphingoid base (18:1;O2)"),
    Name_Shorthand = c("PC 16:0_18:1", "HexCer 18:1;O2/16:0", "Co(Q8)", "SPB 18:1;O2"),
    lipid_class    = c("PC", "Hex1Cer", "Co", "SPH"),
    stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_identical(attr(ann, "source"), "Name_Shorthand")
  expect_identical(ann$feature_id, rd$feature_id)
  expect_identical(ann$shorthand, rd$Name_Shorthand)
  # The class comes from the shorthand; a name without a prefix is its own class.
  expect_identical(ann$lipid_class, c("PC", "HexCer", "Co(Q8)", "SPB"))

  # A Family column names the class of a name without a prefix.
  rd$Family <- c("PC", "HexCer", "Coenzyme Q", "SPB")
  expect_identical(resolve_lipid_annotation(rd)$lipid_class,
                   c("PC", "HexCer", "Coenzyme Q", "SPB"))
})

test_that("resolve_lipid_annotation() falls back to feature_id, then to nothing", {
  # translated_csv after annotation: Name holds display names, feature_id the
  # (made-unique) shorthand.
  rd <- data.frame(
    feature_id = c("PC 16:0_18:1", "PC 16:0_18:1_1", "LPC 16:0"),
    Name       = c("Phosphatidylcholine (16:0_18:1)", "Phosphatidylcholine (16:0_18:1_1)",
                   "Lysophosphatidylcholine (16:0)"),
    stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_identical(attr(ann, "source"), "feature_id")
  expect_identical(ann$lipid_class, c("PC", "PC", "LPC"))
  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_contributing"), 3L)
  expect_identical(chains$chain[chains$feature_id == "PC 16:0_18:1_1"], c("16:0", "18:1"))

  # Nothing looks like shorthand: no source, classes as they were, no chains.
  rd <- data.frame(feature_id = c("PC(16:0_18:1)+H", "TG(52:3)+NH4"),
                   lipid_class = c("PC", "TG"), stringsAsFactors = FALSE)
  ann <- resolve_lipid_annotation(rd)
  expect_true(is.na(attr(ann, "source")))
  expect_identical(ann$lipid_class, c("PC", "TG"))
  expect_identical(attr(lipid_chain_table(ann), "n_resolved"), 0L)
})

test_that("a configured shorthand column is used as given, and must exist", {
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


# --- coverage -------------------------------------------------------------------

test_that("resolved lipids and lipids contributing fatty chains are counted apart", {
  ann <- data.frame(
    feature_id  = paste0("F", 1:7),
    shorthand   = c("PC 16:0_16:0",       # two fatty chains
                    "Cer 18:1;O2/16:0",   # base + one fatty chain
                    "SPB 18:1;O2",        # base only: resolved, contributes nothing
                    "ST 27:1;O",          # sterol only: resolved, contributes nothing
                    "PC 34:1",            # sum composition: not resolved
                    "OAHFA 18:1/32:1",    # parsed, but the class is left out
                    "Co(Q8)"),            # not shorthand
    lipid_class = c("PC", "Cer", "SPB", "ST", "PC", "OAHFA", "Co(Q8)"),
    stringsAsFactors = FALSE)
  chains <- lipid_chain_table(ann)
  expect_identical(attr(chains, "n_lipids"), 7L)
  expect_identical(attr(chains, "n_resolved"), 5L)
  expect_identical(attr(chains, "n_contributing"), 2L)
  expect_identical(attr(chains, "n_chain_occurrences"), 3L)
  expect_false(any(chains$fatty[chains$lipid_class == "OAHFA"]))
  expect_identical(chains$feature_id[chains$fatty], c("F1", "F1", "F2"))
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
  chains <- lipid_chain_table(resolve_lipid_annotation(
    data.frame(feature_id = rownames(mat), stringsAsFactors = FALSE)))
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
  sdf[["AveExpr.B_vs_A"]] <- 10
  de_res <- list(summary_df = sdf)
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
  expect_s3_class(res$abundance$figs$all$plot, "ggplot")

  # The contrast carries the label differential analysis used.
  expect_true(all(res$contrasts$label %in% names(de_res$de_tables)))
  expect_identical(unique(res$abundance$stats$contrast), res$contrasts$label)

  # Coverage: contributing lipids are a subset of resolved ones.
  cov <- res$coverage
  expect_lte(cov$n_contributing, cov$n_resolved)
  expect_lte(cov$n_resolved, cov$n_lipids)
  expect_identical(cov$n_chain_occurrences, sum(res$chains$fatty))

  # Summary consumers read these two.
  expect_identical(nrow(res$class_summary), nrow(res$abundance$totals))
  stats <- suppressMessages(collect_lipid_pipeline_stats(
    config, pre, de_res, feature_sel_res = NULL, class_res = res))
  expect_identical(stats$lipid_class$n_classes, nrow(res$abundance$totals))
})
