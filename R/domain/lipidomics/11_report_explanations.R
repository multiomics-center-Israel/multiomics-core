# R/domain/lipidomics/11_report_explanations.R
#
# Text of the collapsible "What is this? How to read it" boxes of the
# lipidomics report: what an analysis measures, how to read its figures and
# tables, and where it stops.
#
# Each text describes what the current pipeline does, so a text changes with
# the code it describes. The boxes of the Lipid Class Analysis section hold the
# explanations that were validated together with that analysis. Feature
# selection, biomarker discovery and the pathway analysis are exploratory and
# their boxes say so.
#
# Bodies are HTML. They must not contain "--": a section whose module did not
# run is wrapped in an HTML comment by the template.


# The significance rule of the run, as one sentence. The thresholds are the ones
# lipid_de_thresholds() resolved for the run; nothing is defaulted here.
.explain_de_rule <- function(ctx) {
    thr <- ctx$thresholds
    if (is.null(thr)) return("The thresholds of this run are stated in Methods.")
    sprintf(paste0(
        "In this run a lipid is flagged when its %s p-value is below %s and its absolute log2 ",
        "fold change is at least %s (a fold change of at least %s)."),
        if (isTRUE(thr$use_adjusted_p)) "Benjamini-Hochberg adjusted" else "raw",
        format(thr$p_cutoff), format(signif(thr$log2fc_cutoff, 3)),
        format(signif(thr$linear_fc_cutoff, 3)))
}

.explain_de_test <- function(method, paired = FALSE) {
    if (isTRUE(paired)) return(lipid_de_test_name(method, paired = TRUE))
    switch(tolower(method %||% ""),
        limma        = "a moderated t-test (limma)",
        t_test       = "Welch's t-test",
        t_test_equal = "Student's t-test",
        wilcoxon     = "a Wilcoxon rank-sum test",
        "the configured test (see Methods)")
}

.guide_link <- paste0(" Abbreviations are explained in the <a href='#lipid-nomenclature-guide'>",
                      "Lipid Nomenclature Guide</a>.")


#' Text of one explanation box of the lipidomics report
#'
#' @param key Which box: "exec_summary", "module_status", "qc_pca",
#'   "qc_density", "qc_boxplots", "qc_pool_cv", "qc_heatmap", "qc_scree",
#'   "qc_loadings", "qc_donut", "qc_permanova", "de_overview", "de_explorer",
#'   "de_heatmaps", "clustering", "class_abundance", "chain_saturation",
#'   "chain_length", "chain_profiles", "class_correlation", "class_ora",
#'   "structure_map", "rf", "plsda", "biomarker" or "pathway".
#' @param ctx Facts of the run the text states: \code{de_method},
#'   \code{de_paired} (whether the run was paired) and
#'   \code{thresholds}, the result of \code{lipid_de_thresholds()}. Only the
#'   differential-analysis and Top DE heatmap boxes use them; when they are
#'   missing they point to Methods and state no rule.
#' @return HTML string, the body of the box.
#' @examples
#' lipid_report_explanation("qc_scree")
#' lipid_report_explanation("de_overview",
#'     list(de_method = "limma", thresholds = lipid_de_thresholds(list())))
lipid_report_explanation <- function(key, ctx = list()) {
    switch(key,
    exec_summary = paste0(
        "<p>The key numbers of the run, as it was configured. Nothing here changes with the ",
        "interactive controls further down.</p><ul>",
        "<li><b>Biological samples</b> and <b>Groups</b>: the samples that were compared and their ",
        "experimental groups. <b>QC / pool / blank samples</b> were used for quality control only: ",
        "they are in no group and in no statistical test.</li>",
        "<li><b>Lipid features analysed</b>: the features left after filtering. A feature is one row ",
        "of the input table. Its name is an annotation, and two features can carry the same lipid ",
        "name, so this is not a count of distinct lipid molecules.</li>",
        "<li><b>Lipid classes</b>: the distinct classes among those features, not counting features ",
        "whose class is <i>Unknown</i>.</li>",
        "<li><b>Significant features</b>: the features differential analysis flagged, under the rule ",
        "stated beside the count. With several contrasts the card counts each feature once, however ",
        "many contrasts flagged it; the lines below it count per contrast, so they can add up to more ",
        "than the card.</li></ul>",
        "<p>The counts are the pipeline's own flags, the ones the result tables and the Excel files ",
        "carry. A count of 0 means the analysis ran and flagged nothing; when differential analysis ",
        "did not run, the summary says so and shows no count.</p>"),
    module_status = paste0(
        "<p><i>Completed</i>: the module returned a result to this report. <i>Skipped</i>: it returned ",
        "none, because it is switched off in the configuration or because it could not run on this ",
        "data (for example an analysis that needs exactly two groups, or a missing package). A skipped ",
        "module has no section below.</p>"),
    qc_pca = paste0(
        "<p><b>Principal component analysis (PCA)</b> summarises all lipids of each sample into a few ",
        "axes (principal components) that capture the largest share of the variation. Each point is ",
        "one sample; samples that lie close together have similar overall profiles. The percentage on ",
        "an axis is the share of the total variance it explains. The PCA is computed on the working ",
        "matrix: normalized, transformed and scaled as configured.</p>",
        "<ul><li><b>What to look for:</b> replicates of a group lying together; QC pools, when shown, ",
        "lying close to each other, since they are injections of the same material; a single sample ",
        "far from all others, which is worth checking in its density curve and boxplot.</li>",
        "<li><b>Tabs:</b> <i>Static</i> shows PC1 against PC2 and PC1 against PC3, <i>With Sample ",
        "Names</i> the same with labels, <i>Interactive</i> lets you hover. When the data holds QC ",
        "samples, each is shown with and without them.</li></ul>",
        "<p><b>Limits:</b> PCA does not use the group labels and is not a test. Groups that separate ",
        "differ in the dominant variation of the data; groups that overlap can still differ in ",
        "individual lipids.</p>"),
    qc_density = paste0(
        "<p>One curve per sample: the distribution of its lipid intensities. The first plot shows ",
        "log2 of the raw intensities, where curves can be shifted against each other by differences ",
        "in sample amount or instrument response. The plots after it show the data after the ",
        "configured transform and normalization, where the curves should largely overlap. A sample ",
        "whose curve stays shifted or keeps a different shape is worth a second look.</p>"),
    qc_boxplots = paste0(
        "<p>One box per sample: the median (line), the middle half of its lipid intensities (box) and ",
        "their range (whiskers). The first plot shows log2 of the raw intensities; the plots after it ",
        "show the data after the configured transform and normalization, where medians and spreads ",
        "should be comparable between samples. When the working matrix is scaled per lipid, every ",
        "lipid is centred across samples, so that plot no longer shows intensity levels.</p>"),
    qc_pool_cv = paste0(
        "<p>QC pools are repeated injections of one mixture, so the variation between them is ",
        "analytical, not biological. For each lipid the coefficient of variation (CV = standard ",
        "deviation / mean) across the pools is computed; the curve is the distribution of these CVs ",
        "over all lipids.</p>",
        "<p>The 20% and 30% lines are commonly used reference limits for untargeted measurements. ",
        "They are drawn for orientation: this pipeline does not remove any lipid on the basis of its ",
        "pool CV. A lipid with a high pool CV is measured less reproducibly, which is worth knowing ",
        "when it appears among the results.</p>"),
    qc_heatmap = paste0(
        "<p>Pairwise distances between the samples, computed from the working matrix and ordered by ",
        "hierarchical clustering. Samples with similar overall profiles end up next to each other, so ",
        "replicates of a group are expected to form blocks. A sample that is distant from every other ",
        "sample is a possible outlier. Like the PCA, this is a description of overall similarity and ",
        "not a test.</p>"),
    qc_scree = paste0(
        "<p>The share of the total variance explained by each principal component. When the first two ",
        "components explain a large share, the two-dimensional PCA plot is a fair summary of the ",
        "data; when the variance is spread over many components, differences between groups may lie ",
        "in components the PCA plot does not show.</p>"),
    qc_loadings = paste0(
        "<p>Which lipids drive the PCA: each point is a lipid, placed by its contribution (loading) to ",
        "PC1 and PC2. Lipids far from the centre contribute most to the separation of samples along ",
        "that axis; the 20 strongest are labelled. A loading describes the direction of variation in ",
        "the whole dataset. It is not a test of a difference between groups.</p>"),
    qc_donut = paste0(
        "<p>The share of each lipid category in the summed intensity of a group. Categories are the ",
        "LIPID MAPS categories the pipeline's class dictionary assigns to each lipid class; a class ",
        "the dictionary does not define is shown as <i>Unknown</i>.</p>",
        "<p><b>Limits:</b> the shares are shares of summed peak areas. Response factors differ between ",
        "lipid classes, so they are not molar proportions and say little about how much of each ",
        "category the sample contains. They are comparable between groups, not between categories.</p>"),
    qc_permanova = paste0(
        "<p><b>PERMANOVA</b> tests whether the groups differ in their overall lipid profile: the ",
        "statistical counterpart of a separation seen in the PCA. It is computed on Euclidean ",
        "distances between the biological samples of the working matrix. <b>R&sup2;</b> is the share ",
        "of the variation between samples attributable to the group factor; the p-value comes from ",
        "permuting the group labels. For this test a missing value is replaced by the median of its ",
        "lipid.</p>",
        "<p><b>Limits:</b> it is an omnibus test: it says that groups differ, not which ones or in ",
        "which lipids. It also responds to groups that differ in their spread and not in their ",
        "centre. This report includes no test of dispersion, so a significant result alone cannot ",
        "tell the two apart.</p>"),
    de_overview = paste0(
        "<p><b>Differential analysis</b> tests every lipid separately for a difference between the ",
        "two groups of each contrast, here with ", .explain_de_test(ctx$de_method, ctx$de_paired), ". <b>logFC</b> is ",
        "the log2 fold change: +1 means twice as high in the first group of the contrast, &minus;1 half ",
        "as high. <b>P.Value</b> is the raw p-value; <b>adj.P.Val</b> is the Benjamini-Hochberg ",
        "adjusted p-value, which limits the expected share of false positives among the lipids called ",
        "significant. ", .explain_de_rule(ctx), "</p>",
        "<div style='display:flex;gap:16px;align-items:center;flex-wrap:wrap'>", lipid_svg_volcano(),
        "<div style='flex:1;min-width:260px'><p><b>Volcano plot:</b> each point is a lipid. Right of ",
        "the centre it is higher in the first group, left lower; the higher up, the smaller its ",
        "p-value. The dashed lines are the cutoffs, and coloured points lie beyond both. The static ",
        "plots are drawn once with the raw and once with the adjusted p-value; the interactive plot ",
        "lets you hover and search.</p>",
        "<p><b>Tables:</b> the top lipids and the full results can be filtered and downloaded. ",
        "<i>Direction</i> is Up or Down for the lipids the pipeline flagged (higher or lower in the ",
        "first group of the contrast) and NS for every other lipid.</p></div></div>",
        lipid_sketch_caption_volcano(),
        "<p><b>Cutoff panel</b> (top of this section): it recolours the interactive plots and updates ",
        "the count beside its Reset button, in your browser. At its default settings, and after ",
        "Reset, it shows the lipids the pipeline flagged; other p-value types or cutoffs can add or ",
        "remove lipids there, for exploration only. It changes nothing else: the tables, the Excel ",
        "files and every other section keep the configured result.</p>",
        "<p>", .guide_link, "</p>"),
    de_explorer = paste0(
        "<p>Type one or more lipid names to see their values in every sample: the box is the ",
        "distribution within a group, the dots are the samples. Values are on the transformed scale, ",
        "before any per-lipid scaling. Useful for checking a result by eye: is a difference carried by ",
        "all replicates or by one extreme sample?</p>"),
    de_heatmaps = paste0(
        "<p>One row per lipid, one column per sample. Values are z-scores per row (each lipid relative ",
        "to its own mean across the samples), so rows are comparable although their intensities ",
        "differ. Rows and columns are ordered by hierarchical clustering.</p>",
        "<p><b>Which lipids are shown:</b> the lipids flagged by differential analysis in at least one ",
        "contrast, the same set as in the Differential Expression tables and the Excel files. ",
        .explain_de_rule(ctx), " They are ranked by the p-value the rule uses, at its smallest among ",
        "the contrasts in which they were flagged. The top 10, 25, 50 and 100 of that ranking are ",
        "drawn where there are that many, and one of all flagged lipids when there are at most 500. ",
        "With fewer than two flagged lipids no heatmap is drawn.</p>"),
    clustering = paste0(
        "<p>Clustering groups the lipids flagged by differential analysis by the similarity of their ",
        "profiles across the samples. It helps to see which lipids behave alike. The clusters describe ",
        "this dataset: the number of clusters is a setting, and belonging to a cluster is not a ",
        "statistical test.</p>"),
    class_abundance = paste0(
        "<p>Each panel is one lipid class: the summed normalized intensity of all its lipids per ",
        "sample, compared across groups. A class total compares a class with itself across samples. ",
        "Class totals are sums of peak areas, and response factors differ between lipid classes, so ",
        "they are not molar abundances and are not directly comparable from one class to another.</p>",
        "<p><b>How to read it:</b> bars are group means with their standard error, points are the ",
        "samples. Brackets mark the contrasts that are significant for that class. The totals are ",
        "compared on the log2(total + 1) scale; the figure legend states the test and the threshold, and the <i>Statistics</i> tab lists every test with its ",
        "raw p-value and FDR.</p>",
        "<p><b>Limits:</b> a class total is dominated by its most intense lipids, and it can stay ",
        "unchanged while individual lipids of the class go up and others go down.", .guide_link, "</p>"),
    chain_saturation = paste0(
        lipid_svg_chain_types(), lipid_sketch_caption(),
        "<p>Each fatty chain is classified as <b>SFA</b> (saturated, no double bond), <b>MUFA</b> (one ",
        "double bond) or <b>PUFA</b> (two or more), and the intensity of the lipid it belongs to is ",
        "added to that category: TG 16:0_18:1_18:2 contributes once to SFA, once to MUFA and once to ",
        "PUFA, and a lipid with a repeated chain contributes once per occurrence. When more than one ",
        "chain type is present, the first panel (<i>all chain types</i>) is the overall total and the ",
        "panels below split it by how the chain is attached (acyl / ether O- / plasmalogen P-).</p>",
        "<p>A shift from SFA and MUFA towards PUFA describes a lipid pool whose chains are, on the ",
        "whole, more unsaturated; the opposite shift describes a more saturated one. These are ",
        "differences in the composition of the measured lipids. On their own they do not show a ",
        "change in the activity of any enzyme, in metabolic flux or in a particular pathway, and what ",
        "they mean biologically depends on the organism, the tissue and the experiment.</p>"),
    chain_length = paste0(
        "<p>Length of the individual fatty chains, as standard fatty-acid categories (SCFA &le; 5 C, ",
        "MCFA 6-12 C, LCFA 13-21 C, VLCFA &ge; 22 C) and as exact carbon number. The same lipids and ",
        "chains as in Chain Saturation.</p>",
        "<p><b>How to read it:</b> the <i>Categories</i> tab gives the broad picture; the <i>Carbon ",
        "number</i> tab shows exact chain lengths, where a shift inside one category becomes visible. ",
        "It is the length of single chains that is counted, not the summed carbons of a lipid.</p>"),
    chain_profiles = paste0(
        "<p>For each lipid class, the fatty chains found in its lipids: the summed intensity of the ",
        "lipids of that class carrying each chain. It shows which chains carry a difference that the ",
        "class total shows as one number.</p>",
        "<p><b>Limits:</b> a lipid with two different chains adds its intensity to both, so the ",
        "chains of a class are not independent of each other. A difference in one chain is a ",
        "difference in the measured lipids that carry it; on its own it does not show which process ",
        "produced it.</p>"),
    class_correlation = paste0(
        "<p>Each cell is the Pearson correlation between two lipid classes across the biological ",
        "samples. Each class enters as log2(total + 1) of its Class Abundance total, so a coefficient ",
        "computed from the untransformed totals will differ. A positive value means the two classes tend to be high in the same ",
        "samples, a negative value that one tends to be high where the other is low.</p>",
        "<p><b>Limits:</b> samples of all groups are correlated together, so two classes that both ",
        "differ between the groups correlate for that reason alone. With few samples a correlation ",
        "coefficient is imprecise. A correlation describes how class totals vary together in these ",
        "samples; it does not establish co-regulation or a shared pathway.</p>"),
    class_ora = paste0(
        "<p>For each contrast, are the lipids that <b>changed</b> over-represented in a lipid class ",
        "compared with all tested lipids? &quot;Changed&quot; means the lipids that differential ",
        "analysis flagged as passing its thresholds for that contrast; increased (<b>Up</b>) and ",
        "decreased (<b>Down</b>) lipids are tested separately, because a class can gain some species ",
        "and lose others. One-sided Fisher's exact test per class of at least 3 lipids; ",
        "Benjamini-Hochberg FDR across classes within each contrast and direction. <i>Expected</i> is ",
        "the number of changed lipids expected in the class by chance. An odds ratio of Inf occurs ",
        "when every lipid of the class changed in that direction, or when every lipid that changed in ",
        "that direction belongs to the class.</p>",
        "<p><b>Limits:</b> the result depends on which lipids were flagged, and so on the thresholds ",
        "of differential analysis. A class with no enrichment can still hold changed lipids.</p>"),
    structure_map = paste0(
        "<p>For each contrast, one panel per lipid class. Each point is one lipid, placed by its ",
        "<b>total carbon atoms</b> (x) and <b>total double bonds</b> (y), summed over all its chains, ",
        "so within a class points further right are longer and points higher up are more unsaturated. ",
        "Colour is the log2 fold change (red = higher, blue = lower in the first group of the ",
        "contrast). Lipids that differential analysis flagged as passing its thresholds are large ",
        "with a black outline; the others are small and faded. Only classes with at least 3 lipids ",
        "and at least one changed lipid are shown.</p>",
        "<p><b>How to read it:</b> look at where inside a class the flagged lipids sit, for example ",
        "towards the longer or the more unsaturated end. The map shows a pattern among the measured ",
        "lipids; it is not a test of that pattern.</p>"),
    rf = paste0(
        "<p><b>Exploratory.</b> A Random Forest looks at all lipids together: many decision trees ",
        "vote on the group of each sample. <i>Mean Decrease Accuracy</i> is how much the ",
        "classification worsens when the values of a lipid are shuffled: larger means the lipid ",
        "contributes more to telling the groups apart. It gives no direction (higher or lower).</p>",
        "<p><b>Limits:</b> the ranking points to lipids worth a closer look. It is not evidence that a ",
        "lipid differs between the groups, which is what differential analysis tests, and this ",
        "report holds no validation on samples left out of the model.</p>"),
    plsda = paste0(
        "<p><b>Exploratory.</b> PLS-DA looks at all lipids together and projects the samples onto ",
        "components chosen to separate the groups. The <i>Scores</i> plot shows the samples in that ",
        "space. <b>VIP</b> ranks the lipids by their contribution to it; VIP above 1 is the usual ",
        "convention for an influential lipid.</p>",
        "<p><b>Limits:</b> the method is told the groups. With more lipids than samples it separates ",
        "its own training data even when the groups do not differ, and this report holds no ",
        "validation on samples left out of the model. A separation in the scores plot is therefore ",
        "not evidence that the groups differ, and a high VIP is not a test of a lipid.</p>"),
    biomarker = paste0(
        "<p><b>Exploratory.</b> How well each single lipid separates two groups. The module runs only ",
        "when the data holds exactly two groups.</p><ul>",
        "<li><b>AUC</b> (area under the ROC curve): 0.5 means no separation, 1 means every sample of ",
        "one group lies above every sample of the other.</li>",
        "<li><b>Cohen's d:</b> the difference of the group means in units of the pooled standard ",
        "deviation.</li>",
        "<li><b>p-value</b> of a Welch t-test per lipid, and the log2 fold change.</li></ul>",
        "<p>Lipids are ranked by that p-value and the first 20 are marked as candidates, whatever ",
        "their p-value is.</p>",
        "<p><b>Limits:</b> the p-values of this table are not adjusted for testing many lipids. The ",
        "power column is computed from the effect observed in these same samples, so it restates the ",
        "p-value and is not a planning estimate. With small groups an AUC of 1 is reached easily. All ",
        "figures describe the samples of this dataset: a biomarker candidate needs confirmation in ",
        "independent samples.</p>"),
    pathway = paste0(
        "<p><b>Exploratory.</b> For each conversion between two lipid classes listed in the pipeline's ",
        "built-in reaction table, the ratio of the product class to the reactant class is computed in ",
        "every sample and compared between the two groups with a Welch t-test. The p-value is turned ",
        "into a signed Z-score whose sign gives the direction of the difference, as the direction ",
        "column of the table states. The module runs only when the data holds exactly two groups.</p>",
        "<p><i>Predicted Enzymes</i> lists, for the reactions that pass the module's threshold on the ",
        "Benjamini-Hochberg adjusted p-value, the enzymes the reaction table assigns to them. ",
        "<i>Enzyme Network</i> shows known interactions between those enzymes from the STRING ",
        "database, when it is available.</p>",
        "<p><b>Limits:</b> the ratios are ratios of mean intensities of whole lipid classes, taken ",
        "from the filtered intensities before sample normalization. Response factors differ between ",
        "classes, and a class ratio can shift for many reasons. A shifted ratio is therefore not a ",
        "measurement of an enzyme's activity or of metabolic flux, and the enzymes are the ones the ",
        "table lists for that conversion, not enzymes measured in this experiment.</p>"),
    stop("lipid_report_explanation: unknown box '", key, "'.", call. = FALSE))
}


#' Caption of the volcano schematic
#'
#' @return HTML paragraph saying the volcano sketch is not this run's data.
lipid_sketch_caption_volcano <- function() {
    paste0("\n\n<p style='font-size:0.88em;color:#666;font-style:italic;margin:2px 0 12px'>",
           "Schematic with invented points, to show how a volcano plot is read. It is not data of this run.</p>\n\n")
}
