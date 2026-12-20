# Mummichog pathway analysis (MetaboAnalyst-compatible R engine)

Back to the [docs index](README.md).

The metabolomics mode runs mummichog m/z-based pathway analysis (ORA and GSEA) with a native R reimplementation of MetaboAnalyst's MS Peaks-to-Pathways module (`R/domain/metabolomics/06j`–`06o`, run by `R/modules/metabolomics/05d_mod_mummichog_ma.R`). It needs no Python. The reference is MetaboAnalystR at commit `398476ae2a0c996e390925fa62adc46b5ecde334`; each step was ported from that commit's source and checked against that commit's own output on synthetic fixtures (`tests/testthat/fixtures/mummichog_ma_parity/`):

- the compound library built from our model JSON;
- peak preparation and per-polarity m/z matching;
- empirical compounds;
- permutations and pathway statistics.

## The python engine was removed

Earlier versions of this pipeline could also run the pinned python mummichog 2.7.0 engine (`engine: python`), in its own venv. It was removed. **The git tag `mummichog-python-engine-last` marks the last commit that changed it** (the engine code is unchanged from there until its removal in #466).

**Configs.** A config with mummichog enabled and `engine: python` now **stops** before any target runs, with a message that says how to migrate; it is never run with the other engine. `engine: metaboanalyst`, or no `engine` key, runs the R engine. A disabled config is not checked.

**Configs that name no engine.** What an enabled config with no `engine` key ran has changed over time, so **the absence of the key does not tell you which engine an older analysis used**:

| Code | Enabled config with no `engine` |
|---|---|
| Before the `engine` key existed | ran the python engine (the only one) |
| Development commits of the MetaboAnalyst-compatible engine, before it was merged to `main` | first ran **python** (the key was opt-in), then ran **metaboanalyst** (stopping only if the config had `ionization_mode: pos_default` or `positive_mode`), then stopped |
| `main`, from the merge of the MetaboAnalyst-compatible engine until the engine became the default | stopped and asked for the key; nothing ran |
| From then until the python engine was removed | ran **metaboanalyst**, recorded `engine_source: "default"` in `mummichog_pinned/mummichog_engine.json`, and said so in its log |
| Now | runs **metaboanalyst**, the only engine |

So rerunning such a config now gives R-engine results, whatever engine produced the original analysis. Settings that only the python engine used show what a config was written for:

- `ionization_mode: pos_default` (a python ion list) stops the stage with an explanation;
- `positive_mode` is ignored, with a warning: it does not change any result;
- a config without `model_ref` / `model_json` stops: the python engine's built-in human model (`human_mfn`) is gone, and the R engine needs a model.

**To migrate a config to the R engine:** remove `engine` (or set `engine: metaboanalyst`); set `ionization_mode` to `positive`, `negative` or `mixed` (mixed also needs `polarity_column`, see [Mixed-polarity data](#mixed-polarity-data)); remove `positive_mode`; and give a model with `model_ref` or `model_json` ([Choosing a metabolic model](#choosing-a-metabolic-model)). The R engine is a different implementation: its results are not comparable pathway for pathway with the python engine's (one joint analysis of mixed data instead of one per polarity, FET as the headline p-value with Holm adjustment instead of an empirical p-value, `p <= p_cutoff` instead of `p < p_cutoff`, MetaboAnalyst's ion lists and permutation seeds).

**Python results already on disk.** The pipeline never deletes them, and never mixes them with R-engine results:

- the stage stops, deleting nothing, when its output directory (`<run>/metabolomics/mummichog_pinned/`) holds python outputs: a `<contrast>/v2/` result tree, a `mummichog_engine.json` naming the python engine, or a per-polarity export (`mummichog_*_positive_ions.*`, `mummichog_*_negative_ions.*`). A `mummichog_engine.json` that names the R engine is the pipeline's own bookkeeping, which is no longer written; the stage removes it. An export of that shape is taken as the R engine's own only when it is exactly one of the engine's export names for a contrast directory holding `metaboanalyst/` results, which only the R engine writes (a contrast whose own label ends in "positive ions" or "negative ions", say). `contrasts.tsv` is not trusted for this, because the python stage wrote one too;
- a report or section built from a file list that holds python result files stops with an explanation, rather than skipping those contrasts.

**Known limitation (deliberate).** If a contrast's label ends in "positive ions" or "negative ions" and its `mummichog_pinned/<contrast>/metaboanalyst/` directory is deleted while its exports are kept, the next run cannot prove those exports are the R engine's own, so it stops as above, deleting nothing. Run under a new `analysis_round`, or move that contrast's `mummichog_*_<contrast>.*` exports aside, and the rerun proceeds. The guard refuses rather than guesses: accepting such exports on the evidence of `contrasts.tsv` would also accept a python run's per-polarity exports.

**Recommended:** run the R engine under a **new `project.analysis_round`** (e.g. `A02` after `A01`). The run then writes to a new `Results_<project>_<round>/` directory, and the python analysis stays complete and untouched beside it. Moving the old `mummichog_pinned/` directory elsewhere also works.

**To reproduce a python result**, check out the tag `mummichog-python-engine-last` (`git checkout mummichog-python-engine-last`, or the commit the run was made from, in its `execution_info/git_commit.txt`; if git cannot find that commit, translate it as [Reproducing a previous run](onboarding.md#7-reproducing-a-previous-run) describes), restore that commit's `renv.lock` and build its venv as its `docs/mummichog.md` describes (`make setup`). Which engine an older run used is shown by its outputs: `mummichog_pinned/<contrast>/v2/` exists only for python, `mummichog_pinned/<contrast>/metaboanalyst/ma_run_info.json` only for the R engine, and, for runs that wrote it, `mummichog_pinned/mummichog_engine.json` names the engine.

The real-data validation scripts in `tests/testthat/fixtures/mummichog_ma_parity/` (`validate_real_run.R`, `build_ma_report_run.R`) were written to compare a stored python run with the R engine; they set `engine: metaboanalyst` in memory.

## How to run

The stage is wired into the metabolomics DAG (the `metab_mummichog_*` targets) and is **opt-in via config**: set `enabled: true` under `modes.metabolomics.enrichment.mummichog`. When disabled or omitted, its targets are not added to the graph.

It needs only the locked R packages (`renv::restore()`; they include `fitdistrplus`, used for the Gamma-adjusted p-value), a metabolic model and a valid `ionization_mode`. No Python environment is needed.

``` yaml
modes:
  metabolomics:
    enrichment:
      mummichog:
        enabled: true
        p_cutoff: 0.05
        n_permutations: 100
        tolerance_ppm: 10
        ionization_mode: positive      # positive | negative | mixed (see below)
        force_primary_ion: true        # require a primary ion; false allows non-primary adducts
        model_ref:                     # or model_json; required
          url: https://github.com/multiomics-center-Israel/multiomics-annotation-prep/releases/download/cre_kegg_20260711/cre_kegg_20260711.json
          sha256: c403c96fbec8df9ae34b828fec01270c8ea3940acc36e4e5ff770868dc8b912b
        # optional (MetaboAnalyst defaults): rt_frac: 0.02, min_pathway_size: 3
```

`force_primary_ion` keeps an empirical compound only when at least one of its members is a primary ion (M+H, M+Na, M-H2O+H, M-H, M-2H, M-H2O-H), MetaboAnalyst's `primary_ion = "yes"`; this filters noise from irrelevant adducts and is the default. `false` relaxes it.

Write this block in the YAML config yourself.

Then run as usual:

``` r
library(targets)
tar_make(names = tidyselect::starts_with("met"))
```

### Which features mummichog runs on

By default mummichog uses the main analysis's features and its DE statistics. With `multi_level` input it can use other identification levels, typically more of them, because it matches features by m/z and does not need them identified:

``` yaml
modes:
  metabolomics:
    input:
      format: multi_level
      level_format: processed_wide
      analysis_levels: [1, 2]        # main analysis
    enrichment:
      mummichog:
        enabled: true
        analysis_levels: all         # mummichog: every level in data_dir
```

When the two selections keep different level files, mummichog's features are filtered, normalized and tested for differential abundance on their own, with the same preprocessing and DE settings as the main analysis. Normalization is estimated on mummichog's features only, so the main analysis is the same whichever levels mummichog adds, and a feature in both analyses can have a different p-value in each. The ORA, the GSEA, the evidence tables and every export use mummichog's population and its statistics throughout. The main DE tables, Excel results and plots are the main analysis's.

Each contrast's run record (`ma_run_info.json`, `population`) states the levels and level files mummichog ran on, the main analysis's levels, and whether mummichog's statistics are its own. The same three facts are the last columns of the input table in the report, in the workbook's README sheet and in the Shiny payload's `input_counts`. The statistics mummichog used are in each contrast's `ma_input.tsv`.

`analysis_levels` is described with the input format in the [metabolomics domain guide](../R/domain/metabolomics/README.md#identification-levels-and-feature-populations-multi_level).

> **Per-contrast:** mummichog runs **independently for each differential-abundance contrast** (each contrast's own p-values define its significant set against all features, sharing one model + params). Every contrast with a result renders as its own tab in the HTML report's mummichog section and gets its own files on disk (see below).

## Mixed-polarity data

For a table that holds both positive- and negative-ion features, set:

``` yaml
        ionization_mode: mixed
        polarity_column: "Reference Ion"   # required
```

Polarity is read per feature from `polarity_column`: an ion label ending in its charge sign (`[M+H]+1`, `[M-H]-1`, `[M-2H]2-`, `[M]+`) or the word `positive`/`negative`. A missing column, or any feature whose polarity cannot be read, **stops the stage**; no polarity is assumed.

Both polarities then form **one joint analysis** per contrast, as MetaboAnalyst runs it: one peak list, one EC grouping, one background, one permutation null. Each feature is matched only against its own polarity's ion forms (MetaboAnalyst's 25 positive and 16 negative), and a compound's positive- and negative-ion matches at similar retention time form one EC. Each contrast has one report tab and one set of files. `positive` / `negative` read every feature as that polarity.

## The engine

What it does, in MetaboAnalyst's terms:

| | |
|---|---|
| significant features | `p <= p_cutoff` (MetaboAnalyst's `SetMummichogPval`) |
| headline pathway p | **FET** (Fisher's exact test), MetaboAnalyst's plotted p-value |
| other pathway statistics | EASE, Gamma-adjusted, empirical (from permutations) |
| adjusted p-values | **Holm** (`adj.p Holm *` columns), MetaboAnalyst's `p.adjust()` default — **not BH/FDR** |
| permutation seeds | `123 + i` for permutation `i` (MetaboAnalyst's own) |
| model | a model JSON (`model_ref` / `model_json`) is required |
| GSEA | standard fgsea on the **same joint-polarity ECs and pathway sets as the ORA**; EC score = max of its features' signed DE statistic; `padj` is **BH**. Not MetaboAnalyst's GSEA unless `gsea_method: metaboanalyst_legacy` (see [GSEA method](#gsea-method)) |
| ORA Evidence | from the engine's matched-feature table; each feature's annotation compared only with the pathway candidates it matched itself ([below](#ora-evidence)) |
| GSEA Evidence | every ranked EC of each tested pathway, with its leading edge and the features that set each EC's score ([below](#gsea-evidence)) |

Reproduced on purpose, because MetaboAnalyst does it:

- **Duplicate m/z across polarities:** a positive- and a negative-ion feature with the *same* m/z keep only the one with the smaller p-value.
- **Gamma parameterization:** the Gamma p-value is `1 - pgamma(1 - FET, shape, rate = <scale estimate>)`, so the scale estimate is passed as the rate.
- **Row order:** rows are ordered by Gamma as text.
- **Rounding:** values are rounded to 5 significant digits before the Holm adjustment.
- **fitdistrplus warnings:** these may concern the standard errors of the Gamma fit; the engine uses only the estimates.

Outputs, per contrast, in `mummichog_pinned/<contrast>/metaboanalyst/`:

- `ma_pathway_results.tsv`: the pathway table.
- `mummichog_pathway_enrichment_mummichog.csv`: MetaboAnalyst's own result table, verbatim.
- `ma_matched_features.tsv`: every match with its EC, feature id and polarity, then two provenance columns for the EC score (see [EC score provenance](#ec-score-provenance)).
- `ma_input.tsv`: the peak list the analysis was given.
- `ma_gsea_results.tsv`: the GSEA table ordered by p-value (raw p, BH `padj`, NES, leading edge, each pathway's ECs). The default method writes NES, p and `padj` unrounded; the legacy method writes them at MetaboAnalyst's 4 significant digits.
- `ma_run_info.json`: parameters, model, Gamma fit, GSEA settings and provenance, and counts. Its `gsea` block names the `method` that produced the table, how its p-values were estimated (`reference.method`, and `params.nperm_simple` or `params.n_perm`) and, for the default method, the tie summary (`ties`), the number of tested pathways without a p-value, fgsea's error estimate for every tested pathway (`log2err_by_pathway`) and its summary (`log2err`). A record with no `method` was written before the method was recorded and is read as `metaboanalyst_legacy`. A record is always described by what it stores, never by the current default (see [Earlier results](#earlier-results)).

#### EC score provenance

An EC's score, the one GSEA ranks, is the signed maximum of its members' statistics (see [GSEA method](#gsea-method)). `ma_matched_features.tsv` records, for every match, where that score came from:

- `ec_score`: the EC's score, exactly as the engine computed it. It is the same on every match of an EC.
- `determines_ec_score`: TRUE when this feature's statistic equals that score exactly. Every tied maximum is TRUE; none is chosen over another. The flag belongs to the (EC, feature) pair: a feature in several ECs is judged against each EC's own score, and its several matches within one EC carry the same flag. An EC whose score is not finite is not ranked by GSEA, and none of its members is TRUE.

Both are taken from the computation itself, only over the features the engine kept (after its m/z range and duplicate filters, in mixed mode over both polarities), and checked before they are written; the run stops rather than write inconsistent provenance. They say which feature set an EC's score. They do not say which ECs are in a pathway's leading edge, which is per pathway and is the GSEA result's `Leading-edge EmpiricalCompounds`.

The file holds each double in a form that converts back exactly, but readr's own double parser does not always reproduce it (it can get the exponent of very small values wrong and the last digit of others). A reader that needs the exact `ec_score`, or the exact `statistic` from `ma_input.tsv`, as a future GSEA evidence reader will, must read the column as text and convert it with base R `as.numeric()`, not with `readr::col_double()`.

Results written before these columns existed do not have them. A reader must treat that as provenance unavailable, and never reconstruct it from exported statistics. The ORA evidence does not read them.

GSEA is optional: if it fails, the stage warns, the contrast's ORA is still written, and `ma_run_info.json` records the GSEA error. If a whole contrast fails, the stage warns and its earlier result files are replaced by `ma_failed.json`, which holds the error. That contrast gets no report section, and all of its earlier exports are cleared. If every contrast fails, the stage first clears every contrast's earlier exports and then stops.

The report, its exports and the Shiny payload read these through the same targets. The report's ORA table carries the EASE, Gamma, empirical and Holm columns; its GSEA tab, scatter and GSEA table export show the engine's GSEA.

By default the GSEA is standard fgsea and is **not** MetaboAnalyst's (see [GSEA method](#gsea-method)); the ORA above remains MetaboAnalyst-compatible. With `gsea_method: metaboanalyst_legacy` the GSEA reproduces `.compute.mummichog.RT.fgsea()` at the pinned commit, with two documented exceptions that change no statistic: MetaboAnalyst's result CSV attaches EC hits in library order to rows sorted by p-value (here each row carries its own pathway's ECs), and a single tested pathway stays a row. That legacy path is validated end to end against that commit on the synthetic fixtures (`generate_gsea_reference.R`).

Limits:

- Retention time is required. MetaboAnalyst's no-RT, compound-level path is not reproduced.
- In mixed mode, both polarities' retention times must be on one scale.
- Pathway names must be unique in the model, because MetaboAnalyst identifies pathways by name. A model that repeats a name stops the stage.
- MetaboAnalyst's custom-adduct and currency-customisation options are not offered. The default currency list is applied.

### ORA Evidence

The report's ORA Evidence tab (called Pathway Evidence before the GSEA Evidence was added), the Summary's *Supporting evidence* and *Annotation agreement* columns, and the `mummichog_evidence_{pathways,empirical_compounds,features}_<contrast>` exports are built from this engine's own results (`build_mummichog_ma_pathway_evidence()`, `R/domain/metabolomics/06s_mummichog_ma_evidence.R`). Nothing is recomputed:

- a pathway's supporting ECs are its significant ECs from `ma_pathway_results.tsv` (`ec_hits`), so `Supporting ECs` equals `Sig.EC`; the evidence is refused if they ever disagree;
- each EC's compounds, features, ion forms and polarities come from `ma_matched_features.tsv`; a feature's p-value and input statistic from `ma_input.tsv`; its `Feature log2FC (DE)` from the DE results; candidate names and pathway membership from the metabolic model;
- a **pathway-matching candidate** is a compound matched in the EC that belongs to the pathway in the model.

What a reader of the evidence should know:

- **Agreement** compares a feature's annotation only with the pathway candidates **that feature itself matched**. MetaboAnalyst merges the ECs of features that match several compounds, so an EC can hold a feature matched only to compounds outside the pathway; that feature reads `Not assessed`, and `Matched via pathway candidate` is `FALSE`. EC membership and the support counts are unchanged.
- The feature table carries `Polarity`, `Matched compound(s)`, `Pathway candidate(s) matched by feature`, `Matched via pathway candidate`, `Feature statistic (MetaboAnalyst input)` (the signed statistic the engine was given: the t statistic when the DE method reports one, else the log2FC) and `Feature log2FC (DE)`. `Feature log2FC (DE)` is joined from the DE results by feature id; when no DE table can be matched to the contrast, the table lacks `feature_id` / `logFC`, or some evidence features have no logFC, its cells are empty, the run warns, and the ORA Evidence tab (and the feature-level table under Advanced) says which of these happened. The EC table carries `Polarities`.

Feature ids come from the engine's own m/z-key join, written into `ma_matched_features.tsv`. The evidence refuses a contrast whose matches cannot be traced to exactly one input feature (a missing id, an id absent from `ma_input.tsv`, a repeated input id, an m/z mapped to several ids or the reverse, or a polarity that differs between the two files).

Limits: a feature dropped as a duplicate m/z, one outside the m/z range, one matched to no library compound and one whose only matches were removed (currency compounds, the primary-ion rule) were never part of an EC, so they appear in no evidence row; for the first two the engine records how many, not which. Evidence re-reads the model, so it is built only when the configured model's sha256 equals the one in the contrast's `ma_run_info.json`. Otherwise, or when anything above is refused, the stage's ORA and GSEA are untouched, the run warns, and the contrast's ORA Evidence tab shows the reason instead of disappearing.

### GSEA Evidence

GSEA Evidence is separate from the ORA evidence above, which it does not change. For every pathway the default GSEA (`fgsea`) tested, it lists every **ranked EC** of the pathway (its `EmpiricalCompounds` in `ma_gsea_results.tsv`: the pathway's ECs with a finite score) and every measured feature in them. It is written as `mummichog_gsea_evidence_{pathways,empirical_compounds,features}_<contrast>.{tsv,csv}` (`build_mummichog_ma_gsea_evidence()`, `R/domain/metabolomics/06w_mummichog_ma_gsea_evidence.R`), and shown in the report's GSEA Evidence tab, the Overview's `GSEA evidence` column, the workbook's three GSEA Evidence sheets and the Shiny payload's `gsea_evidence_*` fields (see [The report section](#the-report-section)).

The candidate rule, the annotation agreement, the model sha256 check and the feature traceability checks are the ORA evidence's own (the same assembler and reader). Three facts are kept apart, and none is inferred from another:

- **Ranked membership**: every EC row is a ranked EC of the pathway.
- **Leading-edge membership**: `In leading edge` (EC and feature tables), read from the pathway's `Leading-edge EmpiricalCompounds`. An empty leading edge reads as none; it is never inferred from a rounded ES of zero.
- **Score determination**: `EC score` and `Determines EC score` are the [EC score provenance](#ec-score-provenance) the engine wrote, read as text and converted exactly. A feature can determine the score of an EC outside the leading edge.

The pathway table has no ORA columns (overlap, enrichment ratio, `Supporting ECs`/`features`). It carries:

- `ES`, `NES`, `GSEA raw p`, `GSEA BH FDR` and `GSEA p-value available`. A pathway without a p-value is kept and listed last.
- `Tested size`.
- `Leading edge tie-sensitive`: TRUE when the run recorded that the pathway's enrichment score, and so its leading edge, can depend on the order of tied ECs. NA when the run recorded no tie summary.
- Counts at separate grains: ranked ECs, distinct ranked features and ranked feature-EC links; leading-edge ECs, distinct leading-edge features and leading-edge feature-EC links; and distinct score-determining leading-edge features.
- The annotation agreement of the ranked ECs and of their feature-EC links.

It is not built, the ORA and GSEA results and the ORA evidence are kept, and the reason is recorded in the section's `gsea_evidence_note`, when:

- **the GSEA used the legacy method**, whose leading edge is read back through the wrong names. This is a configured choice, so there is no warning.
- **the results predate the EC score provenance.** The note says to re-run the mummichog stage; nothing is reconstructed from the exported statistics. The run warns.
- **the provenance is malformed or inconsistent**, a different refusal with its own message. This includes provenance that disagrees with the engine's input statistics (`ma_input.tsv`, compared exactly, without rounding or tolerance): an EC score that is not the signed maximum of its retained features' statistics, or a flag that is not `statistic == EC score`. Nothing is repaired. The run warns.
- **the GSEA table disagrees with the matched features.** This covers:
  - a pathway's ECs not numbering its `Tested size`;
  - an EC listed twice;
  - a leading edge outside the pathway;
  - a pathway EC without a finite score;
  - a ranked universe or matched-EC count other than the one `ma_run_info.json` records (`n_positions`, `n_ec`), or a record that lacks either count;
  - a matched feature without provenance;
  - an EC with no candidate in the pathway.

  The run warns.

Its six exports are cleared by name before each write, with the GSEA exports of a contrast that has no section, and with every export of a failed contrast.

## Choosing a metabolic model

The model is selected from the `mummichog` config block with this precedence:

1.  **`model_ref`** — a published model fetched by URL and verified against its `sha256`, then cached under `envs/mummichog-models/<sha256>.json` (a gitignored dir). This is the preferred way to run organism-specific models without committing large JSON into the repo: the file is downloaded once, checked, and reused on later runs as long as its content still matches the digest. A sha256 mismatch is a hard error — an unverified model is never used.
2.  **`model_json`** — a path to a local model JSON on the machine running the pipeline.

One of the two is required: the engine needs the model's compound masses and pathway membership, and there is no built-in model. Use a model for your organism, such as the ones `multiomics-annotation-prep` publishes.

``` yaml
modes:
  metabolomics:
    organism: "Chlamydomonas reinhardtii"     # cre_kegg_*: its KEGG model
    enrichment:
      mummichog:
        enabled: true
        model_ref:
          url: https://github.com/multiomics-center-Israel/multiomics-annotation-prep/releases/download/cre_kegg_20260711/cre_kegg_20260711.json
          sha256: c403c96fbec8df9ae34b828fec01270c8ea3940acc36e4e5ff770868dc8b912b
```

## Where outputs land

Under `<metab_out_dir>/mummichog_pinned/`, one subdirectory per contrast (`<contrast>/`, the contrast name sanitised to `A-Za-z0-9_`), holding the engine's result files in `<contrast>/metaboanalyst/` ([listed above](#the-engine)).

Directly under `mummichog_pinned/` are the presentation exports per contrast: `mummichog_pathway_bubble_<contrast>.{png,pdf}` (the bubble plot) and `mummichog_pathway_table_<contrast>.{tsv,csv}` (the sorted pathway table), the GSEA exports described below, the `mummichog_evidence_*_<contrast>.{tsv,csv}` supporting-evidence tables, the `mummichog_gsea_evidence_*_<contrast>.{tsv,csv}` [GSEA Evidence](#gsea-evidence) tables, `mummichog_summary_<contrast>.{tsv,csv}` (the Summary table, described below), `mummichog_results_all_contrasts.xlsx` (every contrast in one workbook, described below), and `contrasts.tsv`, which maps each sanitised subdirectory name back to its original DE contrast label (so the report can show real contrast names).

**How the table exports are quoted.** Every `{tsv,csv}` pair above (pathway table, Summary, GSEA table, the three ORA evidence tables and the three GSEA Evidence tables) holds the same data frame, written by `readr::write_tsv()` / `readr::write_csv()` with `quote = "needed"`: readr encloses a field in double quotes only where it needs them — any field that contains the delimiter (a tab in the `.tsv`, a comma in the `.csv`), a double quote or a line break — and doubles a double quote inside a field (`""`). Every other field is written bare. Read either file with a quote-aware parser — `readr::read_tsv()` / `readr::read_csv()`, or `pandas.read_csv()` (with `sep="\t"` for the `.tsv`) — and both give back the same rows, including an annotation that holds a line break, a tab or a quote. A line-based tool (`cut`, `awk`, `wc -l`) counts physical lines, not records, so it miscounts such a table.

**Known limitation: missing values, empty strings and the text `NA`.** The exports write a missing value as `NA` and an empty string as an empty field. Read back with readr's defaults (`na = c("", "NA")`), a missing value, an empty string and a text value that is literally `NA` all come back as missing, in both the `.tsv` and the `.csv`. The fix for #305 does not change this (it was already so before), and the exports do not keep these three apart: a consumer must not treat an empty or `NA` cell as evidence of which one the pipeline held.

Until issue #305 the `.tsv` was written with readr's TSV default, `quote = "none"`: such a field was written raw, which split or shifted its record, and only the `.csv` could be read back. The `.csv` is unchanged by the fix. A `.tsv` in which readr quoted no field is byte-identical to one written before it; any other `.tsv` now differs in bytes from an archived one (its quoted fields) though the data are the same. A byte comparison against a baseline written before the fix — such as the export TSV checksums in `tests/testthat/fixtures/mummichog_ma_parity/compare_engine_removal.R`, reported as *export TSV bytes* — therefore flags those files; that is this change, not a regression. The CSV twins, which that script parses and compares cell by cell, are the check that the content agrees.

These exports are written by their own target (`metab_mummichog_exports`), not by the report. They are produced wherever the stage runs — **single-omics and multiomics alike** — and they do not need `rmarkdown`: a run without it loses the HTML report and nothing else. Before this was split out (issue #306) the supporting evidence and the GSEA were computed inside the report module, so both vanished in multiomics mode and whenever `rmarkdown` was missing.

## The report section

The section opens with **Methodology**: a short description, the caveats a reader must not miss (what enters the engine, raw versus adjusted p-values, counts are not additive), a per-contrast table of what entered the engine (from each contrast's run record), and blue **ⓘ** panels — native `<details>` elements, no JavaScript — for the secondary detail: input and feature selection, ORA and significance, GSEA, empirical compounds and annotation agreement, parameters. With more than one contrast, an **Across contrasts** tab follows (see below). Then, per contrast, the tabs are:

1.  **Summary** — the top 20 pathways (all of them if fewer), ranked by the smaller of the raw ORA and GSEA p-values (a missing value counts as `Inf`), with a one-line count of what entered the engine. Rows need not be significant; when none is nominal, the tab says so. Columns: Pathway; **ORA** (status, raw p (FET) and its Holm-adjusted p; a pathway with no significant EC reads *No significant EC overlap*, never *Not tested*); **GSEA** (status, raw p and BH FDR); **ORA overlap ECs** (`Sig.EC`) and **Features in overlap ECs** (distinct features, including non-significant ones and ones without their own pathway-candidate match), both only for pathways nominal in ORA — never for a GSEA-only pathway; **Annotation agreement (ECs)**; **GSEA evidence** (where the pathway's GSEA Evidence is: *See GSEA Evidence*, or under Advanced / Downloads when it is beyond the tab's 25 pathways, not nominal or without a GSEA p-value; otherwise why there is none: *GSEA not run*, *Not built for the legacy GSEA method*, *Not available: GSEA Evidence not built*, *Not tested by GSEA*); **Identified-metabolite enrichment**; **Interpretation** (*Also supported by identified-metabolite enrichment*, *Mummichog-only hypothesis*, *Not comparable*, *No nominal Mummichog signal*). It is the first rows of the contrast's overview (`build_mummichog_overview()`, `06t_mummichog_presentation.R`), which is built on `build_mummichog_summary()` and relabels it.
2.  **ORA plot** — the bubble plot with a one-line count of nominal pathways.
3.  **GSEA plot** — the scatter with a one-line count of nominal pathways and how many survive BH correction.
4.  **ORA Evidence** (called Pathway Evidence before) — Pathway → EmpiricalCompound → measured features for the Summary pathways that are nominal in ORA and have evidence (a GSEA-only pathway's ORA evidence row stays under Advanced, so it is never read as ORA support). Every EC's feature table, whatever the EC's agreement (Match, Conflict, Mixed or Not assessed), shows each feature's original annotation, its annotation confidence (when the dataset declares any) and its agreement.
5.  **GSEA Evidence** — present whenever GSEA ran. The pathways with a nominal GSEA raw p (below `p_cutoff`), by p-value, at most 25 (`mmc_gsea_evidence_shown()`, the rule the Overview's `GSEA evidence` column also uses); pathways without a GSEA p-value are counted and left to Advanced. Each pathway's header gives NES, raw p, BH FDR, its ranked and leading-edge EC and feature counts and its score-determining leading-edge features, and marks a **tie-sensitive** pathway and an **empty leading edge**. Its ECs are listed leading edge first, under their own heading, then the other ranked ECs; within each group by signed EC score, descending for a positive enrichment score and ascending for a negative one, ties by EC id, and by EC id when the direction is unavailable (`mmc_gsea_evidence_ec_order()`; display only). Each EC's feature table adds `Feature statistic (MetaboAnalyst input)`, `EC score` (both displayed to 6 significant digits, a display convention: two different values can still look the same, so the persisted `Determines EC score` flag, not the displayed numbers, says which feature sets the score), `In leading edge` and `Determines EC score`. When the evidence was not built the tab gives the reason.
6.  **Advanced / Downloads** — every pathway (the overview, with numeric p-values), the full ORA table with every engine column named for what it holds (including `Hits.*`, putative compound matches), the full GSEA table, the full ORA and GSEA Evidence tables at every grain (the GSEA ones for every tested pathway), and previews of the two feature-level tables (labelled as previews; the exported files are complete). It names only the exports this contrast produced.

**Shiny contract.** The report's Summary and full ORA table are presentation versions. The section objects the Shiny payload carries — `summary` (the top 20, with the column names and labels documented in `docs/SHINY_PAYLOAD_HANDOFF.md`), `table` and `gsea` — and the `mummichog_summary_<contrast>` and `mummichog_pathway_table_<contrast>` exports are unchanged, so their wording (*Not tested*, *Confirms identified signal*, `n ECs / m features`) differs from the report's until the app adopts the new presentation.

### Across contrasts

A tab before the contrast tabs, and the first data sheet of the workbook (`build_mummichog_across_contrasts()`, `06u_mummichog_across.R`). It is a lookup of each contrast's existing results, aligned on the model's pathway id (the name only where a pathway has no id). Per contrast, a cell reads *ORA Holm* or *GSEA FDR* (adjusted p below 0.05: Holm for ORA, BH for GSEA), *ORA nominal* or *GSEA nominal* (raw p below `p_cutoff` only), *—* (a result without nominal evidence) or *No result*. The report lists pathways with nominal evidence in at least two contrasts or adjusted significance in at least one (`mmc_across_report_rows()`); the workbook lists every pathway, with each contrast's four p-values. No p-value is combined across contrasts and no NES direction is shown: a pathway that recurs is not shown to change in the same direction, nor to be supported by the same ECs or features — compare them in the evidence tables.

### The mummichog workbook

`mummichog_pinned/mummichog_results_all_contrasts.xlsx` (`06v_mummichog_workbook.R`), written by the exports target beside the CSV/TSV files, which are all still written. Sheets: **README** (guide, definitions, caveats, and per contrast what entered the engine and whether its evidence was built), **Across Contrasts**, **Pathway Overview** (every pathway of every contrast, not only the report's top 20), **ORA Results** (including the Holm columns and `Hits.*`), **GSEA Results** (raw p and BH FDR), **EC Evidence** and **Feature Evidence** (the ORA evidence), and **GSEA Evidence Pathways**, **GSEA EC Evidence** and **GSEA Feature Evidence** (every tested pathway). README's per-contrast table and Pathway Overview carry `Evidence status` and `GSEA Evidence status`. In Feature Evidence and GSEA Feature Evidence, each feature's own pathway candidates (`Pathway-matched metabolite candidate ID(s)`, the evidence's `Pathway candidate(s) matched by feature`) and their model names in the same order (`Candidate metabolite name(s) (putative)`; `(no name in model)` where the model has none) sit just before `Original annotation`, `Annotation ID`, `Annotation confidence` and `Agreement` — names of putative matches, not identifications. Every data sheet has a `Contrast` column, a frozen header and a filter; p-values are numbers and identifiers are text. Every sheet is built from the same section objects as the report. It never reads or writes the differential-abundance workbook (`Final_results_*.xlsx`). It follows the same retention rule as every other output under `mummichog_pinned/`: a later run with mummichog disabled neither rewrites nor removes it. The HTML report names the workbook only when the file is present beside it, and says it comes from the exports step: the report does not depend on that step, so a file on disk does not show that the current run wrote it.

The Summary compares a Mummichog pathway with enrichment on identified metabolites (ORA, QEA and GSEA; not ssGSEA) through the **exact pathway id** both sides share — the model's pathway `id` and the GMT id, e.g. `mng00010`. Never by name. Three questions are kept apart:

| | means |
| --- | --- |
| joinable | the model gives the pathway a single id, and that id is in the identified-enrichment GMT |
| tested | the id appears in at least one of this contrast's identified ORA / QEA / GSEA result tables |
| supported | at least one tested method has FDR < 0.05 |

Identified-metabolite support reads `Not comparable` (not joinable), `Not tested` (joinable, not tested), the supporting methods such as `ORA + QEA`, or `None` (tested, not supported). Mummichog contribution reads `No nominal Mummichog signal` (neither ORA nor GSEA below `p_cutoff` — a ranked row, never a candidate), then for nominal rows `Not comparable`, `Confirms identified signal` (supported) or `Mummichog-only candidate` (otherwise) — a hypothesis, not a confirmed finding. Nothing here computes a statistic: it reads the existing results (`build_mummichog_summary()`, `R/domain/metabolomics/06h_mummichog_summary.R`).

## Complementary GSEA (MS peaks-to-pathways)

Alongside the ORA above, the pipeline runs a GSEA over the same mapped EmpiricalCompound universe, an analysis MetaboAnalyst introduced for MS peaks. It is **additive computationally**: the mummichog engine, its ORA statistics and its outputs are untouched, and the ORA bubble plot and table are still produced and still exported.

### GSEA method

`gsea_method` under the `mummichog:` block chooses how the EC scores and pathway EC sets are tested. Both methods are given the same EC scores, the same ranking statistic and the same pathway sets.

| `gsea_method` | What runs |
| --- | --- |
| unset, or `fgsea` (default) | `fgsea::fgsea()`, fgsea's adaptive multilevel method, on the named, signed EC-score vector (`mmc_gsea_fgsea()`, through the pipeline's shared `run_fgsea_core()`: the same call, with the same `nPermSimple = 10000`, as the GSEA of the other omics). The enrichment score, p-value, NES, BH adjustment and leading edge are fgsea's. |
| `metaboanalyst_legacy` | The reproduction of MetaboAnalystR's vendored peaks GSEA (`mmc_gsea_metaboanalyst()`). Kept only to reproduce results reported with it. It warns when used, and the report says so. |

Any other value stops the run, including when `gsea_enabled` is `false`: the key is validated whenever mummichog runs. `gsea_permutations` together with the default method also stops the run, but only when GSEA is enabled: with `gsea_enabled: false` the key is never read and the ORA runs as before (see [P-value estimation](#p-value-estimation)). The method that ran is recorded in the result, the report, the workbook guide and `ma_run_info.json`.

**Why the default is not MetaboAnalyst's GSEA.** MetaboAnalystR's implementation has two defects, reported upstream as [xia-lab/MetaboAnalystR#381](https://github.com/xia-lab/MetaboAnalystR/issues/381):

1. It takes the absolute value of the ranked scores and then re-sorts them, while pathway positions still refer to the signed order. A hit is therefore weighted by a score that is not its own, and the leading edge is read back through the wrong names.
2. ECs with equal scores are collapsed into one ranked position. A pathway holding two of them cannot be scored and gets ES = 0 and p = 1.

**What changes with the default method, beyond those two points.**

- **The permutation universe.** Every EC has its own ranking position, including ECs with equal scores, so permutations are drawn over ECs. The legacy method ranks distinct scores, so its universe is smaller whenever scores are tied. The two results are not comparable pathway for pathway.
- **Tied scores.** ECs with equal scores are ordered by EC id, in a locale-independent order, and no score is altered. The result reports how many ECs are tied and their proportion, and names the pathways whose enrichment score can depend on that order: those for which a group of equal-scored ECs holds both members and non-members. A warning is given when there is at least one such pathway. There is no threshold.
- **Missing p-values.** fgsea gives no p-value when fewer than 10 of its 10,000 initial permutations produced an enrichment score of the observed sign. Such a pathway is kept in the table with empty NES, p and `padj`, counted in the result, and shown as `Tested; p-value unavailable`, never as `Not tested`. It has no `padj`. `padj` is fgsea's own BH adjustment and is passed through unchanged: fgsea adjusts over the pathways that have a p-value, except when it settles every p-value in its initial permutation step, where the adjustment was made before those p-values were withheld and so still counts them (slightly conservative for the others).
- **A pathway holding every ranked EC** is not tested (fgsea caps the size at one less than the list).
- **NES sign** is the ordinary GSEA one: which end of the ranked list the pathway's ECs are concentrated at. An EC takes the largest signed score among its features, so it is still not a per-metabolite direction of change.
- **The table schema is unchanged.** `ES defaulted by reference implementation` and `ES fallback reason` stay, as `FALSE` and empty, because the default method has no fallback.

#### P-value estimation

The default method estimates p-values with fgsea's adaptive multilevel scheme rather than from a fixed number of permutations, so a p-value is not bounded below by one over a permutation count. `nPermSimple` — the permutations of its initial step — is fixed at 10,000, the value every other GSEA in the pipeline uses, and is not a config key.

- **`gsea_permutations` is the legacy method's setting only.** With the default method the key has nothing to set. A config that carries it, with GSEA enabled, stops the run with a message, rather than having the value ignored or read as something else; remove the key to run the default GSEA. `gsea_method: metaboanalyst_legacy` still takes the key, but it is a different analysis: it does not reproduce a result the default method gave while it ran `fgsea::fgseaSimple()` (see [Earlier results](#earlier-results)).
- **Reproducibility.** The call runs serially under `gsea_seed`, so the same inputs and seed give the same result.
- **`log2err`.** fgsea reports the expected error of each log2 p-value. The per-pathway values are kept with the result, named by pathway (`gsea$log2err`): the engine writes them to `ma_run_info.json` (`gsea.log2err_by_pathway`, one entry per tested pathway with its name, model pathway id and value, `null` where fgsea gave none) and restores them when the results are read. The report (Advanced / Downloads) and `ma_run_info.json` (`gsea.log2err`) carry their maximum and the number of pathways that have a p-value but no error estimate. A record written before the values were stored, and any legacy-method record, has none. fgsea withholds the estimate for a p-value it flags as likely overestimated, and for one below its floor of 1e-50, which it reports as 1e-50. The GSEA table itself has the same columns as before.

#### Earlier results

`gsea_method: fgsea` has named two calculations. For a short period the default ran `fgsea::fgseaSimple()` with a fixed number of permutations (100 unless `gsea_permutations` said otherwise); it now runs `fgsea::fgsea()` as above. The earlier calculation can no longer be run. Results it produced are not relabeled: a result or run record states its own method label, `reference.method` (`fgsea::fgseaSimple`) and `params.n_perm`, and the report and workbook describe it from those stored fields. A multilevel result stores `reference.method` `fgsea::fgsea (fgseaMultilevel)` and `params.nperm_simple` instead, and no `n_perm`.

In the HTML report each contrast has six tabs: **Summary → ORA plot → GSEA plot → ORA Evidence → GSEA Evidence → Advanced / Downloads** (see [The report section](#the-report-section)). The ORA bubble and the GSEA scatter each keep their own tab under their own name; the ORA bubble is never shown under a GSEA heading. A contrast without GSEA gets the explanation in its GSEA plot tab instead of a plot — see [When GSEA has no results](#when-gsea-has-no-results).

Where ORA tests the features that clear the significance cutoff, GSEA uses the **complete ranked EmpiricalCompound list with no cutoff**, so it can reach pathways whose ECs shift coherently without any single feature reaching significance.

### The ranking statistic is chosen by DE method

The metabolomics DE stage writes different quantities into one generic `statistic` column, so the column name alone cannot say what is in it:

| `de_res$method` | what `statistic` holds | GSEA ranks on |
| --- | --- | --- |
| `limma` | `topTable()$t` — signed moderated t | `statistic` (or a literal `t`) |
| `t_test`, `t_test_equal` | `t.test()$statistic` — signed t | `statistic` (or a literal `t`) |
| `wilcoxon` | `wilcox.test()$statistic` — **unsigned rank-sum W** (paired: signed-rank V, also unsigned) | `logFC` |
| `precomputed` | dropped by the loader | `logFC` |
| unrecognised or absent | unknown provenance | `logFC` |

A signed ranking is the premise of GSEA, and W is non-negative, so ranking on it would order EmpiricalCompounds by magnitude with no direction while the result claimed a t statistic. The report names the column it used and why.

### Requirements and switches

GSEA runs in the stage, on the same ECs and pathway sets as the ORA, and needs `fgsea`; without it GSEA is skipped with a message and the ORA still runs.

`gsea_enabled: true` under the `mummichog:` block is the switch; it defaults to on wherever mummichog is enabled, so configs written before GSEA existed keep working. Three optional keys (`gsea_seed`, `gsea_min_size`, `gsea_max_size`) carry MetaboAnalystR's defaults, for both methods; a fourth, `gsea_permutations` (default 100), belongs to the legacy method only and stops the run if set with the default one. With `gsea_method: metaboanalyst_legacy`, overriding any of them is a deviation from the reference and the result records it as one; with the default method the three are plain settings, reported with the result. Note `gsea_seed` is **not** the project `seed:`: 123 is upstream's own value. `gsea_method` is described [above](#gsea-method).

### When GSEA has no results

The GSEA plot tab is rendered for **every** contrast, including ones with nothing to plot, so it always answers what GSEA found. What it says depends on which of three things happened:

| State | The GSEA plot tab shows |
| --- | --- |
| GSEA ran and the scatter was built | the scatter and its NES / -log10(p) legend |
| GSEA ran but the scatter could not be drawn | a sentence saying so, pointing at the full GSEA table under Advanced / Downloads, which is unaffected |
| GSEA produced nothing | the explanation below. No plot. |

That last message deliberately **does not assert a cause**. A missing GSEA result means either that the analysis could not run (no `fgsea`, no readable model, no DE table for the contrast, or `gsea_enabled: false`) *or* that it ran and no pathway passed the size filter — a legitimate negative result. The report cannot tell the two apart, so it names both and points at the run's console log, which can. Reporting a real negative as a misconfiguration would be worse than saying less.

In none of these states is the ORA bubble shown under a GSEA heading. ORA always lives in its own tab, under its own name, with its own legend.

### Outputs

Per contrast, under `mummichog_pinned/`: `mummichog_gsea_scatter_<contrast>.{png,pdf}` and `mummichog_gsea_table_<contrast>.{tsv,csv}` (the complete table; the HTML report caps its view). These four files are cleared by name before each write, so a rerun that legitimately comes back without GSEA cannot leave a stale table reading as current.

### What is verified, and what is not

**Default method (`fgsea`).** The statistic is fgsea's own: nothing in it is reimplemented here. The tests check what this pipeline adds around the call: that the result equals a direct `fgsea::fgsea(nPermSimple = 10000)` call on the same ordered scores under the same seed, that the enrichment score and leading edge equal `fgsea::calcGseaStat()` on the documented ordering of tied ECs, that a hand-calculated example with negative scores gives the expected values, that results are reproducible for a seed and independent of input order, and that a result recorded by the earlier fixed-permutation default is read back as such. The EC scores are the engine's `ec_exp`, checked against MetaboAnalystR's own by the EC parity fixture.

**Legacy method (`metaboanalyst_legacy`).** It reproduces the pinned `xia-lab/MetaboAnalystR` Peaks-to-Pathways implementation at **two different strengths**, and the result says which is which:

-   the **GSEA calculation given ranked EC inputs** is checked against a reference generated by running upstream's own code (`tests/testthat/fixtures/mummichog_gsea_parity/`);
-   the **construction of those ranked inputs** — the engine's EC scores and pathway EC sets — is checked against upstream's own output by the EC and statistics parity fixtures (`tests/testthat/fixtures/mummichog_ma_parity/`).

For the legacy method, NES sign is retained for parity only. The reference transforms and reorders the score vector *after* pathway positions are built, so the sign is not a biological direction. For the default method the sign is the ordinary GSEA one (see [GSEA method](#gsea-method)). The report states the note that applies to the method that ran wherever NES appears.

## Reproducibility

The ORA's permutations are seeded as MetaboAnalyst seeds them (`123 + i` for permutation `i`), and GSEA runs serially under `gsea_seed` (default 123), so a rerun on the same input and settings reproduces every statistic. Neither uses the project `params.seed`.
