# ADR 0009: Proteomics reads KEGG from local annotation tables through the loader RNA uses

**Status:** Accepted. Not yet implemented; implementation is tracked in #543.

## Context

Proteomics enrichment has one route, `prepare_proteomics_gene_sets()`, shared
by the standard and the pooled-ranking analysis. Parts of it go online:

- gene annotation tries biomaRt before the local OrgDb package, and KEGGREST
  last;
- KEGG gene sets are downloaded by `clusterProfiler::download_KEGG()`, with a
  KEGGREST fallback;
- a non-model organism with no usable GMT falls back to biomaRt and KEGGREST.

A failed online call is caught and becomes a warning, so a run can lose KEGG or
its annotation without stopping. GO (OrgDb) and Reactome (`reactome.db`) are
already local: installed packages pinned in `renv.lock`.

RNA-seq has an offline route that reads TERM2GENE/TERM2NAME tables from
`enrichment.annotation_dir` with `load_local_pathway_tables()`. The tables are
built by multiomics-annotation-prep and published as dated Releases. RNA and
proteomics use different statistical engines and output layouts, and that is
not in question here.

## Decision

1. **Share the loader, not the engine.** Proteomics gets
   `modes.proteomics.pathway.annotation_dir`. KEGG is read from it with
   `load_local_pathway_tables()` and converted with `term2gene_to_gene_sets()`
   into the collection `run_pathway_analysis()` already takes. The proteomics
   engine does not change: standard and pooled enrichment, ranking, the ORA
   background, size limits, result keys and output files stay as they are.
2. **One source per resource, and no fallback between sources.** A missing
   source stops the run only when pathway enrichment is enabled and that
   database is requested; a resource nobody asked for is never checked.

   | Requested | Source | When the source is missing |
   |---|---|---|
   | `KEGG` | `KEGG_pathway2gene.tab` + `KEGG_pathway2name.tab` in `annotation_dir` | stop, naming the key or the file |
   | `GO`, `GO_BP`, `GO_CC`, `GO_MF` | the organism's OrgDb package | stop, naming the package |
   | `Reactome` | `reactome.db` | stop, naming the package |
   | custom collections | each file in `pathway.gmt_file` | stop, naming the file |

   A GMT never stands in for a requested database and a database never stands
   in for a GMT: each is its own collection with its own FDR family, as today.
   Proteomics makes no network call for annotation or gene sets.

   No resource is required beyond the ones requested. Local KEGG tables do not
   depend on the organism being a model organism, so a non-model run with
   `databases: ["KEGG"]` and an `annotation_dir` needs no GMT. A GMT is needed
   only for a collection that has no other source: GO for an organism without
   an OrgDb package, or any custom set. A run has to end up with at least one
   collection; which ones is the config's choice.
3. **Gene annotation is `custom_mapping_file`, then OrgDb.** biomaRt and
   KEGGREST leave the proteomics chain. The Entrez id is no longer needed to
   reach KEGG.
4. **Identifier namespaces: the tables arrive in the namespace the analysis
   tests in. Core does not translate.** Both existing workflows stay:
   - *gene symbols* (`skip_annotation: false`): each protein is mapped to the
     first symbol of its `Genes` entry, so the KEGG table is keyed on symbols;
   - *raw protein ids* (`skip_annotation: true`): the table is keyed on the ids
     in the data, which annotation-prep's proteomics build already produces.

   **One directory, one namespace.** The file names are fixed, so a directory
   holds one KEGG table and therefore one namespace. Each namespace is its own
   annotation-prep Release, unpacked into its own directory, and its
   `manifest.json` names the namespace. Core never chooses between namespaces
   inside a directory, and there are no per-namespace file names. RNA and
   proteomics each have their own `annotation_dir` key; they point at the same
   directory only when both test in the same namespace.
5. **Validation.** At config time, with `pathway.enabled: true` and `KEGG` in
   `databases`: `annotation_dir` must be set, and the directory and both files
   must exist. At run time: the share of tested
   ids found in the KEGG table is reported, and no overlap at all is an error
   whose message names both namespaces. This check lives in the proteomics
   caller; the loader's behaviour for RNA is unchanged (#338 decides that).
6. **Provenance is read, not typed.** When `annotation_dir` holds the Release's
   `manifest.json`, its tag and KEGG dates are carried on the pathway result
   and stated in Methods. Without one, Methods says the version was not
   recorded. The reader lives in `R/core` so RNA can use the same one.
7. **GO stays on OrgDb and Reactome on `reactome.db`.** Proteomics does not
   read the GO tables in `annotation_dir`. They are propagated to ancestor
   terms and the OrgDb sets are direct annotations, so switching changes
   results; that is a separate scientific decision.

## Rationale

The loader, the converter and the file contract exist and are tested; reusing
them adds one config key and no second annotation mechanism. RNA and proteomics
then read one Release format, with one provenance record. Keeping the engine keeps
the proteomics results comparable with earlier runs in everything but the KEGG
resource. Stopping when a source is missing replaces a warning the reader may
never see.

## Alternatives considered

- **GMT only for KEGG.** Least code in core, but annotation-prep's
  model-organism build publishes tables and no GMT, and RNA and proteomics
  would keep two artifact formats for the same resource.
- **Proteomics adopts the RNA offline engine.** Rejected: it changes the ORA
  background (#341), the rankings and the output layout that the proteomics
  report, Shiny payload and bundle read.
- **Move GO and Reactome to tables as well.** Deferred: it changes GO results
  and annotation-prep has no Reactome.

## Consequences

- **Config migration.** A config with `pathway.enabled: true` and `KEGG` in
  `databases` (the template default) and no `annotation_dir` stops at
  validation with a message that names the key and the Release to download.
  Removing `KEGG` from `databases` is the other way out. A model-organism
  config that requests only GO or Reactome needs no change.
- **Non-model GMT configs must list only what they have a source for.** Today
  a built-in database the organism has no source for is skipped without a
  word, so a GMT config can carry the template's `databases: ["GO", "KEGG",
  "Reactome"]` and still run. Under rule 2 each listed database is a request:
  such a config stops until `databases` is reduced to the entries it can
  supply (an empty list for a GMT-only run), or the sources are provided. An
  absent `databases` key keeps meaning all three, so it is a request too. The
  GMT collections themselves are read and tested as before. A run whose
  requested databases and GMT files leave it with no collection stops instead
  of going online.
- **KEGG results are not assumed unchanged.** Today's sets are a live KEGG
  download joined through Entrez ids; the tables are a dated snapshot keyed on
  another route. Before the online route is removed, one project is run both
  ways and compared: pathway membership per pathway, the share of tested ids
  mapped, the KEGG dates on each side, and the enrichment tables. The
  comparison is reported with the PR, without the project's figures.
- **Dependency on multiomics-annotation-prep.** Its model-organism build keys
  KEGG on Ensembl gene ids or UniProt accessions. The symbol workflow needs a
  build keyed on gene symbols, and the key namespace recorded in
  `manifest.json`. Nothing is built in this repository. Until that exists, only
  the raw-protein-id workflow can use local KEGG.
- `load_gene_sets()` keeps its online branches while legacy multiomics calls
  it (ADR 0002); proteomics stops reaching them.

## References

- Issue #543 (implementation, staged).
- Issues #338, #339, #341 (RNA local annotation), #335 (annotation provenance).
- `R/domain/proteomics/07b_pathway.R`, `R/core/09_enrichment.R`
  (`load_local_pathway_tables()`, `term2gene_to_gene_sets()`,
  `run_pathway_analysis()`), `R/core/11_annotation.R`.
- multiomics-annotation-prep: `src/download_kegg_org.py`,
  `src/annotation_manifest.py`.
- multiomics-annotation-prep issue #34 (symbol-keyed KEGG tables, identifier
  namespace in `manifest.json`).
