# ADR 0012: The main metabolomics analysis and mummichog can run on different identification levels

**Status:** Accepted.

## Context

`multi_level` input holds one table per identification level. Differential
abundance and the identified-metabolite enrichment are meant for the confident
levels. Mummichog matches features by m/z and is designed for features that
are not identified, so it should see more levels than the main analysis does.
The pipeline had one feature population: every file in the folder, for
everything.

Two smaller problems sat in the way. The identification level was read from
the file name only when the name was exactly `Level_<n>`, so `Level 1
Compounds.xlsx` loaded with no level. And the feature ID was prefixed with the
whole file label, so renaming a file renamed its features.

## Decision

1. **Two keys, one reader.** `input.analysis_levels` selects the levels of the
   main analysis; `enrichment.mummichog.analysis_levels` those of mummichog.
   `resolve_metab_analysis_levels()` is the only function that reads them.
   Absent, the first means every file (the behaviour before the keys) and the
   second means the main analysis's features and results. `all` is every file.
2. **Files are read once; a population is a set of whole files.** The level
   files are loaded by `metab_inputs`. A population is selected before parsing
   and merging, so the main analysis is exactly what a folder holding only its
   levels would give: the other files contribute no feature, annotation column
   or sample check.
3. **A mummichog population of its own is analysed on its own.** When the two
   selections keep different level files, mummichog's features go through the
   same filter, transform, normalization, scaling, drift correction and DE
   engine as the main analysis, with the same settings, estimated on those
   features alone. When they keep the same files, the main analysis's objects
   are passed on and nothing is computed twice. "The same files" is decided on
   the loaded files (`metab_mummichog_selects_other_files()`), not on how the
   keys are written: `[1, 2]` and `all` on a folder holding levels 1 and 2 are
   one population.
4. **Mummichog reads one pair of objects.** `metab_mummichog_pre` and
   `metab_mummichog_de_res` are the only preprocessing and DE objects the
   stage, its report sections, its evidence and its exports read. The count of
   features passing the overall DE selection, which the report shows so that it
   is not mistaken for the mummichog input, still comes from the main analysis.
5. **The populations are recorded from what ran.** Each preprocessing object
   records the levels and files it was built from, including files that carry
   no level and are analysed when nothing is selected. Each mummichog run record
   states mummichog's levels, the main analysis's, and whether mummichog's
   statistics are its own; the report, the workbook and the Shiny payload read
   that record.
6. **The level comes from the word "level" and its number, anywhere in the
   file name.** The feature ID prefix is the canonical `Level_<n>` when exactly
   one file has that level. A file with no level, or one of several files of a
   level, keeps its file label as the prefix.

## Rationale

- **Independent normalization, not shared factors.** PQN and the other sample
  normalizations are estimated from the features present. Estimating them on
  the union and applying them to the main analysis would make a validated
  level 1-2 result change whenever a lower-confidence level is added to the
  folder. Estimating them on the main features and applying them to
  mummichog's would normalize several thousand features by factors from a few
  hundred, chosen for a different purpose. Each population is self-consistent
  this way, and the main analysis does not depend on mummichog's choice.
- **Selecting files, not rows.** Filtering the merged table would leave the
  main analysis with annotation columns that only other levels have.
- **A canonical prefix only where it is unique.** IDs of files already named
  `Level_<n>` do not change, so existing results stay comparable. Falling back
  to the file label for shared levels keeps IDs unique without an error for a
  layout such as one file per polarity.

## Alternatives considered

- **One normalization on all levels, then subset for the main analysis.**
  Rejected for the reason above: it changes the main results.
- **A second, generic copy of the whole preprocessing DAG for mummichog.**
  Rejected: it would compute every normalization method again for a population
  that needs one, and double the targets to maintain. One module calls the
  existing step functions in order instead.
- **Changing the ID separator or dropping the level prefix.** Rejected: it
  would rename every existing multi-level feature for no gain.

## Consequences

- A feature in both populations can have a different p-value and fold change
  in mummichog than in the main DE tables. The report says so when the
  populations differ.
- A mummichog population of its own needs DE computed by the pipeline. It is
  rejected at config validation together with `files.de_table` or a disabled
  DE step.
- Mummichog's DE results are not written as tables of their own. The values it
  used are in each contrast's `ma_input.tsv`.
- **Identifier migration for descriptively named files.** A file named, say,
  `Level 1 Compounds.xlsx` used to give `identification_level = NA` and IDs
  prefixed `Level 1 Compounds__`. It now gives level 1 and IDs prefixed
  `Level_1__`. The part after `__` is unchanged, so old and new IDs map one to
  one by replacing the prefix. Files named exactly `Level_<n>`, with no
  leading zero and nothing after the number, are unaffected. Anything else
  that carries a level gets the canonical prefix: `Level_01` and a lone
  `Level_1_pos` both become `Level_1__`.
- The level selection needs every file to carry a level and every listed level
  to be present; otherwise the run stops when the files are parsed.
- Config validation runs before the files are loaded, so it judges the two
  selections as written. A mummichog selection written differently from the
  main one is refused together with `files.de_table` or a disabled DE step
  even when both would keep the same files; the message says to remove the
  mummichog key.

## References

- `R/domain/metabolomics/00_inputs.R`: `parse_identification_level()`,
  `resolve_metab_analysis_levels()`, `select_metab_level_files()`,
  `metab_mummichog_selects_other_files()`, `metab_population_label()`,
  `merge_level_parsed()`.
- `R/modules/metabolomics/00_mod_preprocessing.R`: `mod_met_raw()`,
  `build_metab_pre()`.
- `R/modules/metabolomics/05b_mod_mummichog_population.R`.
- `R/domain/metabolomics/06c_mummichog_common.R`: `mmc_population_record()`.
