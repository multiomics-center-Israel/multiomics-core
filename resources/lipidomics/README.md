# LipidOne Functional Lipid Analysis (FLA) tables

Source: Alabed HBR, Mancini DF, Pergola M, Romani L, Martino S, Koulman A, Pellegrino RM.
Functional lipid analysis via index-based lipidomics profile: a new computational module in LipidOne.
*Bioinformatics* 2026;42(3):btag090 (CC BY 4.0) -- Supplementary Tables S1 and S2.

- `fla_index_library.tsv`: Table S1 (42 indices: function, formula, proteins, reference, biochemical
  description, interpretation sentence for EXP >> CTRL = `up` and EXP << CTRL = `down`).
  `proteins` = human symbols of Table S2 (Table 1 symbols in `proteins_table1`).
  Change vs S1: Membrane Fluidity Index sentences swapped back (S1 columns are inverted for this index).
  The omega-6/omega-3 index is named `omega6/omega3 Index` (as in the LipidOne FLA.R code).
- `fla_orthologs.tsv`: Table S2 (index -> protein in the 11 LipidOne organisms, STRING orthology).

Used by `R/domain/lipidomics/09d_fla_indices.R` (`fla_index_library()`, `fla_proteins_for_org()`).
