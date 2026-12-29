# Figure 5: Field pot validation, isolate-to-ASV matching and the three-method ASV phylogeny

Data were collected on 18 December 2026 and cover plant height, root length,
nodule number, fresh weight, SPAD chlorophyll readings and disease grade. This
folder contains the data cleaning, descriptive statistics, group tests and
per-trait figures.

## Contents

```
Fig5/
  README.md
  run_all.R                            runs all six scripts in order (writes output/, figures/)
  data/
    field_pot_sample.csv               raw sampling sheet (verbatim copy)
    strain9_16S.xlsx                   16S sequences of the nine treatment strains (copy of the source sheet)
    match9_pairs.csv                   nine strains x core ASV matches, 100 rows, with taxonomy and set membership
    match9_ASV_summary.csv             summary by ASV (100 ASVs)
    match9_strain_summary.csv          summary by strain (nine strains, including BBB05 with no match)
    method2_114.csv                    Figure S14 input: differentially abundant ASVs of method 2 (114, copied from Fig6/data)
    method3_103.csv                    Figure S14 input: pathogen-associated ASVs of method 3 (103, copied from Fig6/data)
    fig3_16S_sig_ASV_master.csv        Figure S14 input: master list of DESeq2-significant ASVs (copied from Fig6/data)
    fig4_asv_allstat.csv               Figure S14 input: all Spearman results of ASVs against the pathogens (copied from Fig4/output)
    16s_ASV_taxonomy.csv               Figure S14 input: ASV taxonomy (copied from Fig6/data)
    core1683_ASV.fasta                 Figure S14 input: representative sequences of the 1683 core ASVs (copied from Fig6/data)
  blast/                               BLASTn matching of the nine strains against the 1683 core ASVs
    query_strain9_16S.fasta            nine strain sequences (query; BLO6 written as BL06)
    db_core1683_ASV.fasta              1683 core ASV sequences (subject)
    run_blastn.sh                      database build, BLASTn and filtering (identity >= 97%, ASV coverage >= 90%)
    README.md                          matching criteria, run instructions and results
    core_root_ASV.csv / core_rhiz_ASV.csv  root and rhizosphere core ASV lists
    blastn_hits_raw.tsv                all BLASTn HSPs (unfiltered)
    blastn_match9_pairs.tsv            filtered strain x ASV table
    blastn_match9_strain_counts.tsv    number of matched ASVs per strain
  code/
    field_pot_analysis.R               cleaning, descriptive statistics, tests and output tables
    field_pot_plot.R                   per-trait figures and disease distribution figure
    field_pot_disease_index.R          disease index calculation and bar plot
    match9_annotate.R                  adds taxonomy, compartment-core membership and set overlap to the matches
    figS14_build_tree_and_annotations.R  Figure S14: union, annotation, 6-mer NJ tree and circular layout tables
    figS14_plot_tree.R                 Figure S14: circular tree, four annotation rings and legend
  output/
    field_pot_clean.csv                cleaned sample-level data (131 rows)
    field_pot_summary.csv              n, mean, SD, SE, median, min/max and letter group per treatment and trait
    field_pot_tests.csv                normality, variance homogeneity and global tests
    field_pot_pairwise.csv             all pairwise comparisons
    field_pot_vs_CK.csv                each treatment against CK (difference, P value, stars)
    field_pot_disease_index.csv        valid n, mean disease grade and disease index per treatment
    field_pot_correlation.csv          Spearman correlations (long format)
    figS14_three_method_tree.nwk       Figure S14: NJ tree of the 196 union ASVs
    figS14_three_method_tree_annotations.csv  Figure S14: one row per union ASV (DFS order)
    figS14_threemethod_tree_summary.csv  Figure S14: count summary
    figS14_tree_tips.csv / figS14_tree_internal.csv / figS14_tree_meta.txt  Figure S14: circular layout geometry
  figures/
    fig5_field_height_boxplot.pdf|png
    fig5_field_root_length_boxplot.pdf|png
    fig5_field_nodule_no_boxplot.pdf|png
    fig5_field_fresh_weight_boxplot.pdf|png
    fig5_field_spad_boxplot.pdf|png
    fig5_field_disease_grade_boxplot.pdf|png
    fig5_field_severity_stacked.pdf|png
    fig5_field_disease_index.pdf|png
    figS14_three_method_tree.pdf|png  Figure S14: 16 x 10.55 cm, 600 dpi
```

## Data and cleaning

- The raw sheet contains 136 plants in 11 treatments: CK (16 plants), QL1-1
  (12 plants) and nine treatments BAK40, BAL75, BAL80, BBB05, BK54, BL06, BL47,
  BS64 and BU71 (12 plants each). Treatment codes follow the source sheet; QL1-1
  is the former FC treatment under a new name, with values unchanged
  (23 December 2026).
- Chlorophyll: three SPAD readings per plant were averaged into `spad_mean`
  (two decimals); the three raw columns are kept in `field_pot_clean.csv`.
- Missing values: an underscore, a dash or a blank cell in the source sheet is
  treated as missing.
- Whole-plant exclusion: five plants lacking all six traits were excluded
  (BAL80-8, BU71-5, BL06-4, QL1-1-5 and CK-4), leaving 131 plants.
- Partial missingness: BS64-12 has only SPAD (16.39) and disease grade (0);
  BL06-12 has only SPAD (31.16). Both plants are retained and each trait is
  analyzed on the plants with a recorded value, so the valid sample sizes are
  129 for height, root length, nodule number and fresh weight, 131 for SPAD and
  130 for disease grade. Valid n by treatment: BAK40 12, BAL75 12, BAL80 11,
  BBB05 12, BK54 12, BL06 11 (10 for growth traits), BL47 12, BS64 12 (11 for
  growth traits), BU71 11, CK 15 and QL1-1 11.
- Input encoding: the source sheet is a GBK-encoded CSV with Chinese headers.
  The local R session runs in the C locale, so the script reads the file
  byte-wise, removes the Chinese header lines and dash placeholders before
  parsing, and assigns the English column names explicitly; it therefore runs
  unchanged in the C locale.

## Statistical methods

For each trait, residual normality (Shapiro-Wilk) and variance homogeneity
(Bartlett) were tested first:

- Height, nodule number and fresh weight met both assumptions and were
  analyzed by one-way ANOVA with Tukey HSD.
- Root length (Bartlett *P* = 0.003), SPAD (Shapiro *P* < 0.001, Bartlett
  *P* = 0.003) and disease grade (Shapiro *P* < 0.001, Bartlett *P* < 0.001)
  were analyzed by Kruskal-Wallis with Dunn tests; Dunn tests use two-sided
  *P* values with Benjamini-Hochberg adjustment (`p.adjust(method = "BH")`).
- Letter groups: treatments sharing a letter do not differ significantly
  (*P* >= 0.05), and "a" marks the group with the highest mean (agricolae::HSD.test
  for Tukey; compact letter display from the *P* value matrix, ordered from
  highest to lowest mean, for Dunn). Letters are not comparable across traits.
- `field_pot_vs_CK.csv` lists the mean difference from CK and the adjusted
  *P* value (Tukey or Dunn) for every treatment; stars: * *P* < 0.05,
  ** *P* < 0.01, *** *P* < 0.001.
- Disease index DI (%) = [Σ(disease grade x number of plants in that grade) /
  (5 x number of valid plants)] x 100, with 5 as the highest grade. It is
  computed per treatment over the plants with a recorded disease grade by
  `code/field_pot_disease_index.R`.

## Main results

- Height: BL47 was tallest (31.6 cm, a), followed by CK (29.8, ab) and QL1-1
  (25.0, bc), while BK54 was shortest (24.8, c); BL47 was significantly taller
  than BK54 (Tukey *P* = 0.001) and QL1-1 was significantly shorter than BL47
  (*P* = 0.004).
- Root length: six strains, BU71 (19.0 cm), BAK40 (18.6), BAL80 (17.2), BL47
  (17.1), BAL75 (15.8) and BS64 (15.6), exceeded CK (11.8) and QL1-1 (11.7);
  BL06 (14.6) did not differ from CK (Dunn BH *P* = 0.0725; bc vs cd), and
  BBB05 (10.8) and BK54 (11.0) also did not differ from CK.
- Nodule number: BL47 (49.7) and BU71 (49.6) had the most nodules, followed by
  BAL80 (45.7) and BAL75 (41.8); BK54 (25.1) and BL06 (29.1) had the fewest,
  with CK at 38.3.
- Fresh weight: BL47 was highest (10.8 g), CK reached 9.8 g, and QL1-1 and
  BK54 were lowest (6.2 g each); QL1-1 was significantly lighter than CK
  (*P* = 0.048) and BL47 (*P* = 0.005).
- SPAD: CK was highest (30.5) and BK54 lowest (21.8); the global Kruskal-Wallis
  *P* was 0.118, no Dunn comparison survived BH adjustment, and all treatments
  share letter a (CK vs BK54 *P* = 0.073).
- Disease grade and index: BK54 (mean 1.50, index 30.0), QL1-1 (1.32, 26.4),
  BAK40 (1.12, 22.5) and BBB05 (0.96, 19.2) exceeded CK (0.37, 7.3), whereas
  BAL75 (0.21, 4.2), BL47 (0.29, 5.8), BL06 (0.30, 6.0), BS64 (0.33, 6.7),
  BU71 (0.36, 7.3) and BAL80 (0.50, 10.0) were close to CK.
- Correlations (Spearman, all 131 plants): height with fresh weight 0.79;
  nodule number with root length 0.43, fresh weight 0.42 and height 0.34; root
  length with fresh weight 0.38; disease grade with nodule number −0.31, fresh
  weight −0.23, height −0.22 and root length −0.22; SPAD showed only weak
  correlations with the other traits (−0.10 to 0.22).

## Figures

- Per-trait boxplots (six plots, one trait each): the box spans the
  interquartile range with the median line, and the measured value of every
  plant is overlaid (slight horizontal jitter); letters above the boxes are the
  group letters. Colors: CK green `#8BCF02`, QL1-1 orange `#F4A63A`, and the
  nine B* treatments light blue `#A6CEE3`; box outline and fill share the
  treatment color with fill opacity 0.60, and points are black with a larger
  diameter and opacity 0.30 (more transparent than the box fill). Size
  9.0 x 6.0 cm, 600 dpi, 7 pt text; the x axis orders treatments as CK, QL1-1,
  BAK40, BAL75, BAL80, BBB05, BK54, BL06, BL47, BS64 and BU71.
- `fig5_field_severity_stacked`: stacked distribution of disease grade, with
  the proportion of plants per grade on the y axis and the valid n above each
  bar. Half grades (0.5, 1.5, 2.5) are merged into the next whole grade for
  stacking only (0.5→1, 1.5→2, 2.5→3) without changing the data; the legend
  shows the whole grades 0, 1, 2, 3 and 5 from light to dark. Disease grade is a
  semiquantitative score, and the stacked proportions display the grade
  composition more directly than the mean, complementing the disease grade
  boxplot.
- `fig5_field_disease_index`: bar plot of the disease index per treatment
  (y axis DI (%), values above the bars), with the same colors as the other
  figures (CK green, QL1-1 orange, the nine strains light blue).
- Rationale: one boxplot per trait with the individual plants overlaid shows
  the treatment differences, distribution shape and small-sample spread at the
  same time, while the letters give the test outcome directly. The six traits
  differ in scale, so separate panels avoid a shared or free y axis that would
  invite misreading; disease grade is ordinal and is additionally shown as
  stacked proportions.

## Matching of the nine treatment strains to core ASVs

- The nine strains are the pot treatments selected by comparing differential
  ASVs against the strain collection. Their 16S sequences were matched to the
  1683 core ASVs (1001 root ∪ 1312 rhizosphere) on the server with BLASTn
  (21 December 2026), under the same criteria as the 83 reproducible inhibitors
  in method 1 of the three-method screen (Fig. 6): identity >= 97%, alignment
  covering >= 90% of the ASV length and E <= 1e-5.
- Results: 100 strain x ASV pairs covering 100 distinct core ASVs; no ASV is
  matched by two strains. Matches per strain: BU71 32, BAK40 27, BS64 17,
  BK54 6, BL06 6, BAL75 5, BAL80 4, BL47 3 and BBB05 0. All matches have ASV
  coverage 1.000 and identity between 97.04% and 100%.
- Best hit per strain: BAK40 ASV_28 *Herbaspirillum* (100%); BL47 ASV_446
  *Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium* (100%); BAL80 ASV_44
  *Massilia* (97.61%); BU71 ASV_226, unclassified genus of Enterobacteriaceae
  (99.47%); BS64 ASV_153 *Streptomyces* (100%); BK54 ASV_290 *Sphingobium*
  (100%); BAL75 ASV_106 *Novosphingobium* (98.14%); BL06 ASV_1
  *Bradyrhizobium* (100%). BBB05 has no qualifying hit: its best alignment
  (ASV_509, 98.46% identity) covers only 259 of 377 bp (68.7%) and therefore
  falls below the 90% coverage threshold.
- Overlap with the three priority ASV sets (unique ASVs): 20 ASVs belong to
  method 1 (matches of the 83 strains, 99 ASVs), 16 to method 2 (differential
  ASVs, 114) and 9 to method 3 (network-priority ASVs, 103). By compartment,
  59 ASVs are shared between root and rhizosphere cores, 28 are root-core only
  and 13 are rhizosphere-core only.
- Inputs, scripts and further results are described in `blast/README.md`. The
  matching output is annotated with taxonomy and set membership by
  `code/match9_annotate.R`, which writes `data/match9_pairs.csv`,
  `data/match9_ASV_summary.csv` and `data/match9_strain_summary.csv`.

## Figure S14: Circular phylogeny of the three-method union ASVs

All inputs, scripts and outputs of Figure S14 are held in this folder; they
were merged from the standalone project FigS14_threemethod_tree on
28 December 2026, arranged to match the folder layout and included in
`run_all.R`. The figure covers the 196 core ASVs in the union of method 2
(differential ASVs, 114; DESeq2 per stage x compartment, padj < 0.05 and
|log2FC| > 2) and method 3 (pathogen-associated ASVs, 103; block-wise
Spearman with culture-anchored *Fusarium* or *Athelia* abundance, |ρ| >= 0.4
and q_block < 0.05) from the three-set Venn diagram (Fig. 6); 93 ASVs come
from method 2 only, 82 from method 3 only and 21 from both.

- **Tree**: the 196 core ASV representative sequences (362–385 bp,
  `data/core1683_ASV.fasta`) were compared with the same 6-mer distance as in
  Fig. 5a (K = 6, d(i,j) = 1 − |Ai ∩ Aj| / min(|Ai|,|Aj|), `ape::nj`, distance
  range 0.0056–0.7193). The layout is circular, with tips equally spaced in DFS
  order and radii scaled between 0.25 and 1.0 by root distance; the topology
  is stored in `output/figS14_three_method_tree.nwk`.
- **Annotation rings, from the outside in**:

| Ring | Radius | Content | n | Point size / color |
|---|---|---|---|---|
| 4 (outermost) | 1.61 | ASVs matched by BLASTn to the nine pot strains with the same genus | 9 | fixed red asterisk `#C62828` |
| 3 | 1.44 | differential ASVs of method 2 | 114 | size by \|log2FC\| (2.38–26.08); red = enriched in diseased plants (105), blue = enriched in healthy plants (9) |
| 2 | 1.29 | *Athelia*-associated ASVs (method 3) | 88 | size by \|ρ\| (0.40–0.90); red = positive (83), blue = negative (5) |
| 1 (innermost) | 1.14 | *Fusarium*-associated ASVs (method 3) | 18 | size by \|ρ\| (0.40–0.53); red = positive (6), blue = negative (12) |

- **Association annotation**: for each ASV x pathogen pair, the block with the
  largest |ρ| among the significant results (`sig == TRUE`, that is |ρ| >= 0.4
  and q_block < 0.05) is shown, with the sign taken from the ρ of that block;
  three ASVs are associated with both pathogens.
- **Differential annotation**: `max_abs_log2FC` from `method2_114.csv`, which
  equals the largest |log2FC| among the stage x compartment hits in
  `fig3_16S_sig_ASV_master.csv`; the direction is taken from the `directions`
  column.
- **Red asterisks (nine treatment strains, Table S14)**: BLASTn of the nine
  16S sequences against the 1683 core ASVs (identity >= 97%, ASV coverage
  >= 90%, E <= 1e-5; `data/match9_ASV_summary.csv`) yielded 100 matched ASVs,
  25 of which fall in the union of method 2 and method 3 (BAK40 11, BU71 8,
  BS64 3, BL06 1, BK54 1 and BAL75 1; BL47, BAL80 and BBB05 have no match in
  the union). Only the nine ASVs whose genus agrees with that of the matched
  strain (`matched9_genus`) are starred: BS64 *Streptomyces* 3, BAK40
  *Herbaspirillum* 2, BU71 *Pantoea* 1, BL06 *Bradyrhizobium* 1, BK54
  *Sphingobium* 1 and BAL75 *Novosphingobium* 1. The remaining 16 BLASTn
  matches (three unclassified Erwiniaceae, three unclassified
  Enterobacteriaceae and one *Enterobacter* for BU71; four *Duganella* and
  five unclassified Oxalobacteraceae for BAK40) are not starred because the
  genus differs. `figS14_three_method_tree_annotations.csv` keeps both columns,
  `matched9` (25, all BLASTn matches) and `matched9_genus` (9, starred), and
  `figS14_threemethod_tree_summary.csv` reports 25 and 9, respectively.
- **Family colors**: the 12 most frequent families in the union
  (Burkholderiaceae 24, Sphingomonadaceae 21, Flavobacteriaceae 17,
  Rhizobiaceae 16, Comamonadaceae 13, Oxalobacteraceae 11, Weeksellaceae 7,
  Microbacteriaceae 6, Xanthobacteraceae 6, Rhodocyclaceae 5,
  Sphingobacteriaceae 5 and Enterobacteriaceae 4) are colored, together with
  the families of the treatment strains, Erwiniaceae 4 (BU71 *Pantoea*) and
  Streptomycetaceae 4 (BS64 *Streptomyces*), which are colored separately; the
  rest, including 53 unclassified or other ASVs, form Others (gray).
  Bacillaceae (BBB05 *Bacillus*) has no ASV in the union and is not colored.
  Five families tie at four ASVs (Enterobacteriaceae, Erwiniaceae,
  Streptomycetaceae, Mycobacteriaceae and Xanthomonadaceae); the figure keeps
  Enterobacteriaceae and the two strain-bearing families Erwiniaceae and
  Streptomycetaceae colored, while Mycobacteriaceae and Xanthomonadaceae fall
  into Others (gray), without affecting the other counts or colors.
- **Notes**: the 21 shared ASVs carry both a method 2 differential point and a
  method 3 association point; where an ASV has several significant stage x
  compartment blocks, only the strongest |ρ| is drawn and the full results
  remain in `fig4_asv_allstat.csv`. ASVs outside method 2 have no point on
  ring 3, and ASVs outside method 3 have no point on rings 1 and 2. The inputs
  are the WXL-1226 manuscript version of the three method sets (method 1 = 99,
  method 2 = 114, method 3 = 103); the older JGG v3 file
  `Figure_S14_threemethod_venn.pdf`, which used method 2 = 128, method 3 = 109
  (one-factor DESeq2) and a different set of 12 strains, is not used here.
- **Layout**: final size 16 x 10.55 cm, cropped tightly to the content with
  white margins of about 0.1–0.4 cm and about 0.7 cm between tree and legend
  (the original canvas was 21.5 x 15.5 cm), Arial 10 pt,
  `figures/figS14_three_method_tree.pdf` (vector) and `.png` (600 dpi). The
  plotting script writes hidden temporary files and then replaces the released
  files, so a new file stays as `*_new.pdf` / `*_new.png` when a viewer holds
  the old one open. Each legend entry is a two-line block: the bold heading
  with n and, on the next line, the meaning of the red and blue points; no
  numeric size key is drawn. Above the point rings the legend states
  "Rings (inner to outer)", and the rings are listed as Fusarium (ring 1,
  innermost), Athelia (ring 2), Differential (ring 3) and the asterisk
  (ring 4, outermost), with *Fusarium* and *Athelia* in italics and the
  thresholds written as "identity >= 97%, ASV coverage >= 90%"; below the
  asterisk entry a separate line reads "and the same genus as the matched
  isolate". Differential ring point sizes run from cex 0.55 to 1.70, with the
  upper bound lowered from 2.10 to reduce overlap in dense regions without
  changing the size encoding. Branches are `#9A9A9A`, and the three numeric
  rings sit on light gray bands `#F4F4F4` (1.075–1.205, 1.225–1.355 and
  1.375–1.505).

## Running

```bash
cd Fig5
Rscript run_all.R   # runs all six scripts in order and writes output/sessionInfo.txt at the end
```

Individual scripts can also be run from the `Fig5/` root (each detects `.` or
`..` automatically):

```bash
Rscript code/match9_annotate.R                    # annotates the nine strains x core ASV matches, writes data/match9_*.csv
Rscript code/field_pot_analysis.R                 # cleaning and statistics, writes output/
Rscript code/field_pot_plot.R                     # per-trait boxplots and stacked disease figure, writes figures/
Rscript code/field_pot_disease_index.R            # disease index table and bar plot, writes output/ and figures/
Rscript code/figS14_build_tree_and_annotations.R  # Figure S14: union, annotation, 6-mer NJ tree and layout tables, writes output/figS14_*
Rscript code/figS14_plot_tree.R                   # Figure S14: circular tree and annotation rings, writes figures/figS14_three_method_tree.pdf|png
```

`blast/run_blastn.sh` runs on the server (see `blast/README.md`), and its
result files have been copied into `blast/`. The R scripts use relative paths
(`FIG_ROOT` detects `.` or `..`) and run from the `Fig5/` root;
`code/match9_annotate.R` reads taxonomy and set lists from `../Fig6/data/`, so
Fig5 must sit beside Fig6 in the same parent folder. Required R packages:
dplyr, tidyr, ggplot2, agricolae, dunn.test, scales, ape and Biostrings; R
4.5.2 was used (`D:/R/r/R-4.5.2/bin/Rscript.exe`). `match9_annotate.R` uses
base R only.

## Open questions

- The meaning of the treatment codes (what inoculation or management each of
  CK, QL1-1 and the nine treatments represents) is not given in the sheet, so
  figures and tables keep the original codes; the final figure legend should
  spell out the treatments and replicate numbers.
- Strain identifiers are spelled differently: the sampling sheet and the
  statistical outputs use BL06 (digit 0), whereas the original strain sequence
  workbook `菌株序列数据表.xlsx` uses BLO6 (letter O). The spellings should be
  unified before submission.
