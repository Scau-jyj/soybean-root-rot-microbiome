# Figure 6: Antagonism in dual culture, greenhouse performance and field validation

Code and data required to reproduce Fig. 6 of the manuscript and the
three-method comparison of the ASV screen that was previously released as a
separate Fig. S5 package. The figure has six panels. Two of them come from the
dual-culture plates: the colony radius of *Fusarium* sp. and *S. rolfsii* growing
towards each strain, and the growth inhibition calculated from that radius. Two
come from the pot experiment: the disease grade and the main root length of the
inoculated plants. The last two come from the field trial: the disease index (DI)
across the three 2025 surveys for the strains with negative (E) or positive (F)
mean relative control efficacy. The per-plant distributions behind the two pot
panels are delivered separately in the FigS6 package from the same scoring
sheet, and the disease-grade composition of the field plots is delivered in the
FigS7 package. The package also carries the circular phylogeny of the strain
collection behind the 12 core strains, and the three-set Venn diagram that
compares the three ASV-screening methods (`figures/fig6_three_methods.png`).

Every result in `figures/`, `output/` and `tables/` is written by the scripts in
`code/`. No intermediate file has been edited by hand.

---

## Contents

```
Fig6/
├── README.md
├── run_all.R
├── code/
│   ├── fig6_dual_culture.R            # colony radius and inhibition
│   ├── fig6_greenhouse.R              # pot disease grade, main root length and nodule summary
│   ├── fig6_field.R                   # field disease index and control efficacy
│   ├── fig6_strain_tree.R             # collection phylogeny
│   ├── figS5_method1_strain_match.R   # the 83 reproducible inhibitors vs the
│   │                                  # 1683 core ASVs (local alignment)
│   ├── figS5_method2_core_stage.R     # stage-wise differential ASVs from the
│   │                                  # Fig. 3 core-ASV DESeq2 screen
│   ├── figS5_method3_103.R            # block-wise pathogen-associated screen
│   │                                  # (the main-text Fig. 4 criteria)
│   ├── figS5_make_tables.R            # the five tables in tables/
│   └── figS5_three_methods.R          # Venn diagram and region table
├── data/                              # all inputs, read-only
│   ├── F5_pathogen_radius_inhibition.xlsx
│   │     summary_mean_SE      mean, SE and inhibition per strain and pathogen
│   │     raw_dots_radius      per-plate colony radius (cm)
│   │     raw_dots_inhibition  per-plate inhibition (%)
│   │     method_notes         provenance of the measurements
│   ├── pot_disease_grades.csv         # one row per plant: strain, grade, length, nodules
│   ├── field_disease_index.csv        # DI and grade counts per strain, group and survey
│   ├── field_control_efficacy.csv     # relative control efficacy per strain and survey
│   ├── strain_collection.csv          # 658-isolate collection: screening rounds and 16S
│   ├── core1683_ASV.fasta             # sequences of the 1683 core ASVs (root 1001 + rhiz 1312)
│   ├── 16s_ASV_taxonomy.csv           # taxonomy of the 16S ASVs
│   ├── fig4_asv_allstat.csv           # per-pair statistics of the Fig. 4 screen
│   ├── fig4_asv_strain_matches.csv    # ASV x isolate matches against the collection
│   ├── fig3_16S_sig_ASV_master.csv    # Fig. 3 stage-wise core-ASV DESeq2 master table
│   ├── method1_99.csv                 # strain-anchored ASVs, written by step 5
│   ├── method2_114.csv                # stage-wise differential ASVs, written by step 6
│   ├── method3_103.csv                # pathogen-associated ASVs, written by step 7
│   ├── archive/
│   │   └── method2_125_maturity_fourgroup.csv  # superseded Method 2 list
│   └── tree/                          # exported geometry of the 620-tip tree
│       ├── tips.csv                   # tip angle, depth and draw order
│       ├── internal.csv               # internal-node geometry
│       ├── tip_family.csv             # family assignment per tip
│       ├── meta.txt                   # root node and maximum depth
│       └── F5_tree_annotations.csv    # antagonism class and core-set flag
├── tables/                            # released tables, written by step 8
│   ├── methods_thresholds.csv         # threshold and model of each method
│   ├── set_definitions.csv            # one-paragraph definition of each set
│   ├── membership_273.csv             # membership of every union ASV
│   ├── shared_all_three.csv           # the ASVs shared by all three methods
│   └── tableS_method3_103.csv         # the 103 ASVs of method 3 in full
├── output/                            # created on first run
└── figures/                           # created on first run
```

`pot_disease_grades.csv` is the pot scoring sheet; it was named
`盆栽病害统计.csv` in the working folder and is renamed here for a portable
path.

`field_disease_index.csv` is the working export `F6_field_DI.csv` with English
column names, the two group labels written as `Antagonist` and
`Pathogen control`, and the strain codes written as the new collection numbers
(see Strain identifiers). It has one row for each of the
12 strains × 2 groups × 3 survey dates (72 rows); each row carries the plant
count, mean grade, DI and the counts in grades 0 to 5. In the script the grade
counts are checked to sum to the plant count and DI is checked against
Σ(grade × plants) / (5 × total plants) × 100. `field_control_efficacy.csv` is
`F6_field_efficacy.csv` with the same strain renaming, giving the antagonist DI,
paired pathogen-control DI and relative control efficacy per survey. The trial
is the same one whose grade composition is plotted in Fig. S7.

The circular phylogeny of the 620 isolates is drawn by `fig6_strain_tree.R` from
`data/tree/`; the screening funnel panel has been retired and its counts are
reported in the figure legend.

## Requirements

R 4.5.2 or later, with:

| Package | Version used |
|---|---|
| ggplot2 | 4.0.4 |
| readxl | 1.5.0 |
| agricolae | 1.3-7 |
| multcompView | 0.1-11 |
| ragg | 1.5.2 |
| Biostrings, pwalign (Bioconductor) | step 5 only |

`output/sessionInfo.txt` is written once at the end of `run_all.R`, after all
nine steps, and records the exact versions used.

## Running

From the project root (the folder that contains `data/`):

```bash
Rscript run_all.R
```

The first four steps are independent and can be run on their own:

```bash
Rscript code/fig6_dual_culture.R
Rscript code/fig6_greenhouse.R
Rscript code/fig6_field.R
Rscript code/fig6_strain_tree.R
```

Each takes a few seconds. The five steps of the three-method comparison also run
on their own, in this order (the table and Venn steps read the lists written by
the three method steps):

```bash
Rscript code/figS5_method1_strain_match.R
Rscript code/figS5_method2_core_stage.R
Rscript code/figS5_method3_103.R
Rscript code/figS5_make_tables.R
Rscript code/figS5_three_methods.R
```

The full run takes about eight minutes, almost all of it in the method-1 step
(1683 ASVs x 44 isolate sequences, both orientations). All paths are relative to
the project root, so the folder can be moved or renamed without editing the
code.

## Outputs

| File | Content |
|---|---|
| `figures/fig6_colony.png` and `.pdf` | colony radius in dual culture, 9.0 x 6.0 cm |
| `figures/fig6_inhibition.png` and `.pdf` | growth inhibition in dual culture, 9.0 x 6.0 cm |
| `figures/fig6_root_length.png` and `.pdf` | main root length in the pot test, 9.0 x 7.0 cm |
| `figures/fig6_disease_grade.png` and `.pdf` | disease grade in the pot test, 9.0 x 7.0 cm |
| `figures/fig6_field_promoting.png` and `.pdf` | field DI, negative mean efficacy (E, n = 7), 9.0 x 5.5 cm |
| `figures/fig6_field_suppressive.png` and `.pdf` | field DI, positive mean efficacy (F, n = 5), 9.0 x 5.5 cm |
| `figures/fig6_strain_tree.png` and `.pdf` | circular phylogeny of the collection, 620 tips, 19.2 x 10.0 cm |
| `figures/fig6_three_methods.png` and `.pdf` | three-set Venn diagram of the three ASV-screening methods, 7.00 x 5.00 cm (wide layout; set labels on one line) |
| `output/fig6_dual_culture_summary.csv` | mean inhibition per strain and pathogen |
| `output/fig6_greenhouse_summary.csv` | mean, SE, n and LSD letter per strain for grade, root length and nodule number |
| `output/fig6_field_summary.csv` | mean relative control efficacy and efficacy class per strain |
| `output/intersections_summary.csv` | the seven Venn regions and the union, with their ASVs |
| `output/figS5_method1_pairs.csv` | every qualifying ASV x strain pair of method 1 |
| `output/figS5_method2_hits.csv` | every qualifying ASV x stage x compartment hit of method 2 |
| `tables/` | the five released tables of the three-method comparison |

The per-plant panels that accompany the pot results (disease grade, nodule
number and main root length, 9.0 x 5.0 cm) carry no statistics: they show the 7
to 18 plants behind each mean. They are part of a supplementary figure and are
drawn by the FigS6 package from the same scoring sheet.

## Dual culture

Each strain was grown on the same plate as one pathogen and the colony radius
was measured after the plates had been scored. The radius of the pathogen colony
in the absence of a strain (CK) is drawn as a dashed line, 3.888 cm for
*S. rolfsii* and 4.029 cm for *Fusarium* sp.

Inhibition is the radius reduction relative to CK. The upper limit of the panel
is 100%, and the 50% line marks the cut used to call a strain antagonistic
against both pathogens. Nine of the 12 strains clear that line against both
pathogens. The three that do not are BAF32, BAS51 and BM80.

Strains are ordered by their inhibition of *S. rolfsii*, from BAF29 at 81.3% to
BAF32 at 37.6%. The mean radius of the antagonists ranges from 0.73 cm to
3.03 cm.

## Pot experiment

156 plants were scored across 14 treatments: the pathogen-only control (GF), the
un-inoculated control (CK) and the 12 strains, with 7 to 18 plants per
treatment. Disease grade is scored 0 to 5, so a lower grade is the better
outcome; root length and nodule number are read the other way round.

Letters are Fisher LSD at *P* = 0.05 over the treatment factor, computed
separately for grade, root length and nodule number. All three use a
pairwise-consistent compact letter display: letter sets are the maximal cliques
of the non-significant pairs, labelled a, b, c ... in order of decreasing mean,
so every pair sharing a letter is non-significant and every non-significant
pair shares a letter. This reproduces the groupings in Table S13, including
the root-length letters of BAW69, BL06 and BM80 (`bc`, sharing `b` with BAF31
and BAF30, both of which differ from them at *P* = 0.050-0.063). Nodule letters
are written to the summary table only (they are not drawn). A treatment is called different from
GF only when it shares no letter with GF, which avoids reading a shared letter
as a difference. Under that rule four treatments have a grade significantly
below GF: CK (0.72 against 3.44), BAF30 (1.00), BM4 (1.25) and BAF31 (1.67).
They are drawn in orange and identified in the legend. CK carries no pathogen,
so it falls in the same class as the antagonistic strains, which is why the
legend names the class by the outcome rather than by treatment.

The root-length panel carries no highlighting. No antagonist is significantly
taller than GF, the closest being BAF31 (*P* = 0.065, letters ab against bc), and
the only treatment significantly above GF is CK, which is not an antagonist
treatment. All points therefore share one colour and the legend is dropped.

## Field trial

The field trial was surveyed on 20 June, 27 June and 4 July 2025. At each
survey the disease index was recorded for each of the 12 antagonist treatments
and its paired pathogen-inoculated control, from 355 plants per survey (194
antagonist-treated and 161 control plants; 1,065 plants in all). DI is
Σ(grade × plants) / (5 × total plants) × 100 on the 0 to 5 grade scale.

The 12 strains are split by the sign of their mean relative control efficacy
across the three surveys, calculated as
(control DI − antagonist DI) / control DI × 100:

- positive mean, panel F (n = 5): BM80 (23.0%), BM4 (18.7%), BAF30 (13.5%),
  BL06 (12.7%) and BG73 (12.3%);
- negative mean, panel E (n = 7): BAW69 (−15.5%), BAO23 (−27.3%), BAF31 (−31.6%),
  BAS51 (−31.7%), BAF29 (−38.2%), BAF32 (−153.3%) and L-18 (−311.1%).

In each panel solid lines with points are the antagonist treatments and dotted
lines of the same colour are the corresponding pathogen controls; the label at
the right of each line gives the strain and its mean relative control efficacy.
The positive-mean strains generally stayed below their paired controls, although
BAF30 exceeded its control at the 27 June survey (29.41 versus 27.14). The
disease-grade composition of the same plots is drawn in the FigS7 package.

## Strain-collection phylogeny

`fig6_strain_tree.R` draws the circular neighbour-joining tree of the 620
isolates that carry a usable 16S sequence from the exported tree geometry in
`data/tree/`, and reads no input of the correlation or matching steps. Each tip
is coloured by the 12 families named in the legend, with the remaining tips pooled
as Other families and Unclassified. The two pooled categories are drawn in two
light greys, 121 tips assigned to a family outside the 12 and 42 with no family
assignment. Both keep a legend entry: grey covers 163 of the 620 tips, so the
mapping has to be declared inside the figure and cannot be left to the caption,
which only explains what the two categories mean. The legend sits as a compact
block in the upper-right corner of the canvas: the 14 colour entries in two
columns of seven rows, then the three antagonism classes and the core-set mark
stacked one per row below them. An inner circle of dots marks
the antagonism class against Fusarium, with size and colour rising from weak to
strongest, and an outer circle of stars marks the core strains.

The screening record that reduced the 658 isolates to the 12 core strains is no
longer drawn on the canvas; it is given in the figure legend: 658 isolates were
collected, 114 remained after the primary screen, 83 after the secondary screen,
27 at the high-antagonism stage and 12 form the core set. The counts are
quantities of the screening design rather than results of the correlation
analysis. Of the 12 core strains, 11 are marked on the tree; the twelfth is L-18,
recorded as YSD71 in the isolation records, and the collection workbook has no
entry for YSD71 and therefore no sequence for it, so the star count of 11 follows
from the data rather than from a dropped entry.

The canvas is 19.2 x 10.0 cm: the tree on the left (9.98 cm wide) and the legend
as a compact two-column block in the upper-right corner (the 14 families in two
columns of seven rows, the three antagonism classes and the core-set mark on
separate rows below), titled at 10 pt with entries at 8 pt. The legend occupies
the upper part of the right side only (rows 0.36 cm apart), ending 5.15 cm above
the bottom edge, leaving a 9.0 x 5.15 cm area free below it. The three-method
Venn diagram placed there is 7.00 x 5.00 cm, a wide layout with the two upper
circles spread horizontally and the lower circle flattened so that all seven
regions stay large enough to label; its set names and sizes are written on one
line each. Tip coordinates,
the 620-tip count and the maximum depth are read from `data/tree/`, so the script
reproduces the drawn tree; the alignment and the tree itself were built before
this step and are not rebuilt here. The tree geometry was exported once from the
collection sequences: `tips.csv`, `internal.csv` and `meta.txt` give the
coordinates, `tip_family.csv` gives the family of each tip, and
`F5_tree_annotations.csv` adds the antagonism class and the core-strain flag.

## Three-method comparison of the ASV screen (formerly Fig. S5)

The five `figS5_*.R` scripts and their data were moved here from the separate
FigS5 package. They reproduce the three-set Venn diagram that compares the ASV
lists selected by the three screening methods, together with the screening steps
themselves and the tables that list the ASVs behind each number of the diagram.
The three methods are defined as follows.

| Set | Name | n | Selection |
|---|---|---|---|
| Method 1 | Strain-anchored ASVs | 99 | 16S of the 83 reproducible inhibitors (44 with sequences >= 300 bp) against the 1683 core ASVs, >=97% identity over >=90% of the ASV |
| Method 2 | Differential ASVs | 114 | Core ASVs, DESeq2 Healthy vs root-rot (G) fitted separately in each developmental stage (Seedling, Podding, Maturity) and compartment (root, rhizosphere) on the core ASVs of that compartment; padj < 0.05 and \|log2FC\| > 2 (both directions); 125 ASV x comparison hits merged to 114 distinct ASVs |
| Method 3 | Pathogen-associated ASVs | 103 | Spearman against ITS-inferred Athelia and Fusarium abundance, abs(rho) >= 0.4 and block-wise Benjamini-Hochberg q < 0.05 in any pathogen x niche x stage combination (the Fig. 4 screen) |

Method 1 uses the round-2 dual-culture outcome recorded in
`data/strain_collection.csv` (`round2_dual_culture` = strong /
exceptionally_strong / weak, 83 isolates). 16S sequences were available for 79 of
them; 44 of these were >= 300 bp and were used in the alignment (35 were shorter
than 300 bp and the remaining 4 had no usable sequence). The result was
cross-validated against BLASTn (BLAST+ 2.17.0, task blastn, E <= 1e-5, same
identity and coverage thresholds): both approaches return the same 268
qualifying pairs and the same 99 anchored ASVs.

Method 2 is the stage-wise core-ASV DESeq2 screen of Fig. 3. The released Fig. 3
master table (`data/fig3_16S_sig_ASV_master.csv`, written by
`Fig3/code/fig3_period_deseq2.R`) contains every ASV with adjusted P < 0.05 in
each of the six stage x compartment comparisons of healthy versus root-rot (G)
plants, in both directions; positive log2FC denotes enrichment in healthy
plants. `code/figS5_method2_core_stage.R` keeps the hits with adjusted P < 0.05
and |log2FC| > 2 and merges them across the six comparisons: 125 ASV x stage x
compartment hits correspond to 114 distinct ASVs. The full hit table is
`output/figS5_method2_hits.csv`; `data/method2_114.csv` gives the per-ASV
summary (number of comparisons, stages, compartments, directions, largest
|log2FC| and smallest adjusted P). The earlier maturity four-group list
(`method2_125_maturity_fourgroup.csv`) is kept only in `data/archive/` and is no
longer used by any script.

Method 3 is compiled from `data/fig4_asv_allstat.csv` by
`code/figS5_method3_103.R`; it is the main-text Fig. 4 screen.

The Venn regions are computed from the lists on every run, not stored in the
code, and the script stops if the seven regions do not add up to the union:

| Region | n |
|---|---|
| Method 1 only | 77 |
| Method 2 only | 81 |
| Method 3 only | 74 |
| Methods 1 and 2 | 12 |
| Methods 1 and 3 | 8 |
| Methods 2 and 3 | 19 |
| All three | 2 |
| Union | 273 |

The two ASVs shared by all three methods are ASV_88 and ASV_190;
`tables/shared_all_three.csv` gives their full record, and
`tables/membership_273.csv` the membership of every union ASV.

## Strain identifiers

The 12 core strains are labelled with their new collection numbers (菌库编号)
from `课题组菌库.xlsx`, sheet `功能菌株-二级菌库`, which lists each old isolation
code (保存号) together with its new number(s). Where a strain has several
numbers for the same sequence, the first one is used:

| Old code | New code |
|---|---|
| CD03 | BAF32 |
| G011N3 | BM80 |
| KLY11 | BM4 |
| KLY14 | BG73 |
| KLY7 | BL06 |
| LB10 | BAW69 |
| M2 | BAS51 |
| ZL05 | BAF29 |
| ZL11 | BAF30 |
| ZL18 | BAO23 |
| Z-4 | BAF31 |
| L-18 | L-18 |

Z-4 is recorded as zl4/YSD58 in the workbook, where it has a sequence but no new
number; the code BAF31 comes from the `Z4` entry in sheet `有菌库编号无序列` and
matches `新菌库编号` of `strain658.csv`. L-18 (L18/YSD71) has no number of its own:
the workbook lists BAO23/BAS48 for it as well, the same pair as ZL18, and flags
the pair as two different bacteria sharing one number, so the old label is kept.
The replacement was made in the released sheets (dual-culture workbook, pot
scoring sheet, field tables and the three tree files). The two method-1 tables,
`data/method1_99.csv` (`best_strain`) and `output/figS5_method1_pairs.csv`
(`strain`), are written under the same new numbers: the method-1 step reads the
isolation codes of `strain_collection.csv` and applies the table above when the
two files are written, leaving the collection workbook itself unchanged. The
658-isolate workbook `strain_collection.csv` still carries the old codes in
`strain_id` and the new ones in `strain_id_collection`, and
`data/fig4_asv_strain_matches.csv` keeps the original isolation codes because it
is the Fig. 4 output.

## Reproducibility

A clean run from a copy of `code/` and `data/` reproduces the released figures
and tables: CSV byte for byte, PNG byte for byte, PDF up to the creation
timestamp and document identifier.

Two details of the working environment are handled in the code rather than in
the documentation:

- The replicate points in the dual-culture panels are spread by a random jitter,
  and the working script drew that jitter without a seed, so two runs of it do
  not agree with each other and its earlier panels cannot be reproduced exactly.
  `fig6_dual_culture.R` calls `set.seed(20261214)` before drawing, which fixes
  the exported raster. The means, standard errors, letters and thresholds are
  unaffected by the seed and are reported in `output/`.
- The raster device resolves the output path through the C locale and cannot
  open a directory whose name is not ASCII. PNG panels are therefore rendered to
  an ASCII staging directory (`%PUBLIC%/r_fig_cache`) and copied into
  `figures/` afterwards. PDF panels are written directly, and the staging copy
  is overwritten on every run.

The two pot panels and the two field panels, which carry no jitter, are
unchanged by any of this and match the panels of the working figure byte for
byte, except for the root-length panel: its letters of BAW69, BL06 and BM80
were corrected from `c` to `bc` to agree with Table S13, and the legend of the
two field panels now writes "Pathogen control" with a capital P to match
"Antagonist treatment". The assembled final figure (`figure/fig6.pdf` and
`fig6.tif`) still carries the earlier `c` for those three treatments and the
lower-case legend label; the disease-grade panel is unchanged.

As in the Fig. 2 to Fig. 4 repositories, the tables written by `utils::write.csv`
carry CRLF on Windows and LF on Linux or macOS, so the same numbers can differ
in line endings on another platform.
