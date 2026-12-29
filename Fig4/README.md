# Figure 4: Bacterial taxa associated with the two pathogen signals

Code and data required to reproduce Fig. 4 of the manuscript and the two
supplementary tables that accompany it. The figure shows the Spearman rank
correlations between the relative abundance of each bacterial genus and the
culture-anchored abundance of Fusarium or Athelia, computed separately in each
compartment and developmental-stage block. The tables extend the same analysis
to the core ASV level and report which of the associated ASVs match a cultured
strain. The circular phylogeny of the strain collection and the screening record
that accompany those strains are delivered with the Fig. 6 package.

Every result in `figures/` and `output/` is written by the scripts in `code/`.
No intermediate file has been edited by hand.

---

## Contents

```
Fig4/
├── README.md
├── run_all.R
├── code/
│   ├── fig4_pathogen-family_spearman.R    # genus-level panels and their legend
│   ├── fig4_core_asv_association.R        # core-ASV correlations, block-wise BH
│   └── fig4_core_asv_strain_match.R       # associated ASVs to cultured strains
├── data/                                   # all inputs, read-only
│   ├── 16s_level-6.csv                     # genus table, 183 samples
│   ├── 16s_ASV_table.csv                   # ASV table, 183 samples
│   ├── 16s_ASV_taxonomy.csv                # seven-rank taxonomy of the ASVs
│   ├── dadou16s_root_0.005core_ASV.csv     # core ASVs in roots, 1,001
│   ├── dadou16s_0.005rhiz_core_ASV.csv     # core ASVs in the rhizosphere, 1,312
│   ├── ASV.fasta                           # representative sequence of every ASV
│   ├── pathogen_genes_relative_abundance.csv
│   └── strain658.csv                       # 16S sequences of the cultured collection
├── output/                                 # tables, created on first run
└── figures/                                # panels, created on first run
```

The stage x compartment DESeq2 screen that defines the 129 healthy-enriched
ASVs used in the isolate matching part of the microbiome-guided selection
analysis is not part of this package. It is delivered as the standalone folder
`../Healthy_enriched_ASV_DESeq2/`, with its own `README.md`, `run_all.R`, `data/`
and `output/`; its five inputs are byte-identical to the copies in `data/`.

## Requirements

R 4.5.2 or later, with:

| Package | Version used |
|---|---|
| tidyverse | 2.0.0 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| Hmisc | 5.2 |
| ComplexHeatmap | 2.26.1 |
| circlize | 0.4.18 |
| png | 0.1 |
| Biostrings | 2.78.0 |
| pwalign | 1.4.0 |

`output/sessionInfo.txt` is written once at the end of `run_all.R`, after all three
steps, and records the exact versions used. The step scripts do not write it, so
running one of them on its own cannot leave a record that omits the packages the
other steps load.

## Running

From the project root (the folder that contains `data/`):

```bash
Rscript run_all.R
```

The three steps can also be run on their own. Step 3 is sequential after step 2,
because the matching step reads the ASV sequences written by the association
step. Step 1 is independent of the other two and shares no input with them.

```bash
Rscript code/fig4_pathogen-family_spearman.R
Rscript code/fig4_core_asv_association.R
Rscript code/fig4_core_asv_strain_match.R
```

The first two steps take about ten seconds each and the third about four minutes.
All paths are relative to the project root, so the folder can be moved or renamed
without editing the code.

## Outputs

| File | Content |
|---|---|
| `figures/fig4_Fusarium.png` and `.pdf` | Fusarium panel, 11 genera |
| `figures/fig4_Athelia.png` and `.pdf` | Athelia panel, 24 genera |
| `figures/fig4_legend.png` and `.pdf` | colour scale for rho, drawn separately |
| `figures/fig4_ASV_Athelia_rho06.png` and `.pdf` | ASV-level panel for Athelia at |rho| >= 0.6, 14 rows, 10.35 x 7.92 cm, with rho printed in every tested cell; the ASV panel used in the submitted figure (Fusarium has no ASV above 0.6; its largest |rho| is 0.532) |
| `figures/fig4_ASV_Athelia.png` and `.pdf` | ASV-level panel for Athelia at |rho| >= 0.4, 88 rows, 10.35 x 29.19 cm; reference only, not part of the submitted figure |
| `figures/fig4_ASV_Fusarium.png` and `.pdf` | ASV-level panel for Fusarium at |rho| >= 0.4, 18 rows, 10.35 x 8.27 cm; reference only, not part of the submitted figure |
| `output/fig4_spearman_allstat.csv` | every block x genus x pathogen test, 3,488 rows |
| `output/fig4_asv_allstat.csv` | every block x ASV x pathogen test, 11,584 rows |
| `output/fig4_asv_associations_sig.csv` | the 205 retained ASV associations, 103 ASVs |
| `output/fig4_asv_block_summary.csv` | tested and retained counts per block |
| `output/fig4_sig_ASV.fasta` | sequences of the 103 associated ASVs |
| `output/fig4_asv_strain_matches.csv` | ASV to cultured strain matches, 199 pairs |
| `output/fig4_asv_strain_covered.csv` | one row per matched ASV, 40 rows |

The ASV panel used in the submitted figure is the `rho06` panel, drawn at
|rho| >= 0.6. It prints the Spearman rho of every tested cell to two decimals,
in black with the significance stars appended where a cell passes the threshold,
so that the size of each correlation can be read from the panel itself. The two
0.4 panels (`fig4_ASV_Athelia` and `fig4_ASV_Fusarium`) come from the same loop
and are retained only as reference views; they are not part of the submitted
figure. Fusarium has no ASV above 0.6, so the 0.6 cut yields an Athelia panel
only.

`fig4_spearman_allstat.csv` carries one row per genus, pathogen, compartment and
stage block, with the Spearman rho, the raw *P* value, the block-wise
Benjamini-Hochberg adjusted value (`q_block`) and the significance flag. The two
panels and the legend are drawn from that table, so any threshold change only
alters the row selection.

`fig4_asv_associations_sig.csv` is the ASV-level counterpart and is formatted
for submission as a supplementary table. It holds one row per ASV, pathogen,
compartment and stage block, with the five higher ranks, the number of samples
(`n`), the number of ASVs tested in that block (`m`), rho, *P* and q. The `m`
column is the Benjamini-Hochberg family size for that block and is the number to
quote in the Methods.

`fig4_asv_strain_matches.csv` holds one row per ASV and matched strain, with the
taxonomy of the ASV, the strongest association that defines it, the original
isolation code of the strain, the strain annotation, and the alignment identity
and length.
`fig4_asv_strain_covered.csv` collapses the same data to one row per ASV, with the
number of matched strains, the best match by identity and the longest alignment.
That second table is the one to cite when the Results state how many associated
ASVs were recovered in culture.

The ASV panels share their column geometry with the genus panels (0.8 cm
columns, 0.40 cm gap between compartments, 10.35 cm canvas), the same blue to
white to yellow scale and grey for not tested. In the formal `rho06` panel every
tested cell is printed with its rho to two decimals; cells that pass the
threshold carry the value in black with the significance stars appended (one,
two or three asterisks for q_block < 0.05, < 0.01 and < 0.001), while the
remaining tested cells carry the value in grey without a star. Rows are 0.36 cm
high so that the printed values stay legible, which gives the 14-row panel its
height of 7.92 cm. Row labels are the ASV ID followed by the genus in italics;
the two combined genus names that do not fit the label area are shortened as in
the genus panels (BCP group, Allorhizobium-N. group), and ASVs without a genus
assignment are labelled Unclassified.

The two 0.4 panels keep the earlier compact cell style, applied to both
pathogens: grey for not tested, a thin white outline between adjacent cells, and
only the significance stars written in the cell, with rho read from the colour
scale. Their rows are 0.30 cm high, which gives the 18-row Fusarium panel the
same height as the genus panel and leaves the 88-row Athelia panel 29.19 cm high.
They share the same labels and geometry as the `rho06` panel and differ only in
the threshold and the cell annotation.

## Analysis settings

- **Blocking.** Correlations are computed separately for each pathogen,
  compartment and stage block, giving eight blocks: root and rhizosphere, each at
  seedling, podding, maturity and all stages pooled. Samples of all four symptom
  categories are pooled within a block, so each block describes covariation
  across the whole population rather than within a symptom group. The design holds
  184 samples, 92 per compartment, of which 183 enter the analysis (RSGF-71 is
  absent from the genus and ASV tables). Within a compartment the block sizes are
  11 for seedling and 9 for podding; maturity holds 72 samples in roots and 71 in
  the rhizosphere, and the pooled block 92 and 91.
- **Genus filter.** The genus-level table holds 796 genus columns after
  removing unclassified lineages, entries without a genus name and ranks whose
  short name begins with a digit. Of these, 218 genera are present in at least
  20% of the samples and enter the correlation analysis. Both numbers refer to
  the delivered `16s_level-6.csv` and are the ones the Methods should state.
- **Core ASVs.** The core sets hold 1,001 ASVs in roots and 1,312 in the
  rhizosphere, with 630 shared and 1,683 distinct in total. An ASV enters a block
  when it is non-zero in at least four samples of that block, so the number
  tested (`m`) varies between blocks even for the same core set.
- **Relative abundance.** Counts are divided by the total bacterial read count of
  the same sample, so the correlations use sample-level relative abundances
  rather than rarefied counts.
- **Correction.** Benjamini-Hochberg correction is applied within each block,
  across all genera, or all ASVs, tested for that pathogen, compartment and
  stage. This is the `q_block` column, and it is the only adjusted value used
  anywhere in the figure or the tables. It is reported as *q* in the manuscript.
  A second, unrelated correction appears only in an internal method-3 working
  table that is not part of this package, where `q_pair` denotes *P* values
  adjusted jointly across the four stage blocks of a single taxon, pathogen and
  compartment; that value is not used in Fig. 4.
- **Display threshold.** A taxon enters a panel or the ASV table when at least
  one of its eight cells reaches |rho| >= 0.4 at q_block < 0.05. In the heatmaps
  every cell of the eight is then shown, coloured by rho on a scale from -1 to 1:
  blue for negative, yellow for positive, white at zero. In the `rho06` panel
  every tested cell also shows its rho to two decimals. An asterisk marks the
  cells that pass the threshold, with one, two or three asterisks for q_block <
  0.05, < 0.01 and < 0.001. Rows are ordered by the largest absolute rho across
  the eight cells.
- **Grey cells.** A grey cell means that the genus was absent from every sample
  of that block, so rho is undefined rather than zero. There are three such cells
  in each panel and they are not missing tests. The fill is `grey94`, a very
  light neutral grey that still separates from the white marking rho = 0 while
  staying well behind the tinted cells. The cell carries no number, and the
  legend repeats the swatch as "Not detected", outlined so that the swatch stays
  visible at that lightness. The two states should not be collapsed to a single
  colour: white would claim a computed rho of zero for a genus that was never
  observed in that block.
- **Statistical power.** Seedling and podding blocks contain 11 and 9 samples,
  while the Benjamini-Hochberg families hold 210 to 336 and 200 to 470 tests
  respectively. At n = 9, rho must exceed 0.67 to reach unadjusted *P* < 0.05,
  and no taxon survives correction across several hundred tests. Significant
  associations therefore concentrate in the maturity block (n = 71 to 72) and
  the pooled block (n = 91 to 92); the root seedling block retains three cells
  for the genera and one for the ASVs, and no cell reaches the threshold in
  either podding block. This is a limit of power, not of coverage, and the figure
  legend or the Results should say so.
- **Compartment layout.** Each panel is one heatmap split into a root half and a
  rhizosphere half, four stage columns each, with the compartment name above
  each half. The split is drawn with a 0.4 cm gap so that the two compartments
  read as one panel without being mistaken for adjacent stage blocks.

## Matching to cultured strains

Each associated ASV is compared with every 16S sequence in the collection in both
orientations, using local alignment with a match score of 2, a mismatch penalty
of 3, a gap opening penalty of 5 and a gap extension penalty of 2. A pair is
retained when identity is at least 97% over an alignment of at least 200 bp. An
8-mer pre-screen limits alignment to candidates that share at least 30 k-mers.

The collection holds 658 strains. Of these, 38 have no sequence at all, recorded
as the character 无 in the sequence field, and 119 have a sequence shorter than
200 bp, so 501 can reach the length threshold; the remaining strains are still
screened for the length criterion and cannot pass it by definition. The 103
associated ASVs yield 199 pairs, covering 40 ASVs (39%) and 106 strains. Coverage
is 40% of the 88 Athelia-associated ASVs and 33% of the 18 Fusarium-associated
ASVs. An ASV is counted as covered when at least one strain passes both
thresholds.

The pre-screen was checked by aligning five unmatched ASVs against all 501 usable
strains in both orientations, with no additional pair reaching 97% identity over
200 bp.

Identity at 97% over a 350 bp fragment of the V3 to V4 region typically resolves
to genus or family rather than species. Of the 199 pairs, 119 carry a genus name
on both sides; 89 agree and 30 differ, and 80 are not assessable because the ASV
or the strain annotation stops above the genus. The matches are therefore close
cultured relatives of the ASVs, not proof that a given strain represents an ASV.
The Results should say so.

## Strain-collection phylogeny

The circular phylogeny of the 620 isolates and its screening annotation are
delivered with the Fig. 6 package (`code/fig6_strain_tree.R`); the matching step
here reads none of its inputs and does not draw it.

## Identifiers for cultured strains

Strains are cited by the original isolation code (`原始编号`), for example LY25 or
MS144+1. It is unique across all 658 strains and is the only identifier carried
into `fig4_asv_strain_matches.csv`. This is the identifier set used by the
phylogeny delivered with Fig. 6: of the 620 tree tips, 591 match an original code
exactly, 11 carry the new collection number of a Fig. 6 core strain and 15 more
differ only by a trailing underscore or a `-v2` suffix (MS144_1 for MS144+1,
sy024-1_ for sy024-1大). The remaining three tips, 885Da, 899_ and 899_-v2, are
reference sequences rather than isolates. All 106 strains recovered here
therefore appear in that tree under one spelling or another; for the single
renamed strain among them, KLY14, the tree tip is labelled BG73.

The sheet also carries a culture collection number (`新菌库编号(0StrainID)`), for
example BAU60, assigned when the isolates were deposited. It is not unique: 159
strains have none, 353 strains list several numbers in one field, and 29 numbers
are shared by more than one isolate. Because it cannot serve as a key and is not
needed to identify a strain, it is not exported. The mapping from cultured
isolates to ITS ASVs that defines the pathogen signals was built with those
collection numbers; the strain identities in that mapping are the original codes,
which is what the tables here report.

Because one strain can be written in more than one way across tables, any passage
that cites a strain should use the original isolation code with the spelling given
in `strain658.csv`. The 12 core strains of Fig. 6 are the exception: that package
labels them with the new collection numbers, BAF32, BM80, BM4, BG73, BL06, BAW69,
BAS51, BAF29, BAF30, BAO23 and BAF31 for CD03, G011N3, KLY11, KLY14, KLY7, LB10,
M2, ZL05, ZL11, ZL18 and Z-4, respectively, while L-18 keeps the old label because
it has no number of its own. The Fig. 6 tree and the Fig. 6 pot and field sheets
use these new numbers, so KLY14, the only renamed strain among the 106 matched
strains reported here, is written as KLY14 in `fig4_asv_strain_matches.csv` and as
BG73 in the Fig. 6 tree.

## Reproducibility

A clean run from a copy of `code/` and `data/` reproduces the released tables
and figures: CSV byte for byte on Windows, PNG byte for byte, PDF up to the
creation timestamp. As in the Fig. 2 and Fig. 3 repositories, the table written
by `utils::write.csv` carries CRLF on Windows and LF on Linux or macOS, so the
same numbers can differ in line endings on another platform.

The panels are written through the default `png` device at 600 dpi, with the
physical size of each canvas set from the rendered content: 10.35 x 8.28 cm for
the Fusarium panel, 10.35 x 14.86 cm for the Athelia panel and 2.80 x 5.00 cm for the
legend. The
legend canvas is wider than its content because it holds the colour bar, its
labels and the "Not detected" swatch, and it is drawn on its own rather than
beside a panel because the two correlation panels differ in height and a shared
legend would have to be placed by hand in the layout software.

The two correlation panels share the same width and the same column geometry:
each compartment block is 3.00 cm wide, so each of the four colony-stage columns
is 0.75 cm and the two blocks sit 0.40 cm apart, which leaves the cells at
identical positions in the two panels. Because they carry different numbers of
genera and the longest genus name differs (Clostridium_sensu_stricto_11 against
Pseudorhodoferax), the row-label column is padded on the left to the width of the
longer name before drawing. Without that padding the heatmap body would start
0.4 cm further left in the Athelia panel, and the columns would not line up when
the two panels are stacked in one figure.

## Notes on the inputs

**Pathogen signals.** `pathogen_genes_relative_abundance.csv` holds the
culture-anchored relative abundance of Fusarium and Athelia for the 184 samples
of the design, 183 of which are also in the genus and ASV tables. The mapping from cultured isolates to ITS
ASVs is not part of this script; it is described in the Methods and used to build
this input table.

**Strain collection.** `strain658.csv` is `Sheet1` of `658株菌总表.xlsx`, which is
held outside this repository in the screening project at
`V3/Figure_5_core_bicontrol_screening(1)/.../pixelperfect/tree658/`. The eight
original columns are exported unchanged. This workbook is the only source that
carries 16S sequences for the collection; the tree geometry delivered with Fig. 6
describes the 620 tree tips but holds no sequences, so the alignment cannot be
run from it. Of the 56 strains present only in the workbook, 38 have no sequence
and 18 have a sequence but are not represented in the tree.

**Tree geometry.** The exported tree geometry is delivered with the Fig. 6
package (`data/tree/`); the Fig. 4 scripts read none of it.

**Genus names.** The taxonomy table reports some lineages by their full rank
string and the figures abbreviate them to the genus name. Where one genus
appears under several rank strings, the short names are disambiguated by the
script and any duplicate is reported on the console during the run.
