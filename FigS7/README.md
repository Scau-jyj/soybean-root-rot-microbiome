# Figure S7: disease-grade composition in the field trial

Code and data required to reproduce the supplementary figure of the manuscript
that shows how the field plants were distributed over the disease grades at the
three 2025 surveys. The figure has three panels: A, 20 June; B, 27 June; C, 4
July. Each bar is one treatment, stacked by disease grade 0 to 5, and the
antagonist-treated plots of a strain stand next to its pathogen-inoculated
control plots. Grades run from pale yellow (0) to dark red (5).

Every panel in `figures/` and the table in `output/` is written by the script in
`code/`. No intermediate file has been edited by hand.

---

## Contents

```
FigS7/
├── README.md
├── run_all.R
├── code/
│   └── figS7_field_disease_grade.R   # the three panels and the grade legend
├── data/                             # all inputs, read-only
│   ├── field_disease_grades.csv      # one row per treatment, date and grade
│   └── field_control_efficacy.csv    # relative control efficacy per survey
├── output/                           # tables, created on first run
└── figures/                          # panels, created on first run
```

## Data

`field_disease_grades.csv` is the per-plot scoring sheet of the field trial: 432
rows, six grades for each of the 12 strains at each of two treatments and three
dates, 1,065 plants in all, 355 at each date. Columns are `strain`, `group`
(`Antagonist` or `Pathogen control`), `grade` (0 to 5), `plants` (plants scored
at that grade) and `date`.

The released copy is the working export `大田发病R.csv` with three mechanical
changes: the file is UTF-8 rather than GBK, the group labels are in English, and
the one abbreviated strain code GN3 is written as G011N3, the spelling used
everywhere else in the manuscript. Each bar of a panel corresponds to one row of
the working wide table (`F6_field_DI.csv`), and its six grades sum to the plant
count of that row; all 72 bars agree, so the two forms carry the same data.

`field_control_efficacy.csv` holds the relative control efficacy of every strain
at each survey (`strain`, `date`, `antagonist_DI`, `control_DI`,
`efficacy_pct`), taken from `F6_field_efficacy.csv`, with the same strain
renaming. It is used only to order the strains.

## Requirements

R 4.5.2 or later, with ggplot2 4.0.4 and its dependencies. `output/sessionInfo.txt`
is written at the end of `run_all.R` and records the exact versions used.

## Running

From the project root (the folder that contains `data/`):

```bash
Rscript run_all.R
```

or the single step on its own:

```bash
Rscript code/figS7_field_disease_grade.R
```

The run takes a few seconds. All paths are relative to the project root, so the
folder can be moved or renamed without editing the code.

## Outputs

| File | Content |
|---|---|
| `figures/figS7a_field_20Jun.png` and `.pdf` | grade composition on 20 June 2025, 10.0 x 6.0 cm |
| `figures/figS7b_field_27Jun.png` and `.pdf` | grade composition on 27 June 2025, 10.0 x 6.0 cm |
| `figures/figS7c_field_4Jul.png` and `.pdf` | grade composition on 4 July 2025, 10.0 x 6.0 cm |
| `figures/figS7_legend.png` and `.pdf` | the shared grade scale, 2.4 x 3.4 cm |
| `output/figS7_grade_proportions.csv` | the plotted proportions, with the denominator of each bar |

The panel letter is carried by the file name and not drawn into the panel. The
grade scale is drawn once, on its own canvas, because the three panels share it
and the assembled figure sets it once.

## Strain order

Strains are ordered by their mean relative control efficacy over the three
surveys, from high to low, which is the order of the disease-index curves of
Fig. 5. Five strains have a positive mean and fill the first five positions:
G011N3 (23.0%), KLY11 (18.7%), ZL11 (13.5%), KLY7 (12.7%) and KLY14 (12.3%).
The remaining seven follow, from LB10 (-15.5%) to L-18 (-311.1%). Both facets of
a panel keep the full twelve positions, so a strain stands in the same place in
the antagonist and in the pathogen-control facet.

## Reproducibility

A clean run from a copy of `code/` and `data/` reproduces the released panels:
PNG byte for byte, PDF up to the creation timestamp and document identifier.

Two details are worth recording:

- The working panels (`figSa` to `figSc` in the analysis folder) carry the same
  bars, facets and scale. Checked pixel by pixel against them, the only differing
  region is the title line, because the working title ran the date against the
  parenthesis (`composition(20 Jun 2025)`) and the title here reads
  `composition (20 Jun 2025)`. The legend is byte-identical to the working one.
- The raster device resolves the output path through the C locale and cannot
  open a directory whose name is not ASCII. PNG panels are therefore rendered to
  an ASCII staging directory (`%PUBLIC%/r_fig_cache`) and copied into
  `figures/` afterwards. PDF panels are written directly. The legend is base
  graphics rather than a `ggplot` object and is written to the same staging
  directory with `png()`.

As in the other repositories of this manuscript, the table written by
`utils::write.csv` carries CRLF on Windows and LF on Linux or macOS, so the same
numbers can differ in line endings on another platform.
