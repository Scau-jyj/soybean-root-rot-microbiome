# Figure S6: per-plant disease grade, nodule number and main-root length

Code and data required to reproduce the supplementary figure of the manuscript
that shows the plants behind the pot results of Fig. 5. The figure has three
panels: A, the disease grade scored 0 to 5; B, the nodule number; C, the main
root length of every plant in the trial. Boxes give the median and interquartile
range, whiskers extend to 1.5 times the interquartile range, and the points are
the individual plants.

Every panel in `figures/` and the table in `output/` is written by the script in
`code/`. No intermediate file has been edited by hand.

---

## Contents

```
FigS6/
├── README.md
├── run_all.R
├── code/
│   └── figS6_per_plant.R        # the three per-plant panels
├── data/                        # all inputs, read-only
│   └── pot_disease_grades.csv   # one row per plant: strain, grade, length, nodules
├── output/                      # tables, created on first run
└── figures/                     # panels, created on first run
```

`pot_disease_grades.csv` is the pot scoring sheet. It is the same sheet that the
Fig. 5 package reads, released here as well so that this folder runs on its own;
it was named `盆栽病害统计.csv` in the working folder and is renamed for a
portable path.

## Requirements

R 4.5.2 or later, with:

| Package | Version used |
|---|---|
| ggplot2 | 4.0.4 |
| ragg | 1.5.2 |

`ragg` is not called directly; it is the raster backend that `ggsave()` selects
here, and the PNG panels are drawn by it at 600 dpi. `output/sessionInfo.txt` is
written at the end of `run_all.R` and records the exact versions used.

## Running

From the project root (the folder that contains `data/`):

```bash
Rscript run_all.R
```

or the single step on its own:

```bash
Rscript code/figS6_per_plant.R
```

The run takes a few seconds. All paths are relative to the project root, so the
folder can be moved or renamed without editing the code.

## Outputs

| File | Content |
|---|---|
| `figures/figS6a_disease-grade.png` and `.pdf` | per-plant disease grade, 9.0 x 5.0 cm |
| `figures/figS6b_nodule.png` and `.pdf` | per-plant nodule number, 9.0 x 5.0 cm |
| `figures/figS6c_root-length.png` and `.pdf` | per-plant main root length, 9.0 x 5.0 cm |
| `output/figS6_per_plant_summary.csv` | median, quartiles, mean and plant count per treatment |

The panel letter is carried by the file name and not drawn into the panel, so
that the letter can be set at the size of the assembled figure.

## The plants

156 plants were scored across 14 treatments: the pathogen-only control (GF), the
un-inoculated control (CK) and the 12 strains. The number of plants per treatment
ranges from 7 (LB10) to 18 (CK); the count of every treatment is in
`output/figS6_per_plant_summary.csv`. Disease grade is scored 0 to 5, so a lower
grade is the better outcome; nodule number and root length are read the other way
round.

The treatments are ordered as in Fig. 5: CK, GF, then the remaining strains by
mean disease grade. No statistic is attached to the panels; the letters and
standard errors of the treatment means are in the Fig. 5 package
(`output/fig5_greenhouse_summary.csv`).

## Reproducibility

A clean run from a copy of `code/` and `data/` reproduces the released panels:
PNG byte for byte, PDF up to the creation timestamp and document identifier. The
three PNG files shipped here are the panels that were drawn for Fig. 5 before the
per-plant set was separated from it, and they are byte-identical to those files.

Two details of the working environment are handled in the code rather than in
the documentation:

- The points are spread by a random jitter. `figS6_per_plant.R` calls
  `set.seed(20261214)` once and renders the panels in the order in which they
  were first drawn (disease grade, main root length, nodule number), so the
  seeded point pattern of each panel is unchanged by the new panel letters.
- The raster device resolves the output path through the C locale and cannot
  open a directory whose name is not ASCII. PNG panels are therefore rendered to
  an ASCII staging directory (`%PUBLIC%/r_fig_cache`) and copied into
  `figures/` afterwards. PDF panels are written directly.

As in the other repositories of this manuscript, the table written by
`utils::write.csv` carries CRLF on Windows and LF on Linux or macOS, so the same
numbers can differ in line endings on another platform.
