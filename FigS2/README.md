# Figure S2: Phylum- and family-level community composition at maturity

Code and data required to reproduce Fig. S2 of the manuscript. The figure has
eight panels: for 16S and for ITS, in the root and in the rhizosphere, at the
phylum and at the family level, it gives the mean relative abundance of the four
symptom classes (Healthy, G, B, BG) in the samples taken at maturity.

Every panel in `figures/` is written by the script in `code/`. No intermediate
file has been edited by hand.

---

## Contents

```
FigS2/
├── README.md
├── run_all.R
├── code/
│   └── figS2_community_composition.R   # all eight panels
├── data/                               # all inputs, read-only
│   ├── 16S/
│   │   ├── phylum_relative_abundance.csv
│   │   └── family_relative_abundance.csv
│   └── ITS/
│       ├── phylum_relative_abundance.csv
│       └── family_relative_abundance.csv
├── output/                             # run record, created on first run
└── figures/                            # panels, created on first run
```

Each table holds one row per sample, one column per taxon and the sample metadata
in trailing columns (`niche`, `disease`, `type`, `grade`, `period`). The 16S
tables carry 183 samples and the ITS tables 184.

## Requirements

R 4.5.2 or later, with ggplot2 4.0.4 and its dependency scales.

## Running

From the project root (the folder that contains `data/`):

```bash
Rscript run_all.R
```

or the single step on its own:

```bash
Rscript code/figS2_community_composition.R
```

The run takes a few seconds. All paths are relative to the project root, so the
folder can be moved or renamed without editing the code.

## Outputs

Eight panels at 6.0 x 8.0 cm, each as PNG (600 dpi) and PDF:

| Target | Compartment | Level | File |
|---|---|---|---|
| 16S | root | phylum | `figS2_16S_root_phylum.png` and `.pdf` |
| 16S | root | family | `figS2_16S_root_family.png` and `.pdf` |
| 16S | rhizosphere | phylum | `figS2_16S_rhizosphere_phylum.png` and `.pdf` |
| 16S | rhizosphere | family | `figS2_16S_rhizosphere_family.png` and `.pdf` |
| ITS | root | phylum | `figS2_ITS_root_phylum.png` and `.pdf` |
| ITS | root | family | `figS2_ITS_root_family.png` and `.pdf` |
| ITS | rhizosphere | phylum | `figS2_ITS_rhizosphere_phylum.png` and `.pdf` |
| ITS | rhizosphere | family | `figS2_ITS_rhizosphere_family.png` and `.pdf` |

The filenames follow the working names `16S_Root_phylum_maturity.png` and so on,
with the target, compartment and level kept in the same order.

## How the bars are built

Samples are restricted to `period == "Maturity"`, to the two compartments in the
title of each panel and to the four classes; `No` and `None` are folded into
Healthy, as in the rest of the manuscript.

Taxa are pooled by their last assigned rank. Two rules are applied before
plotting. First, a taxon whose name begins with a rank prefix, or which carries
`Incertae`, `uncultured` or `Unknown`, is drawn at that rank and labelled with
its prefix (`o:`, `c:`, `p:`), and anything left without a usable name becomes
`unidentified`. Second, relative abundances are recomputed per sample after the
metadata columns are removed, so the bars describe the bacterial or fungal
fraction of the table rather than of the whole read set.

Each bar is the mean of the per-sample profiles within a class, renormalised to
100% after averaging, so that the four bars of a panel are comparable. The eight
most abundant taxa are shown and the remainder is pooled into `Others`. The
panel therefore reports the eight leading taxa of the compartment, not a fixed
taxon list across panels, which is why the legend differs between panels.

## Reproducibility

A clean run from a copy of `code/` and `data/` reproduces the released panels:
PNG byte for byte, PDF up to the creation timestamp. The working panels were
4.5 cm wide, which crowded the four bars and forced the legend into a narrow
column; every panel is now 6.0 cm wide, with the legend free to run in two full
columns.

Two details of the working environment are handled in the code rather than in
the documentation:

- The raster device resolves the output path through the C locale and cannot
  open a directory whose name is not ASCII. PNG panels are therefore rendered to
  an ASCII staging directory (`%PUBLIC%/r_fig_cache`) and copied into `figures/`
  afterwards. PDF panels are written directly.
- PNG and PDF carry the same canvas here. The working script saved the PNG at
  4.5 cm and the PDF at 3.5 cm; the two widths are now both 6.0 cm, so the two
  formats are interchangeable and the PDF is no longer the narrower of the two.
