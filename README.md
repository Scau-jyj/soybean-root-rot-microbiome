# Soybean root rot microbiome

Code, processed data, and figure source files for the manuscript on the bacterial
and fungal communities associated with soybean root rot and southern blight.

## Repository layout

Each figure is a self-contained module with its own `code/`, `data/`, `figures/`,
and `output/` folders. Scripts use paths relative to the module folder, so a
module can be run or moved independently.

| Module | Status | Contents |
|---|---|---|
| `Fig2/` | available | Community composition, diversity, and differential abundance of core ASVs at maturity |

Additional figure modules will be added as they are finalized.

## Running Fig. 2

Requires R 4.5.2 or later and the packages listed in `Fig2/README.md`.

```bash
cd Fig2
Rscript run_all.R
```

A full run takes about two minutes and regenerates the tables in `Fig2/output/`
and the panels in `Fig2/figures/`. Individual steps can be rerun separately, as
described in `Fig2/README.md`.

## Data

`Fig2/data/` contains the processed inputs needed to reproduce the analysis:
metadata, ASV tables, taxonomy assignments, alpha diversity, Bray-Curtis
distances, genus-level counts, core ASV lists, and LEfSe output. Raw amplicon
sequences are deposited under the accession number given in the manuscript.
