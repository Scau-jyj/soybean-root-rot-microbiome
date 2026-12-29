#!/usr/bin/env Rscript
# =============================================================================
#  Figure S5, method 2: stage-wise differential ASVs within the core ASVs
#
#  Method 2 is the core-ASV DESeq2 screen of Fig. 3 (fig3_period_deseq2.R):
#  within each of the two compartments and each of the three developmental
#  stages, healthy plants are compared with root-rot (G) plants on the core
#  ASVs of that compartment. The released Fig. 3 master table
#  (data/fig3_16S_sig_ASV_master.csv) holds every ASV below the adjusted P
#  threshold of 0.05 in every stage x compartment comparison, in both
#  directions, with log2FC standardised so that positive values denote
#  enrichment in healthy plants.
#
#  Here the master table is restricted to padj < 0.05 and |log2FC| > 2 and the
#  hits are merged across the six comparisons into one ASV list. 125 ASV x
#  stage x compartment results pass the filter and correspond to 114 distinct
#  ASVs.
#
#  Input   data/fig3_16S_sig_ASV_master.csv  Fig. 3 stage-wise DESeq2 results
#          data/16s_ASV_taxonomy.csv         taxonomy of the 16S ASVs
#  Output  data/method2_114.csv              one row per differential ASV
#          output/figS5_method2_hits.csv     every ASV x comparison hit
#  Usage   Rscript code/figS5_method2_core_stage.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIG6_ROOT")) {
  FIG6_ROOT <- "."
  if (!dir.exists(file.path(FIG6_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG6_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG6_ROOT, "data")
DIR_OUT  <- file.path(FIG6_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

P_CUT   <- 0.05   # adjusted P
LFC_CUT <- 2      # |log2FC| > 2, both directions

strip_tax <- function(v) {
  v <- as.character(v)
  v[is.na(v)] <- ""
  v <- trimws(sub("^\\s*[a-z]__\\s*", "", v))
  v[v %in% c("uncultured", "unclassified", "unknown", "uncultured_bacterium",
             "uncultured_fungus")] <- ""
  v
}

## ---- The Fig. 3 stage-wise screen -------------------------------------------
hits <- read.csv(file.path(DIR_DATA, "fig3_16S_sig_ASV_master.csv"),
                 stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(all(c("kingdom", "niche", "period", "dir2", "ASV_ID", "Genus",
                "log2FC", "P.adj", "baseMean") %in% names(hits)))
cat("Fig. 3 master rows (padj < 0.05):", nrow(hits), "\n")

hits <- hits[hits$kingdom == "16s" & !is.na(hits$P.adj) &
               hits$P.adj < P_CUT & abs(hits$log2FC) > LFC_CUT, ]
stopifnot(!anyDuplicated(hits[, c("ASV_ID", "niche", "period")]))
cat("after padj < 0.05 and |log2FC| > 2:", nrow(hits), "hits,",
    length(unique(hits$ASV_ID)), "distinct ASVs\n")

## ---- Taxonomy ----------------------------------------------------------------
tax <- read.csv(file.path(DIR_DATA, "16s_ASV_taxonomy.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)
tid <- match(hits$ASV_ID, tax$ASV_ID)
if (anyNA(tid)) stop("ASVs without taxonomy: ",
                     paste(hits$ASV_ID[is.na(tid)], collapse = ", "), call. = FALSE)
for (cl in c("Phylum", "Family", "Genus")) hits[[cl]] <- strip_tax(tax[[cl]][tid])

## ---- Order and write the long hit table --------------------------------------
NICHE_ORDER  <- c("Root", "Rhizosphere")
PERIOD_ORDER <- c("Seedling", "Podding", "Maturity")
hits <- hits[order(match(hits$niche, NICHE_ORDER),
                   match(hits$period, PERIOD_ORDER),
                   as.integer(sub("^ASV_", "", hits$ASV_ID))), ]

hit_out <- data.frame(
  ASV       = hits$ASV_ID,
  niche     = hits$niche,
  period    = hits$period,
  direction = hits$dir2,
  log2FC    = hits$log2FC,
  P.adj     = hits$P.adj,
  baseMean  = hits$baseMean,
  Phylum    = hits$Phylum,
  Family    = hits$Family,
  Genus     = hits$Genus,
  stringsAsFactors = FALSE)
write.csv(hit_out, file.path(DIR_OUT, "figS5_method2_hits.csv"), row.names = FALSE)
cat("[out] output/figS5_method2_hits.csv  rows:", nrow(hit_out), "\n")

## ---- Merge the hits into one list per ASV -----------------------------------
ord_niche  <- function(x) NICHE_ORDER[NICHE_ORDER %in% x]
ord_period <- function(x) PERIOD_ORDER[PERIOD_ORDER %in% x]

agg <- do.call(rbind, lapply(split(hit_out, hit_out$ASV), function(d) {
  dirs <- c("G enriched", "Healthy enriched")
  dirs <- dirs[dirs %in% d$direction]
  data.frame(
    ASV            = d$ASV[1],
    n_comparisons  = nrow(d),
    periods        = paste(ord_period(d$period), collapse = ","),
    niches         = paste(ord_niche(d$niche), collapse = ","),
    directions     = paste(dirs, collapse = ","),
    max_abs_log2FC = max(abs(d$log2FC)),
    min_padj       = min(d$P.adj),
    Root           = any(d$niche == "Root"),
    Rhizosphere    = any(d$niche == "Rhizosphere"),
    Phylum         = d$Phylum[1],
    Family         = d$Family[1],
    Genus          = d$Genus[1],
    criteria       = "core ASVs; DESeq2 Healthy vs G within each stage x compartment; padj<0.05 & |log2FC|>2",
    stringsAsFactors = FALSE)
}))
agg <- agg[order(as.integer(sub("^ASV_", "", agg$ASV))), ]
rownames(agg) <- NULL

stopifnot(nrow(agg) == 114, sum(agg$n_comparisons) == 125)
write.csv(agg, file.path(DIR_DATA, "method2_114.csv"), row.names = FALSE)
cat("[out] data/method2_114.csv  rows:", nrow(agg), "\n")
