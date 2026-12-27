#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2G-2J  Differential abundance of core ASVs at maturity
#
#  One DESeq2 model is fitted per symptom category (G, B, BG) against Healthy
#  plants, separately for the root and the rhizosphere and for the bacterial
#  (16S) and fungal (ITS) core ASV sets. The six contrasts of a kingdom are
#  written to a single result table, so that every diseased group is compared
#  against Healthy within one file. Log2 fold changes are standardised so that
#  positive values denote enrichment in diseased plants, which is the direction
#  used throughout Fig. 2G-2J.
#
#  Input   data/16s_metadata.csv, data/its-metadata.csv
#          data/16s_ASV_table.csv, data/its_ASV_table.csv
#          data/16s_ASV_taxonomy.csv, data/its_ASV_taxonomy.csv
#          data/core/*.csv  (core ASV lists, root and rhizosphere)
#  Output  output/16s_deseq2_core_disease-healthy.csv
#          output/deseq2_its_core_disease-healthy.csv
#  Usage   Rscript code/fig2_deseq2_maturity.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
## Run this script from the project root (the folder that contains data/, code/
## and output/). Relative paths are used throughout so that the project can be
## moved or renamed without editing the code.
if (!exists("FIG2_ROOT")) {
  FIG2_ROOT <- "."
  if (!dir.exists(file.path(FIG2_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG2_ROOT <- ".."
    } else {
      stop("Run this script from the project root, or call it through run_all.R.",
           call. = FALSE)
    }
  }
}

suppressPackageStartupMessages({
  library(microeco)
  library(dplyr)
  library(stringr)
})

DIR_DATA <- file.path(FIG2_ROOT, "data")
DIR_OUT  <- file.path(FIG2_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

SEED <- 123
set.seed(SEED)

## ---- Analysis settings ------------------------------------------------------
FILTER_THRES <- 0.0001   # minimum relative abundance for a taxon to be tested
ALPHA        <- 0.05     # independent filtering threshold passed to DESeq2
P_ADJ_METHOD <- "fdr"    # Benjamini-Hochberg
PADJ_CUT     <- 0.05     # threshold used to label a contrast as significant
FC_CUT       <- 2        # on the log2 scale; 2 corresponds to a fourfold change
TAGS         <- c("G", "B", "BG")

## Rule set used to discard genus labels that are not real genus names.
BAD_GENUS   <- "uncultured|unidentified|unclassified|unknown|norank|metagenome|Ambiguous|bacteriap25|^g__|^NA$|^$"
KEEP_DIGIT  <- "^(Clostridium_sensu_stricto_[0-9]+|Subgroup_[0-9]+)$"
RANK_SUFFIX <- "ales$|ineae$|aceae$"   # order, subclass or family name in the genus slot

## ---- Input files per kingdom ------------------------------------------------
KINGDOMS <- list(
  `16S` = list(
    king      = "16S",
    detail    = "16s_deseq2_core_disease-healthy.csv",
    metadata  = "16s_metadata.csv",
    asv_table = "16s_ASV_table.csv",
    taxonomy  = "16s_ASV_taxonomy.csv",
    core_root  = file.path("core", "dadou16s_root_0.005core_ASV.csv"),
    core_rhizo = file.path("core", "dadou16s_0.005rhiz_core_ASV.csv")
  ),
  ITS = list(
    king      = "ITS",
    detail    = "deseq2_its_core_disease-healthy.csv",
    metadata  = "its-metadata.csv",
    asv_table = "its_ASV_table.csv",
    taxonomy  = "its_ASV_taxonomy.csv",
    core_root  = file.path("core", "dadou_its_root_0.005core_ASV.csv"),
    core_rhizo = file.path("core", "dadou_its_0.005rhiz_core_ASV.csv")
  )
)

## ---- Helpers ----------------------------------------------------------------
## Return the first column name present in a candidate set (case insensitive).
pick_col <- function(df, candidates, must = FALSE) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) {
    m <- match(tolower(candidates), tolower(names(df)))
    hit <- names(df)[m[!is.na(m)]]
  }
  if (length(hit) == 0) {
    if (must) {
      stop("Column not found: ", paste(candidates, collapse = ", "),
           "\nAvailable columns: ", paste(names(df), collapse = ", "),
           call. = FALSE)
    }
    return(NA_character_)
  }
  hit[1]
}

## Normalise a comparison label to the form <groupA>_vs_<groupB>.
norm_comp <- function(x) {
  x <- as.character(x)
  x <- gsub("\\s+vs\\.?\\s+", "_vs_", x, ignore.case = TRUE)
  x <- gsub("\\s*-\\s*", "_vs_", x)
  x <- gsub("\\s+", "_", x)
  trimws(x)
}

## Put Healthy first in every comparison and flip the sign of log2FC when the
## original contrast was run the other way round.
standardize_comp <- function(comp_norm_raw, lfc) {
  parts <- strsplit(comp_norm_raw, "_vs_", fixed = TRUE)[[1]]
  if (length(parts) == 2) {
    if (parts[1] == "Healthy") {
      return(list(comp = paste(parts, collapse = "_vs_"), lfc_adj = lfc, flipped = FALSE))
    }
    if (parts[2] == "Healthy") {
      return(list(comp = paste(parts[2], parts[1], sep = "_vs_"),
                  lfc_adj = -lfc, flipped = TRUE))
    }
  }
  list(comp = comp_norm_raw, lfc_adj = lfc, flipped = FALSE)
}

## Genus slot of a SILVA or UNITE lineage string.
parse_genus <- function(x) {
  g <- trimws(stringr::str_match(x, "g__([^;|]+)")[, 2])
  g[is.na(g) | g %in% c("", "NA", "unclassified")] <- NA
  g
}

## ---- One niche x one symptom category ---------------------------------------
run_deseq_contrast <- function(metadata, asvtab, tax, core_tbl,
                               niche_name, king, tag) {

  meta_sub <- subset(metadata,
                     niche == niche_name & period == "Maturity" &
                       type %in% c("Healthy", tag))
  meta_sub$type <- factor(meta_sub$type, levels = c("Healthy", tag))

  otu_sub <- asvtab[rownames(asvtab) %in% rownames(core_tbl),
                    colnames(asvtab) %in% rownames(meta_sub), drop = FALSE]
  tax_sub <- tax[rownames(tax) %in% rownames(core_tbl), , drop = FALSE]

  ds <- microtable$new(sample_table = meta_sub,
                       otu_table    = otu_sub,
                       tax_table    = tax_sub)
  ds$tidy_dataset()

  diff_res <- trans_diff$new(dataset = ds, method = "DESeq2", group = "type",
                             taxa_level = "ASV", filter_thres = FILTER_THRES,
                             alpha = ALPHA, p_adjust_method = P_ADJ_METHOD,
                             lefse_subgroup = NULL)

  res <- diff_res$res_diff
  padj_col <- pick_col(res, c("P.adj", "padj", "p_adjust", "pvalue_adj", "p_adj"), must = TRUE)
  p_col    <- pick_col(res, c("P.unadj", "Pvalue", "pvalue"), must = TRUE)
  lfc_col  <- pick_col(res, c("log2FoldChange", "log2fc", "log2_FC", "LFC"),  must = TRUE)

  res$Comparison_norm_raw <- norm_comp(res$Comparison)
  flip <- mapply(standardize_comp,
                 comp_norm_raw = res$Comparison_norm_raw,
                 lfc = res[[lfc_col]], SIMPLIFY = FALSE)
  res$Comparison_norm <- vapply(flip, `[[`, character(1), "comp")
  res$log2FC_adj      <- vapply(flip, `[[`, numeric(1), "lfc_adj")
  res$Flipped         <- vapply(flip, `[[`, logical(1), "flipped")

  ## The target contrast must be present after standardisation.
  target  <- paste0("Healthy_vs_", tag)
  res_std <- dplyr::filter(res, Comparison_norm == target)
  if (nrow(res_std) == 0) {
    stop("[", niche_name, " vs ", tag, "] contrast ", target, " not found; ",
         "available: ", paste(unique(res$Comparison_norm), collapse = ", "),
         call. = FALSE)
  }

  ## Positive log2FC = enriched in Healthy plants; negative = enriched in disease.
  res_std$DCB <- ifelse(is.na(res_std[[padj_col]]) | res_std[[padj_col]] >= PADJ_CUT, "NS",
                        ifelse(res_std$log2FC_adj > 0, "Up", "Down"))

  message(sprintf("  %-3s %-12s %-3s  tested = %d, significant = %d, flipped = %d",
                  king, niche_name, tag, nrow(res_std),
                  sum(res_std$DCB != "NS"), sum(res$Flipped, na.rm = TRUE)))

  ## Rows of the single per-kingdom result table. The full lineage name is kept
  ## here; the abbreviated names used in the figures are applied when the bar
  ## charts are drawn.
  genus <- parse_genus(res$Taxa)
  lfc   <- res[[lfc_col]]
  padj  <- res[[padj_col]]
  tibble::tibble(
    kingdom  = king,
    niche    = niche_name,
    contrast = target,
    tag      = tag,
    ASV_ID   = sub("\\|.*$", "", res$Taxa),
    baseMean = res$baseMean,
    log2FC   = lfc,            # positive = enriched in the diseased group
    lfcSE    = res$lfcSE,
    stat     = res$stat,
    p        = res[[p_col]],
    padj     = padj,
    Genus    = genus,
    direction   = dplyr::case_when(is.na(lfc) ~ NA_character_,
                                   lfc > 0    ~ paste0("diseased_", tag, "_enriched"),
                                   TRUE       ~ "healthy_enriched"),
    significant = !is.na(padj) & padj < PADJ_CUT & abs(lfc) > FC_CUT,
    genus_ok    = !is.na(genus) &
      !grepl(BAD_GENUS,   genus, ignore.case = TRUE) &
      (!grepl("[0-9]", genus) | grepl(KEEP_DIGIT, genus)) &
      !grepl(RANK_SUFFIX, genus)
  )
}

## ---- Run every kingdom ------------------------------------------------------
for (king in names(KINGDOMS)) {
  cfg <- KINGDOMS[[king]]
  message("DESeq2, ", king)

  metadata <- utils::read.csv(file.path(DIR_DATA, cfg$metadata), header = TRUE,
                              row.names = 1, check.names = FALSE)
  tax      <- utils::read.csv(file.path(DIR_DATA, cfg$taxonomy), header = TRUE,
                              row.names = 1, check.names = FALSE)
  asvtab   <- utils::read.csv(file.path(DIR_DATA, cfg$asv_table), header = TRUE,
                              row.names = 1, check.names = FALSE)
  core_root  <- utils::read.csv(file.path(DIR_DATA, cfg$core_root), header = TRUE,
                                row.names = 1, check.names = FALSE)
  core_rhizo <- utils::read.csv(file.path(DIR_DATA, cfg$core_rhizo), header = TRUE,
                                row.names = 1, check.names = FALSE)

  rows <- list()
  for (niche_name in c("Root", "Rhizosphere")) {
    core_tbl <- if (niche_name == "Root") core_root else core_rhizo
    for (tag in TAGS) {
      set.seed(SEED)
      rows[[length(rows) + 1]] <- run_deseq_contrast(metadata, asvtab, tax, core_tbl,
                                                     niche_name, king, tag)
    }
  }

  detail <- do.call(rbind, rows)
  utils::write.csv(detail, file.path(DIR_OUT, cfg$detail), row.names = FALSE)
  message("  ", cfg$detail, ": ", nrow(detail), " rows")
}

message("Done. Tables written to ", DIR_OUT)
