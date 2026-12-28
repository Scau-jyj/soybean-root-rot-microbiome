#!/usr/bin/env Rscript
# =============================================================================
#  Figure 3I-3J  Stage-wise differential abundance between healthy and root-rot
#
#  DESeq2 within the core ASV universe, run separately for each developmental
#  stage and compartment, comparing healthy and root-rot plants. Panels I and J
#  count the ASVs that pass the significance threshold in each direction; the
#  complete list behind the bars, and its genus-level summary, are written as
#  tables.
#
#  A core ASV is called significant at Benjamini-Hochberg adjusted P < 0.05 and
#  is counted in the panels when |log2 fold change| >= 1, that is a twofold
#  change in either direction. The tables keep every ASV that passes the
#  adjusted P threshold, so the counts in the panels are a subset of the tables;
#  the LFC_pass column marks the subset that the panels count.
#
#  Input   data/<kingdom>_metadata.csv or its-metadata.csv
#          data/<kingdom>_ASV_table.csv, data/<kingdom>_ASV_taxonomy.csv
#          data/dadou<kingdom>_{root,0.005rhiz}_core_ASV.csv
#  Output  output/fig3_16S_sig_ASV_master.csv, output/fig3_ITS_sig_ASV_master.csv
#          output/fig3_16S_sig_genus_summary.csv
#          output/fig3_ITS_sig_genus_summary.csv
#          figures/fig3_16S_dircount_bar_LFC2.pdf|png
#          figures/fig3_ITS_dircount_bar_LFC2.pdf|png
#  Usage   Rscript code/fig3_period_deseq2.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIG3_ROOT")) {
  FIG3_ROOT <- "."
  if (!dir.exists(file.path(FIG3_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG3_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG3_ROOT, "data")
DIR_OUT  <- file.path(FIG3_ROOT, "output")
DIR_FIG  <- file.path(FIG3_ROOT, "figures")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(microeco)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

## ---- Analysis settings ------------------------------------------------------
SEED        <- 123
P_CUT       <- 0.05        # on the Benjamini-Hochberg adjusted P
LFC_CUT     <- 1           # |log2FC| >= 1, a twofold change
FILTER_THRES <- 0.0001
PERIODS     <- c("Seedling", "Podding", "Maturity")
NICHE_ORDER <- c("Root", "Rhizosphere")
## The stage-wise tables are stacked in the order the original per-contrast files
## were read, which only matters for ASVs that tie on log2 fold change.
PERIOD_READ <- c("Maturity", "Podding", "Seedling")

COL_DIR <- c("Healthy enriched" = "#B4DEA2", "G enriched" = "#F7BF6C")
BAR_W <- 8
BAR_H <- 6

## ---- Helpers ----------------------------------------------------------------
## The taxonomy table carries the lineage in seven rank columns; microtable wants
## plain data frames without stray white space.
tidy_tax <- function(tax) {
  tx <- tax[, c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")]
  tx[] <- lapply(tx, trimws)
  tx
}

## microeco names the adjusted P column differently across versions, and the
## column has to be found rather than assumed.
pick_col <- function(df, candidates, must = FALSE) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) {
    m <- match(tolower(candidates), tolower(names(df)))
    hit <- names(df)[m[!is.na(m)]]
  }
  if (length(hit) == 0) {
    if (must) stop("None of these columns is present: ",
                   paste(candidates, collapse = ", "),
                   "\nFound: ", paste(names(df), collapse = ", "), call. = FALSE)
    return(NA_character_)
  }
  hit[1]
}

## microeco reports the contrast in the direction it fitted it, as
## "G - Healthy". Everything is turned round to Healthy vs G so that a positive
## log2 fold change always means enrichment in healthy plants.
standardize_direction <- function(res, lfc_col, padj_col) {
  norm <- gsub("\\s+vs\\.?\\s+", "_vs_", res$Comparison, ignore.case = TRUE)
  norm <- gsub("\\s*-\\s*", "_vs_", norm)
  norm <- trimws(gsub("\\s+", "_", norm))

  parts  <- strsplit(norm, "_vs_", fixed = TRUE)
  first  <- vapply(parts, `[`, character(1), 1)
  second <- vapply(parts, function(p) if (length(p) > 1) p[2] else NA_character_,
                   character(1))
  flipped <- !is.na(second) & second == "Healthy"
  list(log2FC = ifelse(flipped, -res[[lfc_col]], res[[lfc_col]]),
       flipped = flipped,
       comp    = ifelse(flipped, paste(second, first, sep = "_vs_"),
                        paste(first, second, sep = "_vs_")))
}

## One DESeq2 fit for a kingdom x compartment x stage, restricted to the core
## ASVs of that compartment. Returns the fitted contrast in the standard
## direction, with the direction call appended.
fit_period <- function(cfg, niche, period) {
  ## Base subsetting is used on purpose: inside subset() the argument names would
  ## be looked up in the data frame first, so `period == period` would compare the
  ## column with itself and quietly keep every stage.
  ni <- niche
  pe <- period
  keep <- cfg$meta$niche == ni & cfg$meta$period == pe &
    cfg$meta$type %in% c("Healthy", "G")
  meta_sub <- cfg$meta[keep, , drop = FALSE]
  meta_sub$type <- factor(meta_sub$type, levels = c("Healthy", "G"))

  core <- if (niche == "Root") cfg$core_root else cfg$core_rhizo

  otu_sub <- cfg$asvtab[rownames(cfg$asvtab) %in% rownames(core),
                        colnames(cfg$asvtab) %in% rownames(meta_sub), drop = FALSE]
  tax_sub <- cfg$tax[rownames(cfg$tax) %in% rownames(core), , drop = FALSE]

  ds <- microtable$new(sample_table = meta_sub,
                       otu_table    = otu_sub,
                       tax_table    = tax_sub)
  ds$tidy_dataset()

  diff_res <- trans_diff$new(dataset = ds, method = "DESeq2", group = "type",
                             taxa_level = "ASV", filter_thres = FILTER_THRES,
                             alpha = P_CUT, p_adjust_method = "fdr",
                             lefse_subgroup = NULL, sfType = cfg$sf_type)

  res <- diff_res$res_diff
  padj_col <- pick_col(res, c("P.adj", "padj", "p_adjust", "pvalue_adj", "p_adj"),
                       must = TRUE)
  lfc_col  <- pick_col(res, c("log2FoldChange", "log2fc", "log2_FC", "LFC"),
                       must = TRUE)

  dir <- standardize_direction(res, lfc_col, padj_col)
  res$Comparison_norm <- dir$comp
  res$log2FC_adj <- dir$log2FC
  res$Flipped    <- dir$flipped
  res$DCB <- ifelse(is.na(res[[padj_col]]) | res[[padj_col]] >= P_CUT, "NS",
                    ifelse(res$log2FC_adj > 0, "Up", "Down"))

  ## Every contrast has to be present in both directions; a silent drop here
  ## would quietly empty a bar.
  target <- "Healthy_vs_G"
  std <- dplyr::filter(res, Comparison_norm == target)
  if (nrow(std) == 0) {
    stop("No ", target, " contrast for ", cfg$tag, " ", niche, " ", period,
         "; found: ", paste(unique(res$Comparison_norm), collapse = ", "),
         call. = FALSE)
  }
  list(all = res, std = std, padj_col = padj_col)
}

## ---- Kingdom configuration --------------------------------------------------
## sfType differs between the two datasets: the fungal table is sparse enough at
## this depth that the poscounts estimator is used instead of the ratio one.
KINGDOMS <- list(
  `16S` = list(
    tag        = "16S",
    meta       = utils::read.csv(file.path(DIR_DATA, "16s_metadata.csv"),
                                 row.names = 1, check.names = FALSE),
    asvtab     = utils::read.csv(file.path(DIR_DATA, "16s_ASV_table.csv"),
                                 row.names = 1, check.names = FALSE),
    tax        = tidy_tax(utils::read.csv(file.path(DIR_DATA, "16s_ASV_taxonomy.csv"),
                                          row.names = 1, check.names = FALSE)),
    core_root  = utils::read.csv(file.path(DIR_DATA, "dadou16s_root_0.005core_ASV.csv"),
                                 row.names = 1, check.names = FALSE),
    core_rhizo = utils::read.csv(file.path(DIR_DATA, "dadou16s_0.005rhiz_core_ASV.csv"),
                                 row.names = 1, check.names = FALSE),
    sf_type    = "ratio",
    label      = "Bacteria"
  ),
  ITS = list(
    tag        = "ITS",
    meta       = utils::read.csv(file.path(DIR_DATA, "its-metadata.csv"),
                                 row.names = 1, check.names = FALSE),
    asvtab     = utils::read.csv(file.path(DIR_DATA, "its_ASV_table.csv"),
                                 row.names = 1, check.names = FALSE),
    tax        = tidy_tax(utils::read.csv(file.path(DIR_DATA, "its_ASV_taxonomy.csv"),
                                          row.names = 1, check.names = FALSE)),
    core_root  = utils::read.csv(file.path(DIR_DATA, "dadou_its_root_0.005core_ASV.csv"),
                                 row.names = 1, check.names = FALSE),
    core_rhizo = utils::read.csv(file.path(DIR_DATA, "dadou_its_0.005rhiz_core_ASV.csv"),
                                 row.names = 1, check.names = FALSE),
    sf_type    = "poscounts",
    label      = "Fungus"
  )
)

## ---- Collect the significant ASVs -------------------------------------------
## The six contrasts of one kingdom are stacked into a single table, so that the
## pan-kingdom comparisons of Fig. 2 and the stage-wise ones of Fig. 3 stay
## separate objects rather than one long mixed table.
collect_sig <- function(cfg) {
  genus_map <- {
    tx <- utils::read.csv(file.path(DIR_DATA,
                                    ifelse(cfg$tag == "16S", "16s_ASV_taxonomy.csv",
                                           "its_ASV_taxonomy.csv")),
                          row.names = 1, check.names = FALSE)
    stats::setNames(trimws(tx$Genus), rownames(tx))
  }

  detail <- purrr::map_dfr(NICHE_ORDER, function(nic) {
    purrr::map_dfr(PERIOD_READ, function(per) {
      fit <- fit_period(cfg, nic, per)
      d <- fit$std
      tibble::tibble(
        kingdom  = tolower(cfg$tag),
        niche    = nic,
        period   = per,
        ASV_ID   = stringr::str_extract(d$Taxa, "ASV_[0-9]+"),
        baseMean = d$baseMean,
        log2FC   = d$log2FC_adj,
        P.adj    = d[[fit$padj_col]],
        DCB      = d$DCB
      )
    })
  }) %>%
    dplyr::filter(DCB != "NS") %>%
    dplyr::mutate(
      Genus  = unname(genus_map[ASV_ID]),
      Genus  = ifelse(is.na(Genus) | Genus %in% c("", "NA"), "Unclassified", Genus),
      Genus  = sub("^g__", "", Genus),
      dir2   = ifelse(DCB == "Up", "Healthy enriched", "G enriched"),
      period = factor(period, levels = PERIODS),
      dir2   = factor(dir2, levels = c("Healthy enriched", "G enriched")),
      LFC_pass = abs(log2FC) >= LFC_CUT
    ) %>%
    ## niche stays a character so that the table is ordered in the C locale
    dplyr::arrange(niche, period, dir2, dplyr::desc(log2FC))

  ## LFC_pass is kept in memory for the panels but is not written, so that the
  ## tables keep the columns they had when the manuscript was prepared.
  utils::write.csv(
    dplyr::select(detail, kingdom, niche, period, dir2, ASV_ID, Genus,
                  log2FC, P.adj, baseMean),
    file.path(DIR_OUT, paste0("fig3_", cfg$tag, "_sig_ASV_master.csv")),
    row.names = FALSE)

  genus_sum <- detail %>%
    dplyr::group_by(niche, period, dir2, Genus) %>%
    dplyr::summarise(n_ASV       = dplyr::n_distinct(ASV_ID),
                     ASVs        = paste(sort(unique(ASV_ID)), collapse = ";"),
                     mean_log2FC = mean(log2FC),
                     min_P.adj   = min(P.adj),
                     .groups = "drop") %>%
    dplyr::arrange(niche, period, dir2, dplyr::desc(n_ASV), Genus)

  utils::write.csv(genus_sum,
                   file.path(DIR_OUT, paste0("fig3_", cfg$tag, "_sig_genus_summary.csv")),
                   row.names = FALSE)

  message(cfg$tag, ": ", nrow(detail), " significant ASVs, ",
          sum(detail$LFC_pass), " of them past |log2FC| >= ", LFC_CUT,
          "; ", nrow(genus_sum), " genus rows")
  list(detail = detail, genus_sum = genus_sum)
}

## ---- Panels I-J -------------------------------------------------------------
## Bars are the number of ASVs per stage and direction, one facet per
## compartment. Zero counts are kept so that a group with no significant ASV
## still shows an empty slot rather than disappearing.
plot_dircount <- function(detail, label) {
  cnt <- detail %>%
    dplyr::mutate(niche = factor(niche, levels = NICHE_ORDER)) %>%
    dplyr::count(niche, period, dir2, LFC_pass, .drop = FALSE) %>%
    dplyr::filter(LFC_pass) %>%
    dplyr::select(niche, period, dir2, n) %>%
    tidyr::complete(niche, period, dir2, fill = list(n = 0L))

  ggplot(cnt, aes(x = period, y = n, fill = dir2)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7,
             colour = "black", linewidth = 0.5) +
    geom_text(aes(label = n), position = position_dodge(width = 0.8),
              vjust = -0.55, size = 2.4, family = "sans") +
    facet_wrap(~ niche, nrow = 1) +
    scale_fill_manual(values = COL_DIR, name = NULL) +
    labs(x = NULL, y = "Number of significant ASVs", title = label) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    theme_bw(base_family = "sans") +
    theme(plot.title       = element_text(size = 10, hjust = 0.5),
          strip.text       = element_text(size = 10),
          strip.background = element_blank(),
          panel.grid       = element_blank(),
          axis.text        = element_text(size = 10, colour = "black"),
          axis.text.x      = element_text(size = 10, angle = 45, hjust = 1),
          axis.title.y     = element_text(size = 10),
          legend.position  = "bottom",
          legend.text      = element_text(size = 6),
          legend.key.size  = unit(0.3, "cm"),
          legend.margin    = margin(0, 0, 0, 0),
          legend.box.margin = margin(t = -4),
          panel.border     = element_rect(linewidth = 0.5, colour = "black"))
}

save_bar <- function(p, stem) {
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = BAR_W, height = BAR_H, units = "cm")
  ## cairo is used explicitly: the default ragg device cannot write to paths that
  ## contain non-ASCII characters.
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = BAR_W, height = BAR_H, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")
}

set.seed(SEED)
results <- lapply(KINGDOMS, collect_sig)
for (k in names(KINGDOMS)) {
  save_bar(plot_dircount(results[[k]]$detail, KINGDOMS[[k]]$label),
           paste0("fig3_", KINGDOMS[[k]]$tag, "_dircount_bar_LFC2"))
}

message("Done. Tables in ", DIR_OUT, ", panels in ", DIR_FIG)
