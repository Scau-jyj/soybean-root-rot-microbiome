#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2G-2J  Genus-level summary and stacked bar charts
#
#  Reads the per-kingdom DESeq2 result table produced by fig2_deseq2_maturity.R,
#  merges it with the LEfSe genus-level markers, and draws the horizontal stacked
#  bar charts of significant differential core ASVs (disease-enriched versus
#  healthy-enriched) for the bacterial (16S) and fungal (ITS) datasets. Each
#  symptom category is compared against Healthy within one combined panel.
#
#  A genus is counted once per direction, irrespective of how many symptom
#  comparisons it appears in, so that the bar length equals the number of
#  distinct core ASVs assigned to that genus.
#
#  Input   output/16s_deseq2_core_disease-healthy.csv
#          output/deseq2_its_core_disease-healthy.csv
#          data/lefse/<kingdom>/<niche>_matur_No_vs_<tag>_LDA2.significant.res
#  Output  output/deseq2_16score_disease-healthy_summary.csv
#          output/deseq2_its_core_disease-healthy_summary.csv
#          output/lefse_16smatur_genus_combined.csv
#          output/lefse_its_matur_genus_combined.csv
#          output/fig2_16S_genus_lefse_deseq2_master.csv
#          output/fig2_ITS_genus_lefse_deseq2_master.csv
#          figures/fig2_*genus_significant_ASV_bar*.pdf|png
#  Usage   Rscript code/fig2_lefse-deseq2_bar.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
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
  library(tidyverse)
  library(cowplot)
})

DIR_LEFSE <- file.path(FIG2_ROOT, "data", "lefse")
DIR_OUT   <- file.path(FIG2_ROOT, "output")
DIR_FIG   <- file.path(FIG2_ROOT, "figures")
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis settings ------------------------------------------------------
TAGS   <- c("G", "B", "BG")

COL_DIS <- "#E8DC6C"   # disease-enriched
COL_HEA <- "#B4DEA2"   # healthy-enriched

## Rule set used to discard genus labels that are not real genus names.
BAD_GENUS   <- "uncultured|unidentified|unclassified|unknown|norank|metagenome|Ambiguous|bacteriap25|^g__|^NA$|^$"
KEEP_DIGIT  <- "^(Clostridium_sensu_stricto_[0-9]+|Subgroup_[0-9]+)$"
RANK_SUFFIX <- "ales$|ineae$|aceae$"   # order, subclass or family name in the genus slot

## Long genus names: DESeq2 writes hyphens, LEfSe writes underscores.
SHORTEN_GENUS <- c(
  "Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium" = "ANPR group",
  "Allorhizobium_Neorhizobium_Pararhizobium_Rhizobium" = "ANPR group",
  "Burkholderia-Caballeronia-Paraburkholderia"         = "BCP group",
  "Burkholderia_Caballeronia_Paraburkholderia"         = "BCP group"
)
shorten_genus <- function(x) {
  ifelse(x %in% names(SHORTEN_GENUS), SHORTEN_GENUS[x], x)
}

## Shared theme: 6-7 pt sans, no legend, uniform black panel border.
ggtheme <- theme_bw(base_family = "sans") +
  theme(panel.grid       = element_blank(),
        strip.background = element_blank(),
        strip.text       = element_text(size = 6),
        axis.title       = element_text(size = 6),
        plot.title       = element_text(hjust = 0.5, size = 7, margin = margin(b = 1.5)),
        axis.text.y      = element_text(size = 6, face = "italic"),
        axis.text.x      = element_text(size = 6, colour = "black"),
        legend.position  = "none",
        panel.border     = element_rect(color = "black", fill = NA, linewidth = 0.4))

## ---- Configuration per kingdom ---------------------------------------------
KINGDOMS <- list(
  `16S` = list(
    king   = "16S",
    detail = "16s_deseq2_core_disease-healthy.csv",
    summary = "deseq2_16score_disease-healthy_summary.csv",
    lefse_out = "lefse_16smatur_genus_combined.csv",
    master = "fig2_16S_genus_lefse_deseq2_master.csv",
    lefse_dir = "16s"
  ),
  ITS = list(
    king   = "ITS",
    detail = "deseq2_its_core_disease-healthy.csv",
    summary = "deseq2_its_core_disease-healthy_summary.csv",
    lefse_out = "lefse_its_matur_genus_combined.csv",
    master = "fig2_ITS_genus_lefse_deseq2_master.csv",
    lefse_dir = "its"
  )
)

## ---- Helpers ----------------------------------------------------------------
## UTF-8 CSV with a byte order mark, so that Excel opens non-ASCII taxon names
## correctly. The file is written through an explicit binary connection, which
## keeps LF line endings and lets readr handle the numeric formatting.
write_csv_bom <- function(df, path) {
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  writeBin(as.raw(c(0xEF, 0xBB, 0xBF)), con)   # UTF-8 byte order mark
  readr::write_excel_csv(df, con, na = "", eol = "\n")
  invisible(path)
}

## Build the stacked bar input: one row per genus and niche.
build_bar <- function(sig, lefse_gen, tags, top_n = NULL) {
  d <- sig %>% dplyr::filter(tag %in% tags) %>%
    dplyr::distinct(niche, ASV_ID, Genus, dir2)
  cnt <- d %>%
    dplyr::group_by(niche, Genus, dir2) %>%
    dplyr::summarise(n = dplyr::n_distinct(ASV_ID), .groups = "drop") %>%
    tidyr::complete(niche, Genus, dir2 = c("Disease enriched", "Healthy enriched"),
                    fill = list(n = 0)) %>%
    tidyr::pivot_wider(names_from = dir2, values_from = n) %>%
    dplyr::mutate(total = `Disease enriched` + `Healthy enriched`)
  if (!is.null(top_n)) {
    cnt <- cnt %>%
      dplyr::group_by(niche) %>%
      dplyr::mutate(rk = dplyr::row_number(dplyr::desc(total))) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(Genus = ifelse(rk > top_n, "Others", Genus)) %>%
      dplyr::group_by(niche, Genus) %>%
      dplyr::summarise(`Disease enriched` = sum(`Disease enriched`),
                       `Healthy enriched`  = sum(`Healthy enriched`),
                       total = sum(total), .groups = "drop")
  }
  st <- lefse_gen %>% dplyr::filter(tag %in% tags) %>%
    dplyr::distinct(niche, Genus, LEfSe_sig)
  cnt %>%
    dplyr::left_join(st, by = c("niche", "Genus")) %>%
    dplyr::mutate(lab = paste0(Genus, ifelse(is.na(LEfSe_sig), "", "*")),
                  xf  = paste(niche, lab)) %>%
    dplyr::group_by(niche) %>%
    ## Genus breaks ties in the bar order. dplyr sorts character vectors in the C
    ## locale, so the order of the bars no longer depends on the collation of the
    ## session, which would otherwise reorder genera with equal ASV counts.
    dplyr::arrange(dplyr::desc(Genus == "Others"), total, Genus, .by_group = TRUE) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(xf = factor(xf, levels = unique(xf)))
}

plot_bar <- function(sig, lefse_gen, tags, niche_sel,
                     title = NULL, top_n = NULL) {
  cnt <- build_bar(sig, lefse_gen, tags, top_n = top_n) %>%
    dplyr::filter(niche == niche_sel)
  pd <- cnt %>%
    dplyr::select(niche, xf, `Disease enriched`, `Healthy enriched`) %>%
    tidyr::pivot_longer(-c(niche, xf), names_to = "Group", values_to = "n") %>%
    dplyr::filter(n > 0) %>%
    dplyr::mutate(Group = factor(Group, levels = c("Disease enriched", "Healthy enriched")))
  ggplot(pd, aes(x = n, y = xf, fill = Group)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = c("Disease enriched" = COL_DIS,
                                 "Healthy enriched" = COL_HEA),
                      labels = c("Disease-enriched", "Healthy-enriched"), name = NULL) +
    scale_y_discrete(labels = function(l) stringr::str_remove(l, "^[^ ]+ ")) +
    labs(x = "Significant differential core ASVs", y = NULL, title = title) +
    ggtheme
}

save_bar <- function(p, stem, width, height) {
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = width, height = height, units = "cm")
  ## cairo is used explicitly because the default ragg device cannot write to
  ## paths that contain non-ASCII characters.
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = width, height = height, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")
}

## ---- One kingdom ------------------------------------------------------------
process_kingdom <- function(cfg) {
  message("Genus summary, ", cfg$king)

  ## 1) DESeq2 result table: six contrasts in one file per kingdom
  detail <- utils::read.csv(file.path(DIR_OUT, cfg$detail), check.names = FALSE)
  missing_tags <- setdiff(TAGS, unique(detail$tag))
  if (length(missing_tags) > 0) {
    stop("Contrasts missing from ", cfg$detail, ": ",
         paste(missing_tags, collapse = ", "), call. = FALSE)
  }

  ## 2) Per-contrast count summary
  summary_tab <- detail %>%
    dplyr::group_by(kingdom, niche, contrast) %>%
    dplyr::summarise(
      n_tested           = dplyr::n(),
      n_significant      = sum(significant),
      n_healthy_enriched = sum(significant & direction == "healthy_enriched"),
      .groups = "drop"
    ) %>%
    dplyr::mutate(n_disease_enriched = n_significant - n_healthy_enriched) %>%
    dplyr::arrange(kingdom, niche, contrast)

  utils::write.csv(summary_tab, file.path(DIR_OUT, cfg$summary), row.names = FALSE)
  print(summary_tab)

  ## 3) LEfSe markers: six .res files, five tab-separated columns
  NIC_FILE <- c(Root = "root", Rhizosphere = "rhizo")
  lefse_all <- purrr::map_dfr(names(NIC_FILE), function(nic) {
    purrr::map_dfr(TAGS, function(tag) {
      f <- file.path(DIR_LEFSE, cfg$lefse_dir,
                     sprintf("%s_matur_No_vs_%s_LDA2.significant.res", NIC_FILE[[nic]], tag))
      if (!file.exists(f)) stop("Missing LEfSe result: ", f, call. = FALSE)
      d <- utils::read.delim(f, header = FALSE, sep = "\t", check.names = FALSE,
                             colClasses = "character", na.strings = c("", "-"),
                             col.names = c("Taxon", "MaxMean", "Lefse_group", "LDA", "Pvalue"))
      dplyr::mutate(d, niche = nic, tag = tag)
    })
  })

  lefse_gen <- lefse_all %>%
    dplyr::mutate(LDA    = suppressWarnings(as.numeric(LDA)),
                  Pvalue = suppressWarnings(as.numeric(Pvalue)),
                  lefse_sig = !is.na(Lefse_group) & !is.na(LDA),
                  ## Genus_raw keeps the lineage name as written by LEfSe; Genus
                  ## carries the abbreviated form used in the figures.
                  Genus_raw = trimws(stringr::str_match(Taxon, "(?:^|\\.)g__([^.;]+)")[, 2]),
                  Genus_raw = ifelse(is.na(Genus_raw) | Genus_raw == "", NA, Genus_raw),
                  Genus_raw = ifelse(!is.na(Genus_raw) &
                                       grepl(BAD_GENUS, Genus_raw, ignore.case = TRUE),
                                     NA, Genus_raw),
                  Genus  = shorten_genus(Genus_raw),
                  genus_ok = !is.na(Genus) &
                    (!grepl("[0-9]", Genus) | grepl(KEEP_DIGIT, Genus)) &
                    !grepl(RANK_SUFFIX, Genus),
                  LEfSe_direction = ifelse(Lefse_group == "No", "healthy_enriched",
                                           paste0("diseased_", Lefse_group, "_enriched"))
    ) %>%
    dplyr::filter(lefse_sig, genus_ok) %>%
    dplyr::group_by(niche, tag, Genus_raw) %>%
    dplyr::slice_max(LDA, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    dplyr::select(niche, tag, Genus, Genus_raw, LEfSe_group = Lefse_group,
                  LEfSe_direction, LEfSe_LDA = LDA, LEfSe_P = Pvalue) %>%
    dplyr::mutate(LEfSe_sig = TRUE)

  ## The table keeps the full lineage names, matching the LEfSe output.
  utils::write.csv(lefse_gen %>%
                     dplyr::mutate(Genus = Genus_raw) %>%
                     dplyr::select(-Genus_raw),
                   file.path(DIR_OUT, cfg$lefse_out), row.names = FALSE)

  ## 4) Genus-level master table, restricted to genera with significant ASVs.
  ##    Long lineage names are abbreviated here so that they match the axis
  ##    labels in Fig. 2G-2J.
  sig <- detail %>%
    dplyr::filter(significant, genus_ok, !is.na(direction)) %>%
    dplyr::mutate(Genus = shorten_genus(Genus),
                  dir2  = dplyr::if_else(direction == "healthy_enriched",
                                         "Healthy enriched", "Disease enriched"))

  des_gen <- sig %>%
    dplyr::group_by(niche, tag, Genus) %>%
    dplyr::summarise(ASV_number       = dplyr::n_distinct(ASV_ID),
                     ASVs             = paste(sort(unique(ASV_ID)), collapse = ";"),
                     mean_log2FC      = mean(log2FC),
                     min_P.adj        = min(padj),
                     DESeq2_direction = paste(sort(unique(dir2)), collapse = ";"),
                     .groups = "drop")

  master <- des_gen %>%
    dplyr::left_join(dplyr::select(lefse_gen, -Genus_raw),
                     by = c("niche", "tag", "Genus")) %>%
    dplyr::mutate(tag = factor(tag, levels = TAGS)) %>%
    dplyr::arrange(niche, tag, dplyr::desc(ASV_number), Genus)

  write_csv_bom(master, file.path(DIR_OUT, cfg$master))
  message("  master rows: ", nrow(master))

  ## 5) Bar charts, one per niche. Each panel pools the three symptom
  ##    categories, so that every diseased group is compared against Healthy on
  ##    one axis. The full genus set is left to the master table; the panels
  ##    show the ten genera with the most differential core ASVs (Fig. 2G-2J).
  p_all_top_r <- plot_bar(sig, lefse_gen, TAGS, "Root",
                          title = "Healthy vs Disease (Root)", top_n = 10)
  p_all_top_rh <- plot_bar(sig, lefse_gen, TAGS, "Rhizosphere",
                           title = "Healthy vs Disease (Rhizosphere)", top_n = 10)

  save_bar(p_all_top_r,  paste0("fig2_", cfg$king, "_genus_significant_ASV_bar_top_Root"),  8, 4.7)
  save_bar(p_all_top_rh, paste0("fig2_", cfg$king, "_genus_significant_ASV_bar_top_Rhizosphere"), 8, 4.7)

  ggsave(file.path(DIR_FIG, paste0("fig2_", cfg$king, "_legend_Disease-Healthy.png")),
         cowplot::ggdraw(cowplot::get_legend(p_all_top_r + theme(legend.position = "bottom"))),
         width = 7, height = 1.0, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")

  invisible(list(detail = detail, lefse = lefse_gen, master = master))
}

## ---- Run every kingdom ------------------------------------------------------
results <- lapply(KINGDOMS, process_kingdom)
message("Done. Tables in ", DIR_OUT, ", figures in ", DIR_FIG)
