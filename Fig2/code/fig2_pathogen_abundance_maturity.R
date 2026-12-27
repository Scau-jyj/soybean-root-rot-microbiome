#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2A-2B  Relative abundance of Fusarium and Athelia at maturity
#
#  Boxplots of the relative abundance of the two pathogens by symptom category
#  and niche at maturity, with Kruskal-Wallis letter groupings (Benjamini-
#  Hochberg adjusted) computed separately within the root and the rhizosphere.
#
#  Input   data/its-metadata.csv
#          data/its_level-6.csv  (genus-level counts)
#  Output  figures/fig2_Fusarium-maturity-type.pdf|png
#          figures/fig2_Athelia-maturity-type.pdf|png
#          output/F2_pathogen_abundance_maturity.csv
#  Usage   Rscript code/fig2_pathogen_abundance_maturity.R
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
  library(ggplot2)
  library(agricolae)
  library(dplyr)
  library(tibble)
})

DIR_DATA <- file.path(FIG2_ROOT, "data")
DIR_OUT  <- file.path(FIG2_ROOT, "output")
DIR_FIG  <- file.path(FIG2_ROOT, "figures")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis settings ------------------------------------------------------
SEED        <- 123   # fixes the horizontal offset of the jittered points
PATHOGENS  <- c("Fusarium", "Athelia")
NICHE_ORDER <- c("Root", "Rhizosphere")
TYPE_ORDER  <- c("Healthy", "B", "G", "BG")
COL_TYPE <- c(Healthy = "#B4DEA2", B = "#FEC0C1", G = "#F7BF6C", BG = "#63ADEE")

## ---- Metadata and genus-level relative abundance ----------------------------
metadata <- utils::read.csv(file.path(DIR_DATA, "its-metadata.csv"),
                            header = TRUE, row.names = 1) %>%
  dplyr::mutate(
    SampleID = rownames(.),
    period   = factor(period, levels = c("Seedling", "Podding", "Maturity")),
    niche    = factor(niche,  levels = NICHE_ORDER),
    disease  = factor(disease, levels = c("No", "Yes")),
    type     = factor(type,    levels = TYPE_ORDER)
  )

genes <- utils::read.csv(file.path(DIR_DATA, "its_level-6.csv"), header = TRUE,
                         row.names = 1, check.names = FALSE)
## The last five columns hold taxonomic ranks without genus counts.
genes <- genes[, 1:(ncol(genes) - 5)]
names(genes) <- gsub(".*g__", "", names(genes))

genes_rel <- genes / rowSums(genes)
genes_rel <- genes_rel[rownames(genes_rel) %in% metadata$SampleID, ]

genus_df <- genes_rel[, PATHOGENS, drop = FALSE] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("SampleID")

genus_df <- merge(genus_df, metadata, by = "SampleID")

## ---- Maturity samples -------------------------------------------------------
genes_maty <- genus_df %>%
  dplyr::filter(period == "Maturity") %>%
  droplevels()

utils::write.csv(genes_maty, file.path(DIR_OUT, "F2_pathogen_abundance_maturity.csv"))

## ---- Theme ------------------------------------------------------------------
ggtheme <- theme_bw(base_family = "sans") +
  theme(
    plot.title        = element_text(hjust = 0.5, size = 8,
                                     margin = margin(b = -6, unit = "pt")),
    plot.tag          = element_text(size = 8),
    axis.title.y      = element_text(size = 7),
    axis.text         = element_text(size = 7, colour = "black"),
    axis.text.x       = element_text(size = 7),
    strip.text        = element_text(size = 7),
    strip.background  = element_blank(),
    legend.position   = "none",
    panel.background  = element_rect(fill = "white", colour = NA),
    panel.grid        = element_blank(),
    panel.border      = element_rect(colour = "black", linewidth = 0.4)
  )

## ---- Helpers ----------------------------------------------------------------
prep <- function(df, gene_name) {
  df %>%
    dplyr::transmute(
      niche = factor(as.character(niche), levels = NICHE_ORDER),
      type  = factor(as.character(type),  levels = TYPE_ORDER),
      value = as.numeric(.data[[gene_name]])
    ) %>%
    dplyr::filter(!is.na(niche), !is.na(type), !is.na(value))
}

## Kruskal-Wallis letters per niche, with the label placed above each box.
make_lab <- function(d0, kw_root, kw_rhizo) {
  res <- rbind(
    data.frame(niche  = "Root",
               type   = as.character(rownames(kw_root$groups)),
               letter = trimws(kw_root$groups$groups),
               stringsAsFactors = FALSE),
    data.frame(niche  = "Rhizosphere",
               type   = as.character(rownames(kw_rhizo$groups)),
               letter = trimws(kw_rhizo$groups$groups),
               stringsAsFactors = FALSE)
  )
  out <- d0 %>%
    dplyr::group_by(niche, type) %>%
    dplyr::summarise(vmax = max(value, na.rm = TRUE), .groups = "drop") %>%
    as.data.frame()
  out <- merge(out, res, by = c("niche", "type"), all.x = TRUE)
  out %>%
    dplyr::group_by(niche) %>%
    dplyr::mutate(y_pos = vmax + 0.12 * max(vmax, na.rm = TRUE)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(niche = factor(niche, levels = NICHE_ORDER),
                  type  = factor(type,  levels = TYPE_ORDER))
}

plot_gene_type <- function(df, gene_name, lab) {
  d0 <- prep(df, gene_name)
  ggplot(d0, aes(x = type, y = value, fill = type)) +
    geom_boxplot(outlier.shape = NA, width = 0.65, linewidth = 0.3,
                 colour = "black") +
    ## The jitter offset is generated from a fixed seed, so that the panel is
    ## identical whether this script runs alone or inside run_all.R.
    geom_point(position = position_jitter(width = 0.2, seed = SEED),
               size = 1.3, colour = "grey30", alpha = 0.8) +
    geom_text(data = lab,
              aes(x = type, y = y_pos, label = letter),
              inherit.aes = FALSE, fontface = "bold", size = 3.0, na.rm = TRUE) +
    facet_wrap(~ niche, nrow = 1, scales = "free_y") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    scale_fill_manual(values = COL_TYPE, drop = FALSE) +
    labs(x = "", y = "Relative abundance",
         title = bquote(italic(.(gene_name)))) +
    theme_bw() +
    theme(panel.background = element_rect(fill = "white", colour = NA),
          panel.grid       = element_blank(),
          strip.background = element_blank())
}

## ---- One pathogen -----------------------------------------------------------
run_pathogen <- function(gene_name) {
  d <- prep(genes_maty, gene_name)

  kw_root <- agricolae::kruskal(
    d$value[d$niche == "Root"],
    droplevels(d$type[d$niche == "Root"]),
    group = TRUE, p.adj = "fdr")
  kw_rhizo <- agricolae::kruskal(
    d$value[d$niche == "Rhizosphere"],
    droplevels(d$type[d$niche == "Rhizosphere"]),
    group = TRUE, p.adj = "fdr")

  message(sprintf("  %-9s root: P = %.4f ; rhizosphere: P = %.4f",
                  gene_name, kw_root$statistics$p.chisq, kw_rhizo$statistics$p.chisq))

  lab <- make_lab(d, kw_root, kw_rhizo)
  p <- plot_gene_type(genes_maty, gene_name, lab) + ggtheme

  stem <- paste0("fig2_", gene_name, "-maturity-type")
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = 8, height = 5, units = "cm", dpi = 600)
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = 8, height = 5, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")
  invisible(p)
}

for (g in PATHOGENS) run_pathogen(g)

message("Done. Figures in ", DIR_FIG)
