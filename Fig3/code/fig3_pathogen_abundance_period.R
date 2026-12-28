#!/usr/bin/env Rscript
# =============================================================================
#  Figure 3A-3B  Pathogen abundance across developmental stages
#
#  Relative abundance of Fusarium (A) and Athelia (B) in healthy and root-rot
#  plants at the seedling, podding and maturity stages, split by compartment.
#  Values are the mean of each stage x symptom category x compartment, with the
#  standard error of the mean shown as error bars.
#
#  Also writes the stage-wise test that supports the panels: Kruskal-Wallis
#  across the three stages within each category and compartment.
#
#  Input   data/pathogen_genes_relative_abundance.csv
#  Output  figures/fig3_ITS_Fusarium-period.pdf|png
#          figures/fig3_ITS_Athelia-period.pdf|png
#          figures/fig3_ITS_legend.pdf|png
#          output/fig3_ITS_pathogen_period_kw_test.csv
#  Usage   Rscript code/fig3_pathogen_abundance_period.R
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
  library(ggplot2)
  library(dplyr)
  library(agricolae)
  library(cowplot)
})

## ---- Analysis settings ------------------------------------------------------
GENES       <- c("Fusarium", "Athelia")
NICHE_ORDER <- c("Root", "Rhizosphere")
TYPE_ORDER  <- c("Healthy", "G")
PERIODS     <- c("Seedling", "Podding", "Maturity")
COL_TYPE    <- c(Healthy = "#B4DEA2", G = "#F7BF6C")
SHAPE_NICHE <- c(Root = 16, Rhizosphere = 17)
PANEL_W     <- 6
PANEL_H     <- 6

ggtheme <- theme_bw(base_family = "sans") +
  theme(
    plot.title        = element_text(hjust = 0.5, size = 10),
    plot.tag          = element_text(size = 10),
    axis.title.y      = element_text(size = 10),
    axis.text         = element_text(size = 10, colour = "black"),
    axis.text.x       = element_text(size = 10),
    strip.text        = element_text(size = 10),
    strip.background  = element_blank(),
    legend.position   = "none",
    panel.background  = element_rect(fill = "white", colour = NA),
    panel.grid        = element_blank(),
    panel.border      = element_rect(colour = "black", linewidth = 0.5)
  )

save_panel <- function(p, stem, width = PANEL_W, height = PANEL_H) {
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = width, height = height, units = "cm")
  ## cairo is used explicitly: the default ragg device cannot write to paths that
  ## contain non-ASCII characters.
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = width, height = height, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")
}

## ---- Data -------------------------------------------------------------------
## The source table holds the six genus-level relative abundances as fractions of
## the fungal community, together with the sample annotation.
genus_df <- utils::read.csv(file.path(DIR_DATA, "pathogen_genes_relative_abundance.csv"),
                            row.names = 1, check.names = FALSE) %>%
  dplyr::mutate(type   = factor(type,   levels = TYPE_ORDER),
                period = factor(period, levels = PERIODS),
                niche  = factor(niche,  levels = NICHE_ORDER)) %>%
  dplyr::filter(type %in% TYPE_ORDER) %>%
  droplevels()

## Fractions are shown as percentages on the y axis.
prep_gene <- function(gene_name) {
  genus_df %>%
    dplyr::transmute(
      period = factor(as.character(period), levels = PERIODS),
      niche  = factor(as.character(niche),  levels = NICHE_ORDER),
      type   = factor(as.character(type),   levels = TYPE_ORDER),
      value  = as.numeric(.data[[gene_name]]) * 100
    ) %>%
    dplyr::filter(!is.na(period), !is.na(niche), !is.na(type), !is.na(value))
}

## Mean and standard error for each stage x category x compartment.
summarise_gene <- function(d0) {
  d0 %>%
    dplyr::group_by(period, type, niche) %>%
    dplyr::summarise(mean = mean(value, na.rm = TRUE),
                     se   = sd(value, na.rm = TRUE) / sqrt(dplyr::n()),
                     .groups = "drop")
}

## ---- Panels -----------------------------------------------------------------
## Lines connect the three stages within a category and compartment, so each
## panel carries four trajectories: healthy and diseased, in root and rhizosphere.
plot_gene <- function(d0, gene_name) {
  sm <- summarise_gene(d0)
  dk <- position_dodge(width = 0)

  ggplot() +
    geom_errorbar(data = sm,
                  aes(x = period, y = mean, ymin = mean - se, ymax = mean + se,
                      colour = type, group = interaction(type, niche)),
                  position = dk, width = 0.08, linewidth = 0.5) +
    geom_line(data = sm,
              aes(x = period, y = mean, colour = type,
                  group = interaction(type, niche)),
              position = dk, linewidth = 0.7) +
    geom_point(data = sm,
               aes(x = period, y = mean, colour = type, shape = niche,
                   group = interaction(type, niche)),
               position = dk, size = 3.2) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.15))) +
    scale_x_discrete(expand = expansion(mult = c(0.05, 0.15))) +
    scale_colour_manual(values = COL_TYPE, drop = FALSE) +
    scale_shape_manual(values = SHAPE_NICHE) +
    labs(x = "", y = "Relative abundance (%)",
         title = bquote(italic(.(gene_name))),
         colour = NULL, shape = NULL) +
    ggtheme
}

panels <- lapply(GENES, function(g) plot_gene(prep_gene(g), g))
names(panels) <- GENES

save_panel(panels$Fusarium, "fig3_ITS_Fusarium-period")
save_panel(panels$Athelia,  "fig3_ITS_Athelia-period")

## ---- Shared legend ----------------------------------------------------------
## The legend is written on its own so that the two panels can share it in the
## assembled figure. It is built from the same summary as the panels, which keeps
## the keys identical to the ones in the plots.
legend_plot <- local({
  sm <- summarise_gene(prep_gene("Fusarium"))
  ggplot() +
    geom_line(data = sm,
              aes(x = period, y = mean, colour = type,
                  group = interaction(type, niche)), linewidth = 0.5) +
    geom_point(data = sm,
               aes(x = period, y = mean, colour = type, shape = niche), size = 3.2) +
    scale_colour_manual(values = COL_TYPE, drop = FALSE, name = NULL) +
    scale_shape_manual(values = SHAPE_NICHE, name = NULL) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE),
           shape  = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_bw(base_family = "sans") +
    theme(legend.position    = "bottom",
          legend.box         = "vertical",
          legend.title       = element_blank(),
          legend.text        = element_text(size = 6),
          legend.key         = element_blank(),
          legend.background  = element_blank(),
          legend.margin      = margin(0, 0, 0, 0),
          legend.spacing.y   = unit(0, "mm"),
          legend.key.height  = unit(0.25, "cm"),
          legend.box.spacing = unit(0, "mm"))
})

legend_grob <- cowplot::ggdraw(cowplot::get_legend(legend_plot))
ggsave(file.path(DIR_FIG, "fig3_ITS_legend.pdf"), legend_grob,
       width = 3, height = 3, units = "cm")
ggsave(file.path(DIR_FIG, "fig3_ITS_legend.png"), legend_grob,
       width = 3, height = 3, units = "cm", dpi = 600,
       device = grDevices::png, type = "cairo")

## ---- Kruskal-Wallis across stages -------------------------------------------
## Within each genus, compartment and symptom category, the three stages are
## compared and the compact letter display is taken from agricolae. A genus that
## is absent from a compartment has no variance, and agricolae then fails; those
## series are reported with a single letter and no test statistic.
kw_across_stages <- function(gn) {
  d0 <- prep_gene(gn)
  do.call(rbind, lapply(NICHE_ORDER, function(nc) {
    do.call(rbind, lapply(TYPE_ORDER, function(tp) {
      sub <- d0[d0$niche == nc & d0$type == tp, ]

      kt <- tryCatch(stats::kruskal.test(sub$value, sub$period),
                     error = function(e) NULL)
      kw <- tryCatch(agricolae::kruskal(sub$value, sub$period,
                                        group = TRUE, p.adj = "fdr"),
                     error = function(e) NULL)

      stats_by_stage <- sub %>%
        dplyr::group_by(period) %>%
        dplyr::summarise(n = dplyr::n(), mean = mean(value),
                         se = sd(value) / sqrt(dplyr::n()), .groups = "drop")

      if (is.null(kw)) {
        out <- dplyr::mutate(stats_by_stage, letter = "a")
      } else {
        let <- data.frame(period = rownames(kw$groups),
                          letter = trimws(kw$groups$groups),
                          stringsAsFactors = FALSE)
        out <- dplyr::left_join(stats_by_stage, let, by = "period")
      }
      dplyr::mutate(out, gene = gn, niche = nc, type = tp,
                    chi_sq  = if (is.null(kt)) NA else unname(kt$statistic),
                    p_value = if (is.null(kt)) NA else kt$p.value,
                    .before = 1)
    }))
  }))
}

kw_tab <- do.call(rbind, lapply(GENES, kw_across_stages)) %>%
  dplyr::mutate(p_adj = stats::p.adjust(p_value, method = "BH"),
                ## agricolae derives the letters from pairwise comparisons
                ## without checking the overall test, so a non-significant
                ## series would otherwise carry letters that imply stage
                ## differences. The letters are kept only where the overall
                ## test is significant, which is the rule the alpha table also
                ## follows; the adjusted p value is reported alongside.
                letter = ifelse(!is.na(p_value) & p_value < 0.05, letter, "a"),
                significance = dplyr::case_when(
                  is.na(p_value)  ~ "NA",
                  p_value < 0.001 ~ "***",
                  p_value < 0.01  ~ "**",
                  p_value < 0.05  ~ "*",
                  TRUE            ~ "ns"
                ))

utils::write.csv(
  kw_tab[, c("gene", "niche", "type", "period", "n", "mean", "se",
             "chi_sq", "p_value", "p_adj", "significance", "letter")],
  file.path(DIR_OUT, "fig3_ITS_pathogen_period_kw_test.csv"), row.names = FALSE)

message("Done. Panels in ", DIR_FIG, ", tests in ", DIR_OUT)
