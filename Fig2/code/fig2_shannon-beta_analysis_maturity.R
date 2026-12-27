#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2C-2F  Alpha diversity and beta diversity at maturity
#
#  Boxplots of bacterial and fungal Shannon diversity by symptom category and
#  niche (Fig. 2C and 2D), and Bray-Curtis PCoA ordinations of the same
#  communities (Fig. 2E and 2F), with Kruskal-Wallis letter groupings on the
#  boxplots and PERMANOVA and ANOSIM statistics printed inside each ordination.
#
#  Input   data/16s_alpha_diversity.csv, data/its_alpha_diversity.csv
#          data/16s_bray_curtis_dist.csv, data/its_bray_curtis_dist.csv
#  Output  figures/fig2_16s_shannon_Maturity_plot.pdf|png
#          figures/fig2_its_shannon_Maturity_plot.pdf|png
#          figures/fig2_matur_16S-plot.pdf|png
#          figures/fig2_matur_ITS-plot.pdf|png
#          figures/fig2_legend_treatment.png
#          output/fig2_matur_16S_beta.csv, output/fig2_matur_ITS_beta.csv
#  Usage   Rscript code/fig2_shannon-beta_analysis_maturity.R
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
  library(cowplot)
  library(vegan)
})

DIR_DATA <- file.path(FIG2_ROOT, "data")
DIR_OUT  <- file.path(FIG2_ROOT, "output")
DIR_FIG  <- file.path(FIG2_ROOT, "figures")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

## ---- Analysis settings ------------------------------------------------------
SEED       <- 123
PERMUT     <- 999
TYPE_ORDER <- c("Healthy", "B", "G", "BG")
NICHE_ORDER <- c("Root", "Rhizosphere")

col_type <- c(Healthy = "#B4DEA2", B = "#FEC0C1", G = "#F7BF6C", BG = "#63ADEE")
shape_niche <- c(Root = 16, Rhizosphere = 17)

## ---- Themes -----------------------------------------------------------------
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

pcoa_theme <- theme_bw(base_family = "sans") +
  theme(
    panel.grid       = element_blank(),
    plot.title       = element_text(hjust = 0.5, size = 9),
    legend.position  = "none",
    legend.text      = element_text(size = 8),
    legend.title     = element_text(size = 8),
    legend.key.size  = unit(0.3, "cm"),
    axis.text        = element_text(size = 8, colour = "black"),
    axis.title       = element_text(size = 8)
  )

## ---- Null graphics device ---------------------------------------------------
## cowplot::get_legend() draws on the current device. Under Rscript no device is
## open, so the call would leave an Rplots.pdf in the working directory. A null
## device absorbs that drawing and keeps the repository clean.
grDevices::pdf(NULL)

## ---- Saving helper ----------------------------------------------------------
## cairo is requested explicitly: the default ragg device cannot write PNG files
## to paths that contain non-ASCII characters.
save_plot <- function(plot, stem, width = 8, height = 5) {
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = 600, units = "cm",
         device = grDevices::png, type = "cairo")
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), plot,
         width = width, height = height, units = "cm")
}

## ---- Kruskal-Wallis letters and their vertical positions --------------------
kw_label_pos <- function(df) {
  results_df <- data.frame()
  for (n in levels(df$niche)) {
    d <- dplyr::filter(df, niche == n)
    kw <- agricolae::kruskal(d$shannon_entropy, d$type, group = TRUE, p.adj = "fdr")
    tmp <- data.frame(type   = rownames(kw$groups),
                      letter = trimws(kw$groups$groups),
                      niche  = n,
                      stringsAsFactors = FALSE)
    results_df <- rbind(results_df, tmp)
  }
  out <- df %>%
    dplyr::group_by(niche, type) %>%
    dplyr::summarise(box_max = max(shannon_entropy, na.rm = TRUE), .groups = "drop") %>%
    as.data.frame()
  out <- merge(out, results_df, by = c("niche", "type"), all.x = TRUE)
  out$y_pos <- out$box_max * 1.08
  out
}

## ---- Statistics printed inside the PCoA panels ------------------------------
## The third row of the by-term PERMANOVA table is the type:niche interaction.
pcoa_stat_label <- function(adonis_res, anosim_type, anosim_niche) {
  r2_perm <- round(adonis_res$R2[3], 3)
  p_perm  <- ifelse(adonis_res$`Pr(>F)`[3] < 0.001, "< 0.001", round(adonis_res$`Pr(>F)`[3], 3))
  r_ty <- round(anosim_type$statistic, 3)
  p_ty <- ifelse(anosim_type$signif < 0.001, "< 0.001", round(anosim_type$signif, 3))
  r_ni <- round(anosim_niche$statistic, 3)
  p_ni <- ifelse(anosim_niche$signif < 0.001, "< 0.001", round(anosim_niche$signif, 3))
  paste0("type * niche: R\u00b2 = ", r2_perm, ", P = ", p_perm, "\n",
         "type: R = ", r_ty, ", P = ", p_ty, "\n",
         "niche: R = ", r_ni, ", P = ", p_ni)
}

## ---- Alpha diversity boxplot ------------------------------------------------
make_alpha_plot <- function(meta_matur, title) {
  label_pos <- kw_label_pos(meta_matur)
  ggplot(meta_matur, aes(x = type, y = shannon_entropy, fill = type)) +
    geom_boxplot(aes(colour = type), size = 0.3, alpha = 0.3) +
    ## The jitter offset is generated from a fixed seed, so that the panel is
    ## identical whether this script runs alone or inside run_all.R.
    geom_point(aes(colour = type), position = position_jitter(width = 0.2, seed = SEED),
               alpha = 0.8, size = 1.3) +
    scale_color_manual(values = col_type) +
    geom_text(data = label_pos,
              aes(x = type, y = y_pos, label = letter),
              size = 3.0, inherit.aes = FALSE) +
    ggtitle(title) +
    scale_fill_manual(values = col_type) +
    facet_grid(~ factor(niche, levels = NICHE_ORDER)) +
    labs(x = "", y = "Shannon Index", fill = "type") +
    ggtheme
}

## ---- Beta diversity PCoA ----------------------------------------------------
make_beta_plot <- function(dist_file, meta_matur, title, beta_out) {
  bc_dist <- utils::read.csv(file.path(DIR_DATA, dist_file), header = TRUE,
                             row.names = 1, check.names = FALSE)
  bc_matur <- bc_dist[row.names(bc_dist) %in% row.names(meta_matur),
                      names(bc_dist) %in% row.names(meta_matur)]

  bc_pcoa <- vegan::wcmdscale(bc_matur, k = (nrow(bc_matur) - 1), eig = TRUE)
  bc_eig  <- bc_pcoa$eig
  bc_scores <- as.data.frame(vegan::scores(bc_pcoa))

  bc_meta <- cbind(meta_matur[, 1:5], bc_scores[, 1:5])
  names(bc_meta)[6:10] <- c("PCoA1", "PCoA2", "PCoA3", "PCoA4", "PCoA5")
  utils::write.csv(bc_meta, file.path(DIR_OUT, beta_out))

  set.seed(SEED)
  adonis_interact <- vegan::adonis2(bc_matur ~ type * niche, data = meta_matur,
                                    permutations = PERMUT, by = "terms")
  anosim_ty <- vegan::anosim(bc_matur, meta_matur$type, permutations = PERMUT)
  anosim_ni <- vegan::anosim(bc_matur, meta_matur$niche, permutations = PERMUT)

  list(
    plot = ggplot(bc_meta, aes(x = PCoA1, y = PCoA2, colour = type, shape = niche)) +
      geom_point(alpha = 0.80, size = 2.0) +
      scale_colour_manual(values = col_type, name = "Treatment") +
      scale_shape_manual(values = shape_niche, name = "Niche") +
      labs(x = paste0("PCoA1 (", round(100 * bc_eig[1] / sum(bc_eig), 2), "%)"),
           y = paste0("PCoA2 (", round(100 * bc_eig[2] / sum(bc_eig), 2), "%)"),
           title = title) +
      annotate("label", x = -Inf, y = -Inf,
               label = pcoa_stat_label(adonis_interact, anosim_ty, anosim_ni),
               hjust = -0.05, vjust = -0.1, size = 2.0,
               fill = "white", alpha = 0.1) +
      pcoa_theme,
    adonis = adonis_interact,
    anosim_type = anosim_ty,
    anosim_niche = anosim_ni
  )
}

## ---- Bacteria ---------------------------------------------------------------
meta_b <- utils::read.csv(file.path(DIR_DATA, "16s_alpha_diversity.csv"), header = TRUE,
                          row.names = 1) %>%
  dplyr::mutate(type  = factor(type,  levels = TYPE_ORDER),
                niche = factor(niche, levels = NICHE_ORDER))

meta_b_matur <- dplyr::filter(meta_b, period == "Maturity")

p_b_alpha <- make_alpha_plot(meta_b_matur, "Bacteria")
save_plot(p_b_alpha, "fig2_16s_shannon_Maturity_plot")

beta_b <- make_beta_plot("16s_bray_curtis_dist.csv", meta_b_matur, "Bacteria",
                         "fig2_matur_16S_beta.csv")
save_plot(beta_b$plot, "fig2_matur_16S-plot", width = 8, height = 6.5)

## ---- Fungi ------------------------------------------------------------------
meta_f <- utils::read.csv(file.path(DIR_DATA, "its_alpha_diversity.csv"), header = TRUE,
                          row.names = 1) %>%
  dplyr::mutate(type  = factor(type,  levels = TYPE_ORDER),
                niche = factor(niche, levels = NICHE_ORDER))

meta_f_matur <- dplyr::filter(meta_f, period == "Maturity")

p_f_alpha <- make_alpha_plot(meta_f_matur, "Fungus")
save_plot(p_f_alpha, "fig2_its_shannon_Maturity_plot")

beta_f <- make_beta_plot("its_bray_curtis_dist.csv", meta_f_matur, "Fungus",
                         "fig2_matur_ITS_beta.csv")
save_plot(beta_f$plot, "fig2_matur_ITS-plot", width = 8, height = 6.5)

## ---- Stand-alone treatment legend ------------------------------------------
lev_order <- c("Healthy", "B", "G", "BG")
p_legend <- ggplot() +
  geom_rect(aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1,
                fill = factor(names(col_type), levels = lev_order))) +
  scale_fill_manual(values = col_type, name = "Treatment", breaks = lev_order) +
  guides(fill = guide_legend(nrow = 1)) +
  theme_void() +
  theme(legend.position = "bottom",
        legend.key.size = unit(0.4, "cm"),
        legend.text     = element_text(size = 9),
        legend.title    = element_text(size = 9))

legend_only <- cowplot::get_legend(p_legend)

cowplot::ggsave2(file.path(DIR_FIG, "fig2_legend_treatment.png"),
                 legend_only, width = 8, height = 1.2, units = "cm", dpi = 600,
                 device = grDevices::png, type = "cairo")

message("Done. Figures in ", DIR_FIG, ", beta tables in ", DIR_OUT)

invisible(grDevices::dev.off())
