#!/usr/bin/env Rscript
# =============================================================================
#  Figure S3 add-on  Phylum legends for the core-ASV co-occurrence networks
#
#  Same layout as code/figS3_network_legend.R in the parent folder, with the
#  node colours set in the Gephi layouts of the core-ASV networks: one legend
#  for the bacterial phyla (nine coloured phyla and the remaining phyla in
#  grey) and one for the eight fungal phyla.
#
#  Output  figures/figS3_coreASV_legend_phylum_bacteria.pdf|png
#          figures/figS3_coreASV_legend_phylum_fungus.pdf|png
#  Usage   Rscript code/figS3_coreASV_legend.R
# =============================================================================

if (!exists("FIG_ROOT")) {
  FIG_ROOT <- "."
  if (!dir.exists(file.path(FIG_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_FIG <- file.path(FIG_ROOT, "figures")
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(tibble)
})

## Colours as set in the Gephi layouts; phyla not listed are drawn in grey so
## that the legend stays readable at panel width.
pal_16s <- c(
  Proteobacteria = "#DF89FF", Actinobacteriota = "#73C000",
  Acidobacteriota = "#00C4FF", Chloroflexi = "#423B33",
  Bacteroidota = "#FF8805", Desulfobacterota = "#FF5584",
  Firmicutes = "#00BD94", Myxococcota = "#FBFF05",
  Bdellovibrionota = "#3847FF",
  Verrucomicrobiota = "#C0C0C0", Sva0485 = "#C0C0C0",
  Gemmatimonadota = "#C0C0C0", Nitrospirota = "#C0C0C0",
  Planctomycetota = "#C0C0C0", Dependentiae = "#C0C0C0",
  Armatimonadota = "#C0C0C0", Abditibacteriota = "#C0C0C0",
  MBNT15 = "#C0C0C0", Patescibacteria = "#C0C0C0",
  "RCP2-54" = "#C0C0C0", "NB1-j" = "#C0C0C0",
  Unclassified = "#C0C0C0"
)

pal_its <- c(
  Glomeromycota = "#FF2027", Ascomycota = "#03FBFF",
  Basidiomycota = "#FFF703", unidentified = "#B0B0B0",
  Unclassified = "#FFBE4A", Chytridiomycota = "#11D700",
  Mortierellomycota = "#FC97FF", Mucoromycota = "#0007E4"
)

make_hlegend <- function(pal, ncol, title, stem, W, H) {
  n <- length(pal)
  nrow_ <- ceiling(n / ncol)

  ## Column positions follow the widest label in each column so that no label
  ## runs into the next column's dot at the compact 18 cm width.
  col_idx <- ((seq_len(n) - 1) %% ncol) + 1
  lab_w <- systemfonts::string_width(names(pal), family = "Arial",
                                     size = 7.1, res = 72) / 28.3465
  col_w <- vapply(seq_len(ncol), function(j) max(lab_w[col_idx == j]),
                  numeric(1))
  xcol <- 1.35 + c(0, cumsum(0.25 + col_w[seq_len(ncol - 1)] + 0.28))

  d <- tibble(Phylum = names(pal), Hex = unname(pal), Idx = seq_len(n),
              X = xcol[col_idx],
              Y = nrow_ - ((Idx - 1) %/% ncol))

  p <- ggplot(d, aes(X, Y)) +
    geom_point(aes(fill = Hex), shape = 21, size = 3.0,
               colour = "grey30", stroke = 0.5) +
    geom_text(aes(label = Phylum, x = X + 0.25), hjust = 0,
              size = 2.5, family = "sans", colour = "black") +
    annotate("text", x = 0.05, y = (nrow_ + 1.2) / 2, label = title,
             hjust = 0, size = 2.8, family = "sans", colour = "black") +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0, 18), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.3, nrow_ + 0.9), expand = c(0, 0)) +
    theme_void(base_family = "sans") +
    theme(plot.background = element_rect(fill = NA, colour = NA),
          plot.margin = margin(2, 4, 2, 2))

  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = W, height = H, units = "cm", dpi = 600, bg = NA,
         device = grDevices::png, type = "cairo")
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = W, height = H, units = "cm", bg = "transparent")
  invisible(p)
}

make_hlegend(pal_16s, 7, "Phylum", "figS3_coreASV_legend_phylum_bacteria",
             W = 18.0, H = 3.6)
make_hlegend(pal_its, 7, "Phylum", "figS3_coreASV_legend_phylum_fungus",
             W = 18.0, H = 2.0)

message("Done. Legends in ", DIR_FIG)
