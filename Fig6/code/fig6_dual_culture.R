#!/usr/bin/env Rscript
# =============================================================================
#  Figure 6  Dual-culture antagonism of the 12 selected strains
#
#  Draws the colony radius of Fusarium sp. and S. rolfsii in dual culture with
#  each strain and the inhibition percentage derived from it, both as mean with
#  standard error over the replicate plates on which the radius or the
#  inhibition was scored. The points are the individual measurements, and the
#  dashed horizontal line is the mean of the un-inoculated control (CK).
#
#  Input   data/F5_pathogen_radius_inhibition.xlsx
#            summary_mean_SE    mean, SE and inhibition percentage per strain
#            raw_dots_radius    per-plate colony radius (cm)
#            raw_dots_inhibition per-plate inhibition (%)
#  Output  figures/fig6_colony.pdf / .png        9.0 x 6.0 cm
#          figures/fig6_inhibition.pdf / .png    9.0 x 6.0 cm
#          output/fig6_dual_culture_summary.csv  mean inhibition per strain
#  Usage   Rscript code/fig6_dual_culture.R
#
#  The measurements were read back from the plate images, so the workbook is the
#  primary record and this script only aggregates and draws it.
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
DIR_FIG  <- file.path(FIG6_ROOT, "figures")
DIR_OUT  <- file.path(FIG6_ROOT, "output")
for (d in c(DIR_FIG, DIR_OUT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(DIR_DATA))

suppressPackageStartupMessages({
  library(readxl); library(ggplot2)
})

## readxl unzips through a temporary copy, which fails on a non-ASCII path in a
## C locale, so the workbook is read from an ASCII copy under %PUBLIC%.
safe_xlsx <- function(path, sheet) {
  cache <- file.path(Sys.getenv("PUBLIC"), "r_xlsx_cache")
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(cache, basename(path))
  file.copy(path, tmp, overwrite = TRUE)
  as.data.frame(readxl::read_excel(tmp, sheet = sheet))
}

## The raster device resolves the output path through the C locale, where a
## non-ASCII directory cannot be opened, so PNG panels are rendered to an ASCII
## staging directory and copied into figures/ afterwards.
save_png <- function(plot, path, w, h, dpi = 600) {
  stage <- file.path(Sys.getenv("PUBLIC"), "r_fig_cache")
  dir.create(stage, showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(stage, basename(path))
  ggsave(tmp, plot, width = w, height = h, units = "cm", dpi = dpi)
  file.copy(tmp, path, overwrite = TRUE)
}

XLSX <- file.path(DIR_DATA, "F5_pathogen_radius_inhibition.xlsx")
summ <- safe_xlsx(XLSX, "summary_mean_SE")
rad  <- safe_xlsx(XLSX, "raw_dots_radius")
inh  <- safe_xlsx(XLSX, "raw_dots_inhibition")

## Pathogen names follow the manuscript: one as S. rolfsii, one as Fusarium sp.
fix_p <- function(x) ifelse(grepl("rolfsii", x, ignore.case = TRUE),
                            "S. rolfsii", "Fusarium sp.")
summ$pathogen <- fix_p(summ$pathogen)
rad$pathogen  <- fix_p(rad$pathogen)
inh$pathogen  <- fix_p(inh$pathogen)
inh$pct       <- inh$value * 100

## Strain order: CK removed, the rest by inhibition of S. rolfsii, high to low.
ord  <- summ[summ$pathogen == "S. rolfsii" & summ$strain != "CK", ]
LEV  <- as.character(ord$strain[order(-ord$inhibition_pct_mean)])
ctrl <- summ[summ$strain == "CK", c("pathogen", "radius_mean_cm")]

s <- summ[summ$strain != "CK", ]
r <- rad[rad$strain != "CK", ]
i <- inh[inh$strain != "CK", ]
s$strain <- factor(s$strain, levels = LEV)
r$strain <- factor(r$strain, levels = LEV)
i$strain <- factor(i$strain, levels = LEV)

## ---- Shared specification: colours, size, theme ----
## The replicate points are spread by a random jitter, so the seed is fixed to
## make the exported raster reproducible.
set.seed(20261214)

PAL <- c("S. rolfsii" = "#3B6FB6", "Fusarium sp." = "#E08214")
W <- 9.0    # cm
H <- 6.0    # cm
DODGE <- 0.5

ggtheme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.4, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey20"),
        axis.text.y = element_text(size = 7, colour = "grey20"),
        axis.title  = element_text(size = 8, colour = "black"),
        plot.title  = element_text(size = 8, hjust = 0.5, face = "plain",
                                   colour = "black"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.background = element_blank(), legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 7), legend.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2, "mm"))

## ---- Panel: colony radius ----
p_c <- ggplot() +
  geom_point(data = r, aes(strain, value, group = pathogen),
             position = position_jitterdodge(jitter.width = 0.10, dodge.width = DODGE),
             colour = "grey60", size = 1, alpha = 0.18, show.legend = FALSE) +
  geom_hline(data = ctrl, aes(yintercept = radius_mean_cm, colour = pathogen),
             linetype = "dashed", linewidth = 0.3, alpha = 0.8) +
  geom_errorbar(data = s,
                aes(strain, ymin = radius_mean_cm - radius_SE,
                    ymax = radius_mean_cm + radius_SE,
                    colour = pathogen, group = pathogen),
                position = position_dodge(DODGE), width = 0.16, linewidth = 0.3) +
  geom_point(data = s, aes(strain, radius_mean_cm, colour = pathogen, group = pathogen),
             position = position_dodge(DODGE), size = 1.5, shape = 16) +
  scale_colour_manual(values = PAL, name = NULL,
                      guide = guide_legend(override.aes = list(shape = 16, size = 2,
                                                               linetype = NA))) +
  scale_y_continuous(limits = c(0, 4.6), breaks = seq(0, 4, 1), expand = c(0, 0)) +
  labs(x = NULL, y = "Colony radius (cm)",
       title = "Pathogen colony radius in dual culture") +
  ggtheme

## ---- Panel: inhibition ----
p_d <- ggplot() +
  geom_point(data = i, aes(strain, pct, group = pathogen),
             position = position_jitterdodge(jitter.width = 0.10, dodge.width = DODGE),
             colour = "grey60", size = 0.55, alpha = 0.18, show.legend = FALSE) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey75") +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.3, colour = "grey35") +
  geom_errorbar(data = s,
                aes(strain, ymin = inhibition_pct_mean - inhibition_pct_SE,
                    ymax = inhibition_pct_mean + inhibition_pct_SE,
                    colour = pathogen, group = pathogen),
                position = position_dodge(DODGE), width = 0.16, linewidth = 0.3) +
  geom_point(data = s, aes(strain, inhibition_pct_mean, colour = pathogen, group = pathogen),
             position = position_dodge(DODGE), size = 1.5, shape = 16) +
  scale_colour_manual(values = PAL, name = NULL,
                      guide = guide_legend(override.aes = list(shape = 16, size = 2,
                                                               linetype = NA))) +
  scale_y_continuous(limits = c(-15, 100), breaks = c(0, 25, 50, 75, 100),
                     expand = c(0, 0)) +
  labs(x = NULL, y = "Growth inhibition (%)",
       title = "Pathogen growth inhibition in dual culture") +
  ggtheme

for (f in list(c("colony", p_c), c("inhibition", p_d))) {
  ggsave(file.path(DIR_FIG, paste0("fig6_", f[1], ".pdf")), f[[2]],
         width = W, height = H, units = "cm", device = cairo_pdf)
  save_png(f[[2]], file.path(DIR_FIG, paste0("fig6_", f[1], ".png")), W, H)
}

## ---- Checks: counts only, nothing drawn ----
cat("\n[check] CK radius (S. rolfsii / Fusarium):",
    round(ctrl$radius_mean_cm[ctrl$pathogen == "S. rolfsii"], 3), "/",
    round(ctrl$radius_mean_cm[ctrl$pathogen == "Fusarium sp."], 3), "\n")
cat("[check] antagonist radius range:", range(s$radius_mean_cm), "\n")

w <- reshape(summ[, c("strain", "pathogen", "inhibition_pct_mean")],
             idvar = "strain", timevar = "pathogen", direction = "wide")
w <- w[w$strain != "CK", ]
both50 <- apply(w[, -1], 1, function(z) all(z > 50))
cat("[check] strains with both pathogens > 50%:", sum(both50), "of", nrow(w), "\n")
cat("[check] exceptions:", as.character(w$strain)[!both50], "\n")
cat("[check] BM80 against S. rolfsii:",
    round(summ$inhibition_pct_mean[summ$strain == "BM80" &
                                     summ$pathogen == "S. rolfsii"], 1), "%\n")

write.csv(w, file.path(DIR_OUT, "fig6_dual_culture_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("[out] ", file.path(DIR_FIG, "fig6_colony.pdf / .png"), "\n")
cat("[out] ", file.path(DIR_FIG, "fig6_inhibition.pdf / .png"), "\n")
cat("[out] ", file.path(DIR_OUT, "fig6_dual_culture_summary.csv"), "\n")
