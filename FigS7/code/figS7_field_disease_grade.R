#!/usr/bin/env Rscript
# =============================================================================
#  Figure S7  Disease-grade composition in the field trial
#
#  Draws the proportion of plants in each disease grade (0 to 5) for every
#  treatment at the three 2025 survey dates, with the antagonist-treated plots of
#  a strain next to its pathogen-inoculated control plots. One panel per date:
#  A, 20 Jun; B, 27 Jun; C, 4 Jul. The grades run from pale yellow to dark red.
#
#  Input   data/field_disease_grades.csv   strain, group, grade, plants, date
#          data/field_control_efficacy.csv  relative control efficacy per survey
#  Output  figures/figS7a_field_20Jun.pdf / .png   10.0 x 6.0 cm
#          figures/figS7b_field_27Jun.pdf / .png   10.0 x 6.0 cm
#          figures/figS7c_field_04Jul.pdf / .png   10.0 x 6.0 cm
#          figures/figS7_legend.pdf / .png          2.4 x 3.4 cm
#          output/figS7_grade_proportions.csv       the proportions plotted
#  Usage   Rscript code/figS7_field_disease_grade.R
#
#  The strains are ordered by their mean relative control efficacy over the three
#  surveys, the five with a positive mean first, so that the panels read in the
#  same order as the disease-index curves of Figure 5. The legend is drawn
#  separately because the three panels are assembled at the width of the
#  manuscript and the grade scale is shared by all of them.
#
#  Data provenance: field_disease_grades.csv is the per-plot scoring sheet of the
#  trial (432 rows, 1,065 plants), with the one abbreviated strain code GN3
#  written as G011N3 and the two group labels in English; field_control_efficacy
#  carries the relative control efficacy that sets the strain order.
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIGS7_ROOT")) {
  FIGS7_ROOT <- "."
  if (!dir.exists(file.path(FIGS7_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIGS7_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIGS7_ROOT, "data")
DIR_FIG  <- file.path(FIGS7_ROOT, "figures")
DIR_OUT  <- file.path(FIGS7_ROOT, "output")
for (d in c(DIR_FIG, DIR_OUT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(DIR_DATA))

suppressPackageStartupMessages(library(ggplot2))

GRADE_CSV <- file.path(DIR_DATA, "field_disease_grades.csv")
EFF_CSV   <- file.path(DIR_DATA, "field_control_efficacy.csv")
stopifnot(file.exists(GRADE_CSV), file.exists(EFF_CSV))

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

d  <- read.csv(GRADE_CSV, stringsAsFactors = FALSE)
ef <- read.csv(EFF_CSV, stringsAsFactors = FALSE)
cat("plots:", nrow(d), " plants:", sum(d$plants),
    " strains:", length(unique(d$strain)), "\n")
stopifnot(nrow(d) == 432, sum(d$plants) == 1065, all(d$grade %in% 0:5))

## ---- Strain order: mean relative control efficacy, high to low ----
mean_eff <- tapply(ef$efficacy_pct, ef$strain, mean)
sup <- names(sort(mean_eff[mean_eff > 0], decreasing = TRUE))
pro <- names(sort(mean_eff[mean_eff < 0], decreasing = TRUE))
LEV <- c(sup, pro)
cat("suppressive (n =", length(sup), "):", sup, "\n")
cat("promoting   (n =", length(pro), "):", pro, "\n")

DATES <- c("2025/6/20", "2025/6/27", "2025/7/4")
XL    <- c("20 Jun", "27 Jun", "4 Jul")
PANEL <- c("a", "b", "c")

d$strain <- factor(d$strain, levels = LEV)
d$grade  <- factor(d$grade, levels = 0:5)
d$group  <- factor(d$group, levels = c("Antagonist", "Pathogen control"))

PAL_G <- c("#FFFFCC", "#FED976", "#FEB24C", "#FD8D3C", "#FC4E2A", "#BD0026")

## ---- Shared specification: size and theme ----
W <- 10.0
H <- 6.0

ggtheme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.4, colour = "grey25"),
        axis.text   = element_text(size = 7, colour = "grey20"),
        axis.title  = element_text(size = 8, colour = "black"),
        plot.title  = element_text(size = 8, hjust = 0.5, face = "plain",
                                   colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(size = 7, colour = "black"),
        plot.margin = margin(2, 2, 2, 2, "mm"))

## ---- One panel: the grade composition at one survey date ----
draw_panel <- function(dat, lab) {
  ggplot(dat, aes(strain, plants, fill = grade)) +
    geom_col(width = 0.9, position = "fill", colour = NA) +
    facet_wrap(~ group, ncol = 2) +
    scale_fill_manual(values = PAL_G, guide = "none") +
    scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
    labs(x = NULL, y = "Proportion of plants",
         title = sprintf("Disease grade composition (%s 2025)", lab)) +
    ggtheme +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6,
                                     colour = "grey20"),
          legend.position = "none")
}

## ---- Write the three panels ----
for (k in seq_along(DATES)) {
  dk <- d[d$date == DATES[k], ]
  p  <- draw_panel(dk, XL[k])
  base <- sprintf("figS7%s_field_%s", PANEL[k], gsub(" ", "", XL[k]))
  ggsave(file.path(DIR_FIG, paste0(base, ".pdf")), p,
         width = W, height = H, units = "cm", device = cairo_pdf)
  save_png(p, file.path(DIR_FIG, paste0(base, ".png")), W, H)
}

## ---- Shared grade legend, drawn once ----
W_LEG <- 2.4
H_LEG <- 3.4
draw_grade_legend <- function() {
  par(mar = c(0, 0, 0, 0))
  plot.new()
  plot.window(c(0, 1), c(0, 1))
  text(0.06, 0.92, "Disease grade", adj = c(0, 0.5), cex = 7 / 12)
  bw <- 0.30 / W_LEG
  bh <- 0.26 / H_LEG / 2
  dy <- 0.14
  y0 <- 0.80
  for (i in 0:5) {
    yy <- y0 - i * dy
    rect(0.06, yy - bh, 0.06 + bw, yy + bh, col = PAL_G[i + 1], border = NA)
    text(0.06 + bw + 0.055, yy, as.character(i), adj = c(0, 0.5), cex = 6.5 / 12)
  }
}
cairo_pdf(file.path(DIR_FIG, "figS7_legend.pdf"), width = W_LEG / 2.54,
          height = H_LEG / 2.54)
draw_grade_legend(); invisible(dev.off())
## The legend is base graphics rather than a ggplot, so the raster is written to
## the staging directory with png() and copied, as for the other panels.
stage <- file.path(Sys.getenv("PUBLIC"), "r_fig_cache")
dir.create(stage, showWarnings = FALSE, recursive = TRUE)
png(file.path(stage, "figS7_legend.png"), width = W_LEG, height = H_LEG,
    units = "cm", res = 600)
draw_grade_legend(); invisible(dev.off())
file.copy(file.path(stage, "figS7_legend.png"),
          file.path(DIR_FIG, "figS7_legend.png"), overwrite = TRUE)

## ---- Proportions as a table ----
out <- d
tot <- tapply(out$plants, list(out$strain, out$group, out$date), sum)
out$plants_total <- tot[cbind(as.character(out$strain), as.character(out$group),
                              as.character(out$date))]
out$proportion <- out$plants / out$plants_total
out <- out[order(out$date, out$group, out$strain, out$grade), ]
out$strain <- as.character(out$strain)
out$date   <- as.character(out$date)
out$group  <- as.character(out$group)
out$grade  <- as.integer(as.character(out$grade))
write.csv(out[, c("date", "group", "strain", "grade", "plants",
                  "plants_total", "proportion")],
          file.path(DIR_OUT, "figS7_grade_proportions.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

## ---- Checks ----
cat("\n[check] plants per date (should be 355 each):\n")
print(tapply(d$plants, d$date, sum))
cat("[check] plants per strain and date, first four strains:\n")
print(tapply(d$plants, list(d$strain, d$date), sum)[1:4, ])
cat("[check] proportion sums per bar:\n")
print(summary(tapply(out$proportion, list(out$strain, out$group, out$date), sum)))
cat("\n[out] figures/figS7a..c_field_*.pdf / .png, figS7_legend.pdf / .png\n")
cat("[out] ", file.path(DIR_OUT, "figS7_grade_proportions.csv"), "\n")
