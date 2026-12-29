#!/usr/bin/env Rscript
# =============================================================================
#  Figure 6  Field validation of the 12 selected strains
#
#  Draws the disease index (DI, 0-100) at the three 2025 field surveys for the
#  strains grouped by mean relative control efficacy: the seven strains with a
#  negative mean (panel E; disease-promoting) and the five with a positive mean
#  (panel F; disease-suppressive). Solid lines with points are the bacterial
#  treatments; dotted lines of the same colour are the corresponding
#  pathogen-inoculated controls. The label at the right of each line gives the
#  strain and its mean relative control efficacy over the three surveys.
#
#  Input   data/field_disease_index.csv    DI per strain, group and date
#          data/field_control_efficacy.csv  relative control efficacy per survey
#  Output  figures/fig6_field_promoting.pdf / .png   9.0 x 5.5 cm
#          figures/fig6_field_suppressive.pdf / .png 9.0 x 5.5 cm
#          output/fig6_field_summary.csv             mean efficacy per strain
#  Usage   Rscript code/fig6_field.R
#
#  The field trial is shared with Fig. S7: field_disease_index.csv holds the
#  disease index and grade counts of the same plots whose grade composition is
#  drawn there; field_control_efficacy.csv holds the per-survey control
#  efficacy used here to set the strain order and the labels.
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

suppressPackageStartupMessages(library(ggplot2))

DI_CSV  <- file.path(DIR_DATA, "field_disease_index.csv")
EFF_CSV <- file.path(DIR_DATA, "field_control_efficacy.csv")
stopifnot(file.exists(DI_CSV), file.exists(EFF_CSV))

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

di <- read.csv(DI_CSV, stringsAsFactors = FALSE)
ef <- read.csv(EFF_CSV, stringsAsFactors = FALSE)

DATES <- c("2025/6/20", "2025/6/27", "2025/7/4")
XL    <- c("20 Jun", "27 Jun", "4 Jul")

cat("DI rows:", nrow(di), "| strains:", length(unique(di$strain)),
    "| dates:", length(unique(di$date)), "| groups:", paste(unique(di$group), collapse = ", "), "\n")
stopifnot(nrow(di) == 72, nrow(ef) == 36,
          all(di$date %in% DATES), all(ef$date %in% DATES),
          setequal(unique(di$strain), unique(ef$strain)),
          all(di$group %in% c("Antagonist", "Pathogen control")))

## ---- Checks on the DI values and on the efficacy definition ----
ng <- as.matrix(di[, paste0("n_grade", 0:5)])
chk_grades <- rowSums(ng) == di$plants
chk_di <- abs(as.numeric(ng %*% 0:5) / (5 * di$plants) * 100 - di$DI) < 0.05
chk_eff <- abs((ef$control_DI - ef$antagonist_DI) / ef$control_DI * 100 -
                 ef$efficacy_pct) < 0.05
cat("[check] grade counts sum to plants:", all(chk_grades), "\n")
cat("[check] DI = sum(grade * n) / (5 * plants) * 100:", all(chk_di), "\n")
cat("[check] efficacy = (control - antagonist) / control * 100:", all(chk_eff), "\n")

## ---- Strain order: mean relative control efficacy over the three surveys ----
mean_eff <- tapply(ef$efficacy_pct, ef$strain, mean)
sup <- names(sort(mean_eff[mean_eff > 0], decreasing = TRUE))
pro <- names(sort(mean_eff[mean_eff < 0], decreasing = TRUE))
cat("suppressive (n =", length(sup), "):", sup, "\n")
cat("promoting   (n =", length(pro), "):", pro, "\n")
stopifnot(length(sup) == 5, length(pro) == 7)

di$date <- factor(di$date, levels = DATES)
di$group <- factor(di$group, levels = c("Antagonist", "Pathogen control"))

## ---- Colours: one colour per strain, inherited from the working figure ----
COL_SUP <- c("#3B6FB6", "#E08214", "#8E5BA6", "#C25B8E", "#2A8C8C")
COL_PRO <- c("#8C6D46", "#46698C", "#C9A227", "#B07AA1", "#2C3E50",
             "#7FA6D0", "#A0526D", "#5F7470", "#8B5E3C", "#6D8CA0")
PAL_STR <- setNames(c(COL_SUP[seq_along(sup)], COL_PRO[seq_along(pro)]),
                    c(sup, pro))

## ---- Long data frame for the line panels ----
dl <- do.call(rbind, lapply(c(sup, pro), function(s) {
  tr <- di[di$strain == s & di$group == "Antagonist", ]
  ct <- di[di$strain == s & di$group == "Pathogen control", ]
  rbind(data.frame(x = as.integer(tr$date), y = tr$DI,
                   type = "trt", strain = s),
        data.frame(x = as.integer(ct$date), y = ct$DI,
                   type = "ctrl", strain = s))
}))
dl$cat <- factor(ifelse(dl$strain %in% sup, "sup", "pro"), levels = c("sup", "pro"))
dl$type <- factor(dl$type, levels = c("trt", "ctrl"))

## ---- End labels: mean efficacy, spaced so that lines do not collide ----
nudge_y <- function(y, gap = 6.5) {
  ord <- order(y, decreasing = TRUE)
  yy <- y[ord]
  for (i in seq(2, length(yy)))
    if (yy[i - 1] - yy[i] < gap) yy[i] <- yy[i - 1] - gap
  out <- y; out[ord] <- yy; out
}
sel <- dl$type == "trt" & dl$x == 3
lab_df <- data.frame(strain = dl$strain[sel], cat = dl$cat[sel],
                     y = dl$y[sel], stringsAsFactors = FALSE)
lab_df$lab <- sprintf("%s %+.1f%%", lab_df$strain, mean_eff[lab_df$strain])
for (cc in c("sup", "pro")) {
  idx <- lab_df$cat == cc
  lab_df$y2[idx] <- nudge_y(lab_df$y[idx])
}

## ---- Shared specification: size and theme ----
W <- 9.0
H <- 5.5

ggtheme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.4, colour = "grey25"),
        axis.text   = element_text(size = 7, colour = "grey20"),
        axis.title  = element_text(size = 8, colour = "black"),
        plot.title  = element_text(size = 8, hjust = 0.5, face = "plain",
                                   colour = "black"),
        strip.background = element_blank(),
        strip.text = element_text(size = 7, colour = "black"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.background = element_blank(), legend.key.size = unit(3, "mm"),
        legend.text = element_text(size = 6.5), legend.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2, "mm"))

## ---- One panel: disease index trajectories for one efficacy class ----
draw_main <- function(cc) {
  dat  <- dl[dl$cat == cc, ]
  labs <- lab_df[lab_df$cat == cc, ]
  ttl <- if (cc == "sup")
    sprintf("Disease-suppressive strains (n = %d)", length(sup)) else
      sprintf("Disease-promoting strains (n = %d)", length(pro))
  ggplot(dat, aes(x, y, colour = strain, linetype = type)) +
    geom_line(data = dat[dat$type == "ctrl", ], linewidth = 0.35) +
    geom_line(data = dat[dat$type == "trt", ], linewidth = 0.55) +
    geom_point(data = dat[dat$type == "trt", ], size = 1.1, shape = 16,
               show.legend = FALSE) +
    geom_text(data = labs, aes(x = 3.2, y = y2, label = lab, colour = strain),
              hjust = 0, size = 1.95, show.legend = FALSE, inherit.aes = FALSE) +
    scale_colour_manual(values = PAL_STR, guide = "none") +
    scale_linetype_manual(values = c(trt = "solid", ctrl = "22"),
                          breaks = c("trt", "ctrl"),
                          labels = c("Antagonist treatment", "Pathogen control"),
                          name = NULL,
                          guide = guide_legend(override.aes =
                                                 list(linewidth = 0.5,
                                                      colour = "grey30"))) +
    scale_x_continuous(breaks = 1:3, labels = XL, limits = c(0.8, 3.72)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25)) +
    labs(x = "Field survey date (2025)", y = "Disease index (0\u2013100)", title = ttl) +
    ggtheme
}

## Panel E is the negative-efficacy (promoting) group; panel F the positive
## (suppressive) group, following the Fig. 6 legend.
p_promoting   <- draw_main("pro")
p_suppressive <- draw_main("sup")

## ---- Write the two panels ----
for (f in list(c("fig6_field_promoting", p_promoting),
               c("fig6_field_suppressive", p_suppressive))) {
  ggsave(file.path(DIR_FIG, paste0(f[1], ".pdf")), f[[2]],
         width = W, height = H, units = "cm", device = cairo_pdf)
  save_png(f[[2]], file.path(DIR_FIG, paste0(f[1], ".png")), W, H)
}

## ---- Checks: counts only, nothing drawn ----
cat("\n[check] mean relative control efficacy (%):\n")
print(round(mean_eff, 1))
cat("[check] plants per survey:",
    tapply(di$plants, di$date, sum), "\n")
cat("[check] BAF30 27 Jun: antagonist", di$DI[di$strain == "BAF30" &
                                               di$group == "Antagonist" &
                                               di$date == "2025/6/27"],
    "vs control", di$DI[di$strain == "BAF30" &
                          di$group == "Pathogen control" &
                          di$date == "2025/6/27"], "\n")

summ <- data.frame(strain = names(mean_eff),
                   mean_efficacy_pct = as.numeric(mean_eff),
                   category = ifelse(names(mean_eff) %in% sup, "suppressive", "promoting"),
                   n_surveys = as.numeric(table(ef$strain)[names(mean_eff)]),
                   row.names = NULL)
summ <- summ[order(summ$category != "suppressive",
                   -summ$mean_efficacy_pct), ]
write.csv(summ, file.path(DIR_OUT, "fig6_field_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("[out] ", file.path(DIR_FIG, "fig6_field_promoting.pdf / .png"), "\n")
cat("[out] ", file.path(DIR_FIG, "fig6_field_suppressive.pdf / .png"), "\n")
cat("[out] ", file.path(DIR_OUT, "fig6_field_summary.csv"), "\n")
