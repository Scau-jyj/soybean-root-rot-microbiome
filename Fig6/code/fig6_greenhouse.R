#!/usr/bin/env Rscript
# =============================================================================
#  Figure 6  Pot experiment performance of the 12 selected strains
#
#  Draws the mean main root length and the mean disease grade of the pot
#  experiment with standard error and Fisher LSD letters; the same statistics
#  for nodule number are written to the summary table. Letters for all three
#  variables come from a pairwise-consistent compact letter display (see
#  lsd_letters_cld below), which reproduces the groupings in Table S13.
#  The dashed line in the top panels is the mean of the pathogen-only control
#  (GF); treatments sharing no LSD letter with GF are significantly different
#  from it.
#
#  Input   data/pot_disease_grades.csv   per-plant grade, root length, nodules
#  Output  figures/fig6_root_length.pdf / .png            9.0 x 7.0 cm
#          figures/fig6_disease_grade.pdf / .png          9.0 x 7.0 cm
#          output/fig6_greenhouse_summary.csv             mean, SE and letters
#                                                          (grade, root length, nodules)
#  Usage   Rscript code/fig6_greenhouse.R
#
#  Disease grade is scored 0 to 5, so a lower grade is the better outcome; root
#  length and nodule number are read the other way round.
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
  library(ggplot2); library(agricolae); library(multcompView)
})

POT_CSV <- file.path(DIR_DATA, "pot_disease_grades.csv")
stopifnot(file.exists(POT_CSV))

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

d <- read.csv(POT_CSV, stringsAsFactors = FALSE)
cat("plants:", nrow(d), " treatments:", length(unique(d$strain)), "\n")

## Treatment order: CK, GF, then the remaining strains by mean grade, so that
## the two panels read in the same order top to bottom.
gmean <- tapply(d$grade, d$strain, mean)
ord <- c("CK", "GF", names(sort(gmean[setdiff(names(gmean), c("CK", "GF"))])))
d$strain <- factor(d$strain, levels = ord)

## ---- Statistics: mean +/- SE and Fisher LSD letters ----
summ_se <- function(dat, var) {
  m <- tapply(dat[[var]], dat$strain, mean)
  s <- tapply(dat[[var]], dat$strain, sd)
  n <- tapply(dat[[var]], dat$strain, length)
  data.frame(strain = factor(names(m), levels = ord),
             mean = as.numeric(m), se = as.numeric(s) / sqrt(as.numeric(n)),
             n = as.numeric(n))
}
## Pairwise-consistent compact letter display for Fisher LSD. The groups
## returned by LSD.test()$groups can miss a letter for a non-significant pair
## (e.g. BAW69-BG73 for nodules, P = 0.063; BAW69/BL06/BM80 vs BAF31/BAF30 for
## root length, P = 0.050-0.063), so the letter sets are built from the maximal
## cliques of the non-significant pairs, labelled a, b, c ... in order of
## decreasing group mean. Every pair sharing a letter is non-significant and
## every non-significant pair shares a letter. This reproduces the groupings
## reported in Table S13.
lsd_letters_cld <- function(dat, var) {
  fit <- aov(reformulate("strain", var), data = dat)
  mse <- summary(fit)[[1]]$`Mean Sq`[2]
  df  <- df.residual(fit)
  m   <- tapply(dat[[var]], dat$strain, mean)
  n   <- tapply(dat[[var]], dat$strain, length)
  lv  <- names(sort(m, decreasing = TRUE))
  alpha <- 0.05
  tcrit <- qt(1 - alpha / 2, df)
  adj <- setNames(vector("list", length(lv)), lv)
  for (a in lv) {
    adj[[a]] <- lv[vapply(lv, function(b) {
      if (a == b) return(FALSE)
      abs(m[a] - m[b]) <= tcrit * sqrt(mse * (1 / n[a] + 1 / n[b]))
    }, logical(1))]
  }
  bk <- function(R, P, X) {
    if (length(P) == 0 && length(X) == 0) return(list(R))
    out <- list()
    u <- c(P, X)[1]
    for (v in setdiff(P, adj[[u]])) {
      out <- c(out, bk(c(R, v), intersect(P, adj[[v]]), intersect(X, adj[[v]])))
      P <- setdiff(P, v); X <- c(X, v)
    }
    out
  }
  clq <- bk(character(0), lv, character(0))
  clq <- clq[vapply(clq, length, integer(1)) > 1]
  key <- vapply(clq, function(g) paste(sort(g), collapse = ","), character(1))
  clq <- clq[!duplicated(key)]
  clq <- clq[order(-vapply(clq, function(g) mean(m[g]), numeric(1)))]
  lets <- setNames(rep("", length(lv)), lv)
  for (k in seq_along(clq)) {
    lets[clq[[k]]] <- paste0(lets[clq[[k]]], letters[k])
  }
  data.frame(strain = names(m), letter = as.character(lets[names(m)]))
}

se_len <- summ_se(d, "length"); se_len <- merge(se_len, lsd_letters_cld(d, "length"), by = "strain")
se_grd <- summ_se(d, "grade");  se_grd <- merge(se_grd, lsd_letters_cld(d, "grade"),  by = "strain")
se_len$strain <- factor(se_len$strain, levels = ord)
se_grd$strain <- factor(se_grd$strain, levels = ord)

## Nodule number: the same mean +/- SE and Fisher LSD letters, summarised in
## output/fig6_greenhouse_summary.csv (not drawn in Fig. 6).
se_nod <- summ_se(d, "nodules"); se_nod <- merge(se_nod, lsd_letters_cld(d, "nodules"), by = "strain")
se_nod$strain <- factor(se_nod$strain, levels = ord)

## Significance is called against GF, not against a global ranking: a treatment
## counts as different only when it shares no LSD letter with GF, which keeps
## treatments such as BAF29 (ab) from being read as significantly lower.
ref <- as.character(se_grd$letter[se_grd$strain == "GF"])
share <- function(x) vapply(as.character(x), function(z)
  length(intersect(strsplit(z, "")[[1]], strsplit(ref, "")[[1]])) > 0, logical(1))
sig_low <- se_grd[se_grd$mean < se_grd$mean[se_grd$strain == "GF"] &
                    !share(se_grd$letter), c("strain", "mean", "se", "letter")]

## Highlighting applies to the disease grade only. CK carries no pathogen and
## has a significantly lower grade than GF, so it falls in the same class as the
## strains that suppress disease. In the root-length panel no antagonist is
## significantly taller than GF (the closest is BAF31, P = 0.065), so all points
## there share one colour and the legend is dropped.
SIG <- as.character(sig_low$strain)
mkgrp <- function(x) factor(ifelse(as.character(x) %in% SIG, "Lower than GF", "Other"),
                            levels = c("Lower than GF", "Other"))
## No antagonist is taller than GF, so the root-length rows all carry "Other".
se_len$grp <- factor(rep("Other", nrow(se_len)), levels = c("Lower than GF", "Other"))
se_grd$grp <- mkgrp(se_grd$strain)
PAL_G <- c("Lower than GF" = "#E08214", "Other" = "#3B6FB6")
COL_E <- "#3B6FB6"

## ---- Shared specification: size and theme ----
W <- 9.0
H_MAIN <- 7.0

ggtheme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.4, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey20"),
        axis.text.y = element_text(size = 7, colour = "grey20"),
        axis.title  = element_text(size = 8, colour = "black"),
        plot.title  = element_text(size = 8, hjust = 0.5, face = "plain",
                                   colour = "black"),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.background = element_blank(), legend.key.size = unit(2.5, "mm"),
        legend.text = element_text(size = 6.5), legend.title = element_blank(),
        plot.margin = margin(2, 2, 2, 2, "mm"))

ggtheme_h <- ggtheme +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 7, colour = "grey20"),
        axis.text.y = element_text(angle = 0, hjust = 1, size = 7, colour = "grey20"),
        axis.title.y = element_blank())

## ---- Shared plot: vertical mean +/- SE point plot, flipped ----
draw_panel <- function(dat, y_lab, ttl, y_min, y_max, letter_x, highlight = TRUE) {
  refg <- dat$mean[dat$strain == "GF"]
  p <- ggplot(dat, aes(strain, mean, colour = grp)) +
    geom_hline(yintercept = refg, linetype = "dashed", linewidth = 0.3,
               colour = "grey35") +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.16, linewidth = 0.3) +
    geom_point(size = 1.7, shape = 16) +
    geom_text(aes(label = letter), y = letter_x,
              size = 2.2, colour = "grey20", show.legend = FALSE)
  p <- if (highlight) {
    p + scale_colour_manual(values = PAL_G, name = NULL,
                            labels = c("Lower disease grade than GF", "Other"),
                            guide = guide_legend(override.aes = list(size = 2,
                                                                     linetype = NA)))
  } else {
    p + scale_colour_manual(values = c("Lower than GF" = COL_E,
                                       "Other" = COL_E), guide = "none")
  }
  p + scale_y_continuous(limits = c(y_min, y_max), expand = c(0, 0)) +
    coord_flip() +
    labs(x = NULL, y = y_lab, title = ttl) +
    ggtheme_h
}

p_e <- draw_panel(se_len, "Main root length (cm)",
                  "Main root length",
                  10, 21.5, 20.4, highlight = FALSE)
p_f <- draw_panel(se_grd, "Disease grade (0-5)",
                  "Disease severity",
                  0, 5.8, 5.35)

## ---- Write the two panels ----
for (f in list(c("root_length", p_e), c("disease_grade", p_f))) {
  ggsave(file.path(DIR_FIG, paste0("fig6_", f[1], ".pdf")), f[[2]],
         width = W, height = H_MAIN, units = "cm", device = cairo_pdf)
  save_png(f[[2]], file.path(DIR_FIG, paste0("fig6_", f[1], ".png")), W, H_MAIN)
}

## ---- Checks: counts only, nothing drawn ----
cat("\n[check] GF grade:", round(se_grd$mean[se_grd$strain == "GF"], 2),
    " CK grade:", round(se_grd$mean[se_grd$strain == "CK"], 2), "\n")
cat("[check] GF root length:", round(se_len$mean[se_len$strain == "GF"], 2),
    " CK:", round(se_len$mean[se_len$strain == "CK"], 2), "\n")
cat("[check] BAF30 grade / root / nodules:",
    round(se_grd$mean[se_grd$strain == "BAF30"], 2), "/",
    round(se_len$mean[se_len$strain == "BAF30"], 2), "/",
    round(mean(d$nodules[d$strain == "BAF30"], na.rm = TRUE), 2), "\n")
cat("[check] GF nodules:", round(mean(d$nodules[d$strain == "GF"], na.rm = TRUE), 2), "\n")
cat("[check] treatments with grade significantly below GF (LSD):\n")
print(sig_low)
cat("[check] highlighted treatments (grade significantly below GF, CK included):",
    sort(SIG), "\n")

cat("[check] nodule LSD letters:\n")
print(se_nod[order(se_nod$strain), c("strain", "mean", "letter")])
a <- se_grd; a$metric <- "grade"
b <- se_len; b$metric <- "root_length"
cc <- se_nod; cc$metric <- "nodules"; cc$grp <- "Other"
a$strain <- as.character(a$strain); b$strain <- as.character(b$strain); cc$strain <- as.character(cc$strain)
write.csv(rbind(a, b, cc), file.path(DIR_OUT, "fig6_greenhouse_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")
cat("[out] figures/fig6_root_length.pdf / .png, fig6_disease_grade.pdf / .png\n")
cat("[out] ", file.path(DIR_OUT, "fig6_greenhouse_summary.csv"), "\n")
