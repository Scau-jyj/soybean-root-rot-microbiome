#!/usr/bin/env Rscript
# =============================================================================
#  Figure S6  Per-plant disease grade, nodule number and main-root length
#
#  Draws the three per-plant distributions behind the treatment means of
#  Figure 5: the disease grade scored 0 to 5, the nodule number and the main
#  root length of every plant in the pot experiment. Boxes show the median and
#  interquartile range, whiskers extend to 1.5 times the interquartile range,
#  and the points are the individual plants.
#
#  Input   data/pot_disease_grades.csv   per-plant grade, root length, nodules
#  Output  figures/figS6a_disease-grade.pdf / .png   9.0 x 5.0 cm
#          figures/figS6b_nodule.pdf / .png          9.0 x 5.0 cm
#          figures/figS6c_root-length.pdf / .png     9.0 x 5.0 cm
#          output/figS6_per_plant_summary.csv        median, IQR and n
#  Usage   Rscript code/figS6_per_plant.R
#
#  Panels are lettered A (disease grade), B (nodule number) and C (main root
#  length); the treatment order is the one used in Figure 5, CK, GF and then the
#  remaining strains by mean grade. Disease grade is scored 0 to 5, so a lower
#  grade is the better outcome; nodule number and root length are read the other
#  way round.
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIGS6_ROOT")) {
  FIGS6_ROOT <- "."
  if (!dir.exists(file.path(FIGS6_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIGS6_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIGS6_ROOT, "data")
DIR_FIG  <- file.path(FIGS6_ROOT, "figures")
DIR_OUT  <- file.path(FIGS6_ROOT, "output")
for (d in c(DIR_FIG, DIR_OUT)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(DIR_DATA))

suppressPackageStartupMessages(library(ggplot2))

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

## Treatment order as in Figure 5: CK, GF, then the remaining strains by mean
## grade, so that the three panels and the two Figure 5 panels read alike.
gmean <- tapply(d$grade, d$strain, mean)
ord <- c("CK", "GF", names(sort(gmean[setdiff(names(gmean), c("CK", "GF"))])))
d$strain <- factor(d$strain, levels = ord)

## ---- Shared specification: size, seed and theme ----
## The points are spread by a random jitter, so the seed is fixed to make the
## exported raster reproducible.
set.seed(20261214)

W <- 9.0
H <- 5.0

ggtheme <- theme_bw(base_size = 8, base_family = "sans") +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(linewidth = 0.4, colour = "grey25"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 7, colour = "grey20"),
        axis.text.y = element_text(size = 7, colour = "grey20"),
        axis.title  = element_text(size = 8, colour = "black"),
        plot.title  = element_text(size = 8, hjust = 0.5, face = "plain",
                                   colour = "black"),
        plot.margin = margin(2, 2, 2, 2, "mm"))

## ---- One per-plant panel ----
draw_s <- function(dat, var, y_lab, ttl) {
  ggplot(dat, aes(strain, .data[[var]])) +
    geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.22,
                 fill = "#EAF0F8", colour = "#1F6FB4") +
    geom_jitter(width = 0.14, size = 1.2, alpha = 0.35,
                colour = "#1F6FB4", stroke = 0) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
    labs(x = NULL, y = y_lab, title = ttl) +
    ggtheme
}

p_a <- draw_s(d, "grade",   "Disease grade (0-5)",    "Per-plant disease grade")
p_b <- draw_s(d, "nodules", "Nodule number",          "Per-plant nodule number")
p_c <- draw_s(d, "length",  "Main root length (cm)",  "Per-plant main root length")

## ---- Write the three panels ----
## The point pattern is drawn from one seeded stream, so the three panels are
## rendered in the order in which they were first drawn (disease grade, main root
## length, nodule number) and only the file name carries the panel letter.
panels <- list(a = c("a_disease-grade", p_a),
               b = c("b_nodule", p_b),
               c = c("c_root-length", p_c))
render_order <- c("a", "c", "b")

for (k in render_order) {
  f <- panels[[k]]
  ggsave(file.path(DIR_FIG, paste0("figS6", f[1], ".pdf")), f[[2]],
         width = W, height = H, units = "cm", device = cairo_pdf)
  save_png(f[[2]], file.path(DIR_FIG, paste0("figS6", f[1], ".png")), W, H)
}

## ---- Per-treatment summary: median, interquartile range and plant count ----
summ <- function(var, metric) {
  do.call(rbind, lapply(ord, function(s) {
    x <- d[[var]][d$strain == s]
    q <- quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE, names = FALSE)
    data.frame(strain = s, metric = metric, n = length(x),
               median = q[2], q1 = q[1], q3 = q[3],
               mean = mean(x, na.rm = TRUE), stringsAsFactors = FALSE)
  }))
}
out <- rbind(summ("grade", "disease_grade"), summ("nodules", "nodule_number"),
             summ("length", "main_root_length_cm"))
write.csv(out, file.path(DIR_OUT, "figS6_per_plant_summary.csv"),
          row.names = FALSE, fileEncoding = "UTF-8")

cat("\n[check] plants per treatment:\n"); print(table(d$strain))
cat("[check] median grade by treatment:\n")
print(round(tapply(d$grade, d$strain, median), 2))
cat("\n[out] figures/figS6a_disease-grade, figS6b_nodule, figS6c_root-length\n")
cat("[out] ", file.path(DIR_OUT, "figS6_per_plant_summary.csv"), "\n")
