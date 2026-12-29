#!/usr/bin/env Rscript
# =============================================================================
#  Figure 6  Strain-collection phylogeny
#
#  Draws the circular neighbour-joining tree of the 620 isolates that carry a
#  usable 16S sequence, annotated at the tips by family, by the strength of
#  antagonism against Fusarium, and by whether the isolate also inhibits
#  Sclerotium rolfsii. The screening funnel counts (658 -> 114 -> 83 -> 27 -> 12)
#  are reported in the figure legend rather than drawn on the canvas.
#
#  The panel is drawn from the exported tree geometry and the annotation sheet
#  only; it reads neither the correlation nor the matching outputs of Fig. 4.
#
#  Input   data/tree/tips.csv                 tip angle, depth and draw order
#          data/tree/internal.csv             internal-node geometry
#          data/tree/tip_family.csv           family assignment per tip
#          data/tree/meta.txt                 root node and maximum depth
#          data/tree/F5_tree_annotations.csv  antagonism class and core-set flag
#  Output  figures/fig6_strain_tree.pdf / .png          19.2 x 10.0 cm
#  Usage   Rscript code/fig6_strain_tree.R
#
#  The tree geometry is the exported layout of the neighbour-joining tree built
#  from the 16S sequences of the collection, so this script reproduces the drawn
#  tree but does not rebuild the alignment or the tree itself.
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
dir.create(DIR_FIG, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(file.path(DIR_DATA, "tree")))

RAW <- file.path(DIR_DATA, "tree")
tips <- read.csv(file.path(RAW, "tips.csv"),     stringsAsFactors = FALSE)
nint <- read.csv(file.path(RAW, "internal.csv"), stringsAsFactors = FALSE)
fam  <- read.csv(file.path(RAW, "tip_family.csv"), stringsAsFactors = FALSE)
ann  <- read.csv(file.path(RAW, "F5_tree_annotations.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE)
meta <- readLines(file.path(RAW, "meta.txt"))
maxd <- as.numeric(sub("maxd=", "", meta[grep("^maxd=", meta)]))
root <- as.integer(sub("root=", "", meta[grep("^root=", meta)]))

## Tip geometry joined to family and to the antagonism and core-set annotation,
## then restored to the angular order in which the tips were exported.
tr <- merge(tips[, c("name", "angle", "depth", "order")],
            fam[, c("name", "family")], by = "name")
tr <- merge(tr, ann[, c("strain", "fusarium_cat", "core12")],
            by.x = "name", by.y = "strain", all.x = TRUE)
tr <- tr[order(tr$order), ]
n  <- nrow(tr)

FAMCOL <- c(Bacillaceae = "#4E79A7", Enterobacteriaceae = "#F28E2B",
            Pseudomonadaceae = "#59A14F", Burkholderiaceae = "#B07AA1",
            Sphingomonadaceae = "#FF9DA7", Rhizobiaceae = "#9C755F",
            Sphingobacteriaceae = "#E15759", Microbacteriaceae = "#EDC948",
            Xanthomonadaceae = "#76B7B2", Oxalobacteraceae = "#AF7AA1",
            Paenibacillaceae = "#BAB0AC", Alcaligenaceae = "#7FC97F",
            "Other families" = "#B4B4B4", Unclassified = "#DCDCDC")
FUSCOL <- c(strongest = "#B71C1C", strong = "#E53935", weak = "#EF9A9A")
FUSCEX <- c(strongest = 1.45, strong = 1.10, weak = 0.76)
STARCOL <- "#C62828"

## Colours come only from FAMCOL, that is, from the 12 families named in the
## legend plus the two pooled categories, so that no tip carries a colour the
## legend does not declare.
fcol_of <- function(f) {
  if (f %in% names(FAMCOL)) return(FAMCOL[[f]])
  if (f %in% c("Unclassified", "Unassigned", "nan", ""))
    return(FAMCOL[["Unclassified"]])
  FAMCOL[["Other families"]]
}
fam_group <- function(f) {
  if (f %in% names(FAMCOL)) f
  else if (f %in% c("Unclassified", "Unassigned", "nan", "")) "Unclassified"
  else "Other families"
}

## ---- Polar geometry: radius 0.25 to 1.0, clockwise from twelve o'clock ----
R_IN <- 0.25; R_OUT <- 1.0
rad_of <- function(d) R_IN + (d / maxd) * (R_OUT - R_IN)
pa     <- function(a) pi / 2 - a
get_int <- function(i) {
  k <- match(i, nint$idx)
  if (is.na(k)) NULL else nint[k, ]
}

draw_tree <- function() {
  draw_sub <- function(idx, th_p, r_p) {
    nd <- get_int(idx)
    if (is.null(nd)) return(invisible(NULL))
    th_c <- pa(nd$angle); r_c <- rad_of(nd$depth)
    aa <- seq(min(th_p, th_c), max(th_p, th_c), length.out = 60)
    lines(r_p * cos(aa), r_p * sin(aa), col = "#D0D0D0", lwd = 0.5)
    segments(r_p * cos(th_c), r_p * sin(th_c),
             r_c * cos(th_c), r_c * sin(th_c), col = "#D0D0D0", lwd = 0.5)
    draw_sub(as.integer(nd$child1_idx), th_c, r_c)
    draw_sub(as.integer(nd$child2_idx), th_c, r_c)
  }
  rnd <- get_int(root)
  draw_sub(as.integer(rnd$child1_idx), pa(rnd$angle), rad_of(rnd$depth))
  draw_sub(as.integer(rnd$child2_idx), pa(rnd$angle), rad_of(rnd$depth))

  ## Tip radii in the family colour and the family arcs outside them
  r_ali <- 1.045
  for (i in seq_len(n)) {
    th <- pa(tr$angle[i]); r_t <- rad_of(tr$depth[i])
    segments(r_t * cos(th), r_t * sin(th), r_ali * cos(th), r_ali * sin(th),
             col = fcol_of(tr$family[i]), lwd = 0.75)
  }
  frun <- vapply(tr$family, fam_group, character(1))
  st <- 1
  for (i in 2:(n + 1)) {
    if (i > n || frun[i] != frun[st]) {
      if (i - 1 > st) {
        th0 <- pa(tr$angle[st]); th1 <- pa(tr$angle[i - 1])
        aa <- seq(min(th0, th1), max(th0, th1),
                  length.out = max(8, abs(th1 - th0) * 200))
        lines(r_ali * cos(aa), r_ali * sin(aa),
              col = fcol_of(tr$family[st]), lwd = 2.8)
      }
      st <- i
    }
  }
  ## Two reference circles: the antagonism ring and the core-set ring
  th <- seq(0, 2 * pi, length.out = 400)
  for (rr in c(1.12, 1.30)) lines(rr * cos(th), rr * sin(th),
                                  col = "#BDBDBD", lwd = 0.7, lty = 3)
  invisible(NULL)
}

draw_marks <- function() {
  R1 <- 1.12; R2 <- 1.30
  for (i in seq_len(n)) {
    a  <- pa(tr$angle[i])
    lv <- tr$fusarium_cat[i]
    if (!is.na(lv) && lv %in% names(FUSCEX))
      points(R1 * cos(a), R1 * sin(a), pch = 21, cex = FUSCEX[lv],
             col = "white", bg = FUSCOL[lv], lwd = 0.5)
    if (isTRUE(as.logical(tr$core12[i])))
      points(R2 * cos(a), R2 * sin(a), pch = 8, cex = 1.40,
             col = STARCOL, lwd = 1.0)
  }
}

## Screening funnel counts, reported in the figure legend
fun_stage <- c("Collection", "Primary", "Secondary", "High", "Core")
fun_val   <- c(658, 114, 83, 27, 12)

## ===================== Circular NJ tree and legend ===========================
## 19.2 x 10.0 cm: the tree on the left (9.98 cm wide), the legend as a compact
## two-column block in the upper-right corner, leaving the lower-right area free
## for the three-method Venn diagram that is placed beside the tree in Fig. 6.
## Both parts are drawn at the size the panel is printed at, so the title is
## set at 10 pt and the legend at 8 pt.
W_A <- 19.2; H_A <- 10.0
PS_A <- 10

draw_a <- function() {
  par(family = "Arial", ps = PS_A, mgp = c(1.45, 0.32, 0))
  split.screen(rbind(
    c(0.000, 0.520, 0.000, 1.000),   # tree
    c(0.530, 1.000, 0.020, 0.995)    # legend, upper-right corner only
  ))

  ## The tree: limits set outside the circle, with a narrow band at the top for
  ## the title so that the core-set stars are not overlapped.
  screen(1, new = TRUE)
  par(mai = c(0.02, 0.02, 0.02, 0.02), xpd = FALSE)
  plot(NA, xlim = c(-1.42, 1.42), ylim = c(-1.42, 1.54), asp = 1,
       axes = FALSE, xlab = "", ylab = "")
  draw_tree(); draw_marks()
  text(0, 1.495, "Culture-collection phylogeny (n = 620, 16S NJ)",
       cex = 10.0 / PS_A)

  ## Legend: a compact block in the upper-right corner. Coordinates are in cm
  ## within the legend screen (9.02 x 9.75 cm). The 14 families are set in two
  ## columns of seven rows; the antagonism and core-set marks follow below.
  screen(2, new = TRUE)
  par(mai = c(0.01, 0.01, 0.01, 0.01), xpd = NA)
  plot.new(); plot.window(c(0, 9.02), c(0, 9.75))
  text(0, 9.55, "Family and antagonism", adj = c(0, 0.5), cex = 9.0 / PS_A)

  fam <- names(FAMCOL)
  dy  <- 0.36
  y0  <- 9.00
  for (i in seq_along(fam)) {
    col <- (i - 1) %/% 7
    row <- (i - 1) %% 7
    xx  <- c(0, 4.50)[col + 1]
    yy  <- y0 - row * dy
    rect(xx, yy - 0.14, xx + 0.34, yy + 0.14,
         col = FAMCOL[fam[i]], border = NA)
    text(xx + 0.48, yy, fam[i], adj = c(0, 0.5), cex = 8.0 / PS_A)
  }

  ## One row per entry: the three antagonist levels stacked, then the
  ## S. rolfsii mark.
  y <- y0 - 7 * dy - 0.30
  for (cg in c("strongest", "strong", "weak")) {
    points(0.17, y, pch = 21, cex = FUSCEX[cg] * 0.82,
           col = "white", bg = FUSCOL[cg], lwd = 0.5)
    text(0.48, y, "Fusarium", adj = c(0, 0.5), cex = 8.0 / PS_A, font = 3)
    w1 <- strwidth("Fusarium", cex = 8.0 / PS_A, font = 3)
    text(0.48 + w1, y, paste0(" antagonist, ", cg),
         adj = c(0, 0.5), cex = 8.0 / PS_A)
    y <- y - dy
  }
  points(0.17, y, pch = 8, cex = 1.40 * 0.82, col = STARCOL, lwd = 0.9)
  text(0.66, y, "Also inhibits ", adj = c(0, 0.5), cex = 8.0 / PS_A)
  w2 <- strwidth("Also inhibits ", cex = 8.0 / PS_A)
  text(0.66 + w2, y, "S. rolfsii", adj = c(0, 0.5), cex = 8.0 / PS_A, font = 3)

  close.screen(all.screens = TRUE)
}

## ---- Write the panel at 600 dpi ----
cairo_pdf(file.path(DIR_FIG, "fig6_strain_tree.pdf"), width = W_A / 2.54,
          height = H_A / 2.54, family = "Arial")
draw_a(); invisible(dev.off())
png(file.path(DIR_FIG, "fig6_strain_tree.png"), width = W_A, height = H_A,
    units = "cm", res = 600, type = "cairo", family = "Arial", bg = "white")
draw_a(); invisible(dev.off())

## ---- Checks: counts only, nothing drawn ----
cat("\n[check] tips on tree:", n, "\n")
fc <- sort(table(tr$family), decreasing = TRUE)
print(head(fc, 12))
cat("[check] Unclassified tips (tip_family):", sum(tr$family == "Unclassified"), "\n")
cat("[check] Fusarium antagonist dots:",
    table(factor(tr$fusarium_cat, levels = c("strongest", "strong", "weak")),
          useNA = "no"), "\n")
cat("[check] tested but no inhibition (no dot):", sum(tr$fusarium_cat %in% "none", na.rm = TRUE),
    " unassayed:", sum(is.na(tr$fusarium_cat)), "\n")
cat("[check] core strains marked:", sum(as.logical(tr$core12), na.rm = TRUE), "\n")
cat("[check] funnel counts (reported in legend):",
    paste(fun_stage, fun_val, sep = "=", collapse = " -> "), "\n")
cat("[out] ", file.path(DIR_FIG, "fig6_strain_tree.pdf"), " / .png\n")
