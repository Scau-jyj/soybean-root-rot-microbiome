#!/usr/bin/env Rscript
# =============================================================================
#  Figure S  Three-method Venn diagram of the core ASVs
#
#  Draws the three-set Venn diagram of the ASV lists selected by the three
#  screening methods and counts each of the seven regions from the lists rather
#  than from hard-coded numbers, so the diagram and its counts cannot drift.
#
#  Input   data/method1_99.csv    ASVs matched by a reproducible inhibitor
#          data/method2_114.csv   stage-wise differential ASVs (core ASVs)
#          data/method3_103.csv   ASVs correlated with pathogen abundance
#  Output  figures/fig6_three_methods.pdf / .png     7.00 x 5.00 cm
#          output/intersections_summary.csv              region counts and ASVs
#  Usage   Rscript code/figS5_three_methods.R
# =============================================================================

if (!requireNamespace("grid", quietly = TRUE)) stop("需要 grid 包")
suppressPackageStartupMessages(library(grid))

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

## The raster device resolves the output path through the C locale, where a
## non-ASCII directory cannot be opened, so the PNG is rendered to an ASCII
## staging path and copied into figures/ afterwards.
save_png <- function(draw, path, w, h, point_size = 7.5) {
  stage <- file.path(Sys.getenv("PUBLIC"), "r_fig_cache")
  dir.create(stage, showWarnings = FALSE, recursive = TRUE)
  tmp <- file.path(stage, basename(path))
  png(tmp, width = w, height = h, units = "cm", res = 600, type = "cairo",
      pointsize = point_size, family = "Arial", bg = "white")
  draw(); invisible(dev.off())
  invisible(file.copy(tmp, path, overwrite = TRUE))
}

A <- read.csv(file.path(DIR_DATA, "method1_99.csv"), stringsAsFactors = FALSE)
B <- read.csv(file.path(DIR_DATA, "method2_114.csv"), stringsAsFactors = FALSE)
C <- read.csv(file.path(DIR_DATA, "method3_103.csv"), stringsAsFactors = FALSE)
sa <- A$ASV; sb <- B$ASV; sc <- C$ASV

## ---- Seven regions ----
r1   <- setdiff(sa, union(sb, sc))            # method 1 only
r2   <- setdiff(sb, union(sa, sc))            # method 2 only
r3   <- setdiff(sc, union(sa, sb))            # method 3 only
r12  <- setdiff(intersect(sa, sb), sc)        # 1 and 2, not 3
r13  <- setdiff(intersect(sa, sc), sb)        # 1 and 3, not 2
r23  <- setdiff(intersect(sb, sc), sa)        # 2 and 3, not 1
r123 <- Reduce(intersect, list(sa, sb, sc))   # all three

n1 <- length(r1);   n2 <- length(r2);   n3 <- length(r3)
n12 <- length(r12); n13 <- length(r13); n23 <- length(r23)
n123 <- length(r123)
nA <- length(sa); nB <- length(sb); nC <- length(sc)
uni <- length(unique(c(sa, sb, sc)))

stopifnot(n1 + n2 + n3 + n12 + n13 + n23 + n123 == uni)
cat(sprintf("A=%d B=%d C=%d union=%d\nregions: %d | %d | %d | %d | %d | %d | %d\n",
            nA, nB, nC, uni, n1, n2, n3, n12, n13, n23, n123))

## ---- Canvas and type size (cm / pt) ----
## The printed panel is 7.0 x 5.0 cm, a wide layout that sits under the tree
## legend. Circles are drawn at radius R, with the two upper circles at
## (-DX, YTOP) and (DX, YTOP) and the lower one at (0, YBOT); the triangle is
## wider and flatter than the original 7.0 x 8.0 cm design so that the diagram
## fills the wide canvas while all seven regions stay large enough to label.
## Set names and their sizes are written on one line above and below the
## diagram.
W <- 7.0; H <- 5.0
PS <- 7.5
R <- 1.50; DX <- 1.15; YTOP <- 0.40; YBOT <- -0.58
CEX_N <- 8.0 / 7.5      # counts, 8 pt
CEX_L <- 6.5 / 7.5      # set labels, 6.5 pt

## ---- Circle centres: A upper left, B upper right, C below ----
cx <- c(-DX, DX, 0)
cy <- c(YTOP, YTOP, YBOT)

## ---- Muted triple that stays distinguishable in grayscale, no red or green ----
COL <- c("#0095FF",   # muted blue
         "#FAAE5F",   # ochre
         "#AA66EB")   # grey violet
ALPHA <- 0.22

## ---- Position of each count ----
lab <- data.frame(
  n = c(n1, n2, n3, n12, n13, n23, n123),
  x = c(-1.65, 1.65, 0.00, 0.00, -0.58, 0.58, 0.00),
  y = c( 0.75, 0.75, -1.45, 1.14, -0.18, -0.18, 0.28)
)

## ---- Set labels, one line each ----
cat_lab <- data.frame(
  text = c(sprintf("Strain-anchored (n = %d)", nA),
           sprintf("Differential ASVs (n = %d)", nB),
           sprintf("Pathogen-correlated ASVs (n = %d)", nC)),
  x = c(-1.42, 1.42, 0),
  y = c(YTOP + R + 0.24, YTOP + R + 0.24, YBOT - R - 0.22),
  stringsAsFactors = FALSE
)

draw_venn <- function() {
  grid.newpage()
  pushViewport(viewport(xscale = c(-W / 2, W / 2), yscale = c(-H / 2, H / 2)))
  grid.rect(gp = gpar(fill = "white", col = NA))
  ## C first, then A and B, so that overlapping areas accumulate naturally
  for (i in c(3, 1, 2)) {
    grid.circle(x = cx[i], y = cy[i], r = R, default.units = "native",
                gp = gpar(fill = adjustcolor(COL[i], alpha.f = ALPHA),
                          col = adjustcolor(COL[i], alpha.f = 0.85),
                          lwd = 0.8))
  }
  for (i in seq_len(nrow(lab))) {
    grid.text(lab$n[i], x = lab$x[i], y = lab$y[i], default.units = "native",
              gp = gpar(cex = CEX_N, col = "grey15", fontfamily = "sans"))
  }
  for (i in seq_len(nrow(cat_lab))) {
    grid.text(cat_lab$text[i], x = cat_lab$x[i], y = cat_lab$y[i],
              default.units = "native",
              gp = gpar(cex = CEX_L, col = "black", fontfamily = "sans"))
  }
  popViewport()
}

cairo_pdf(file.path(DIR_FIG, "fig6_three_methods.pdf"),
          width = W / 2.54, height = H / 2.54, pointsize = PS, family = "Arial")
draw_venn(); invisible(dev.off())

save_png(draw_venn, file.path(DIR_FIG, "fig6_three_methods.png"), W, H)

## ---- Region table, written from the same lists ----
## ASVs are listed in ascending numeric order in every region, so that the table
## does not depend on the row order of the three input lists.
ord_asv <- function(v) v[order(as.integer(sub("^ASV_", "", v)))]
regions <- data.frame(
  region = c("M1 only", "M2 only", "M3 only", "M1+M2", "M1+M3", "M2+M3",
             "M1+M2+M3", "union"),
  description = c("method 1 only", "method 2 only", "method 3 only",
                  "methods 1 and 2, absent from method 3",
                  "methods 1 and 3, absent from method 2",
                  "methods 2 and 3, absent from method 1",
                  "shared by all three methods",
                  "union of the three methods"),
  n_ASV = c(n1, n2, n3, n12, n13, n23, n123,
            n1 + n2 + n3 + n12 + n13 + n23 + n123),
  ASVs = c(paste(ord_asv(r1), collapse = ";"), paste(ord_asv(r2), collapse = ";"),
           paste(ord_asv(r3), collapse = ";"), paste(ord_asv(r12), collapse = ";"),
           paste(ord_asv(r13), collapse = ";"), paste(ord_asv(r23), collapse = ";"),
           paste(ord_asv(r123), collapse = ";"), ""),
  stringsAsFactors = FALSE
)
write.csv(regions, file.path(DIR_OUT, "intersections_summary.csv"),
          row.names = FALSE)

cat("[out] ", file.path(DIR_FIG, "fig6_three_methods.pdf / .png"), "\n")
cat("[out] ", file.path(DIR_OUT, "intersections_summary.csv"), "\n")
