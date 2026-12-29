#!/usr/bin/env Rscript
# =============================================================================
#  Figure 4  Core-ASV association with the two pathogen signals
#
#  Spearman rank correlation between each core ASV and the relative abundance of
#  Fusarium and of the Athelia signal, computed separately for each pathogen x
#  compartment x developmental-stage block. Samples of all symptom categories are
#  pooled within a block. Correlations use sample-level relative abundances.
#
#  Benjamini-Hochberg correction is applied within each pathogen x compartment x
#  stage block, across the ASVs tested in that block. Associations with
#  |rho| >= 0.4 and q < 0.05 are retained for the summary table and for the
#  matching step that follows.
#
#  Input   data/16s_ASV_table.csv
#          data/16s_ASV_taxonomy.csv
#          data/dadou16s_root_0.005core_ASV.csv
#          data/dadou16s_0.005rhiz_core_ASV.csv
#          data/pathogen_genes_relative_abundance.csv
#          data/ASV.fasta
#  Output  output/fig4_asv_allstat.csv
#          output/fig4_asv_block_summary.csv
#          output/fig4_asv_associations_sig.csv
#          output/fig4_sig_ASV.fasta
#  Usage   Rscript code/fig4_core_asv_association.R
# =============================================================================

suppressPackageStartupMessages(library(Biostrings))

## ---- Project root -----------------------------------------------------------
if (!exists("FIG4_ROOT")) {
  FIG4_ROOT <- "."
  if (!dir.exists(file.path(FIG4_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG4_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG4_ROOT, "data")
DIR_OUT  <- file.path(FIG4_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

RHO_MIN <- 0.4
Q_MAX   <- 0.05

## ---- Inputs -----------------------------------------------------------------
asv_tab <- read.csv(file.path(DIR_DATA, "16s_ASV_table.csv"),
                    row.names = 1, check.names = FALSE)
asv_tab <- asv_tab[, vapply(asv_tab, is.numeric, logical(1)), drop = FALSE]
asv_tab <- as.matrix(asv_tab)
storage.mode(asv_tab) <- "double"
asv_tab[is.na(asv_tab)] <- 0
asv_rel <- sweep(asv_tab, 2, pmax(colSums(asv_tab), 1), "/")
rm(asv_tab)

core_root <- read.csv(file.path(DIR_DATA, "dadou16s_root_0.005core_ASV.csv"),
                      stringsAsFactors = FALSE)$asv
core_rhiz <- read.csv(file.path(DIR_DATA, "dadou16s_0.005rhiz_core_ASV.csv"),
                      stringsAsFactors = FALSE)$asv
cat("core ASV: root", length(core_root), " rhizosphere", length(core_rhiz), "\n")
cat("core overlap:", length(intersect(core_root, core_rhiz)),
    " union:", length(union(core_root, core_rhiz)), "\n")

patho <- read.csv(file.path(DIR_DATA, "pathogen_genes_relative_abundance.csv"),
                  row.names = 1, check.names = FALSE)
ids <- intersect(colnames(asv_rel), rownames(patho))
cat("samples shared by the ASV table and the pathogen table:", length(ids), "\n")
asv_rel <- asv_rel[, ids, drop = FALSE]
patho   <- patho[ids, , drop = FALSE]

## ---- Spearman with the t approximation, ties handled by ranking --------------
spearman_fast <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]; n <- length(x)
  if (n < 5 || length(unique(x)) < 2 || length(unique(y)) < 2)
    return(c(rho = NA_real_, p = NA_real_, n = n))
  rho <- suppressWarnings(cor(rank(x), rank(y)))
  if (!is.finite(rho)) return(c(rho = NA_real_, p = NA_real_, n = n))
  if (abs(rho) >= 1) return(c(rho = rho, p = 0, n = n))
  tt <- rho * sqrt((n - 2) / (1 - rho^2))
  c(rho = rho, p = 2 * stats::pt(-abs(tt), df = n - 2), n = n)
}

## ---- Blocks: pathogen x compartment x developmental stage -------------------
asv_res <- list()
for (pg in c("Fusarium", "Athelia")) {
  for (nc in c("Root", "Rhizosphere")) {
    asv_here <- intersect(if (nc == "Root") core_root else core_rhiz, rownames(asv_rel))
    for (bl in c("Seedling", "Podding", "Maturity", "All")) {
      sel <- patho$niche == nc
      if (bl != "All") sel <- sel & patho$period == bl
      if (sum(sel, na.rm = TRUE) < 5) next
      X <- asv_rel[asv_here, sel, drop = FALSE]
      X <- X[rowSums(X > 0) >= 4, , drop = FALSE]
      if (!nrow(X)) next
      y <- patho[[pg]][sel]
      r <- t(vapply(rownames(X), function(a) spearman_fast(X[a, ], y), numeric(3)))
      asv_res[[length(asv_res) + 1]] <- data.frame(
        pathogen = pg, niche = nc, block = bl, taxon = rownames(X),
        rho = r[, "rho"], p = r[, "p"], n = r[, "n"], m = nrow(X),
        stringsAsFactors = FALSE)
      cat("  ", pg, nc, bl, " n =", sum(sel), " ASV =", nrow(X), "\n")
    }
  }
}
asv_res <- do.call(rbind, asv_res)

## BH within each block, across the ASVs tested in that block
key <- paste(asv_res$pathogen, asv_res$niche, asv_res$block)
asv_res$q_block <- NA_real_
for (k in unique(key)) asv_res$q_block[key == k] <- p.adjust(asv_res$p[key == k], method = "BH")
asv_res$sig <- !is.na(asv_res$rho) & !is.na(asv_res$q_block) &
  abs(asv_res$rho) >= RHO_MIN & asv_res$q_block < Q_MAX

## ---- Taxonomy ---------------------------------------------------------------
tx <- read.csv(file.path(DIR_DATA, "16s_ASV_taxonomy.csv"), stringsAsFactors = FALSE)
idx <- match(asv_res$taxon, tx$ASV_ID)
cat("taxonomy matched:", sum(!is.na(idx)), "/", nrow(asv_res), "\n")
for (cl in c("Phylum", "Class", "Order", "Family", "Genus")) {
  v <- as.character(tx[[cl]][idx])
  v[is.na(v)] <- ""
  v <- trimws(sub("^\\s*[a-z]__", "", v))
  v[v %in% c("uncultured", "unclassified", "unknown", "uncultured_bacterium")] <- ""
  asv_res[[cl]] <- v
}

write.csv(asv_res, file.path(DIR_OUT, "fig4_asv_allstat.csv"), row.names = FALSE)

## ---- Significant associations ----------------------------------------------
sig <- asv_res[asv_res$sig, ]
sig <- sig[order(sig$pathogen,
                 factor(sig$niche, levels = c("Root", "Rhizosphere")),
                 match(sig$block, c("Seedling", "Podding", "Maturity", "All")),
                 -abs(sig$rho)), ]

## P values are reported to three decimals; a value that would round to 0.000
## is written <0.001. The cut is therefore 0.0005, not 0.001, so that a q of
## 0.00058 is reported as 0.001 rather than as below the reporting limit.
fmt_p <- function(x) ifelse(is.na(x), NA_character_,
                            ifelse(x < 0.0005, "<0.001", sprintf("%.3f", x)))

tab <- data.frame(
  `ASV ID`      = sig$taxon,
  Phylum        = sig$Phylum,
  Class         = sig$Class,
  Order         = sig$Order,
  Family        = sig$Family,
  Genus         = sig$Genus,
  Pathogen      = sig$pathogen,
  Compartment   = sig$niche,
  `Stage block` = sig$block,
  n             = sig$n,
  m             = sig$m,
  rho           = sprintf("%.3f", sig$rho),
  P             = fmt_p(sig$p),
  `q (BH)`      = fmt_p(sig$q_block),
  check.names   = FALSE, stringsAsFactors = FALSE)

write.csv(tab, file.path(DIR_OUT, "fig4_asv_associations_sig.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")

## ---- Block summary ----------------------------------------------------------
summ <- do.call(rbind, lapply(split(asv_res, list(asv_res$pathogen, asv_res$niche, asv_res$block),
                                    drop = TRUE), function(s) data.frame(
  Pathogen = s$pathogen[1], Compartment = s$niche[1], `Stage block` = s$block[1],
  n = s$n[1], m = s$m[1], N_pairs = sum(s$sig, na.rm = TRUE),
  N_ASV = length(unique(s$taxon[s$sig])), check.names = FALSE)))
summ <- summ[order(summ$Pathogen, summ$Compartment,
                   match(summ$`Stage block`, c("Seedling", "Podding", "Maturity", "All"))), ]
write.csv(summ, file.path(DIR_OUT, "fig4_asv_block_summary.csv"), row.names = FALSE,
          fileEncoding = "UTF-8")
cat("\n--- block summary ---\n"); print(summ, row.names = FALSE)

cat("\nunique significant ASVs:", length(unique(sig$taxon)),
    " rows:", nrow(sig), "\n")
cat("per pathogen ASV:",
    paste(names(table(unique(sig[, c("taxon", "pathogen")])$pathogen)),
          table(unique(sig[, c("taxon", "pathogen")])$pathogen), collapse = "  "), "\n")

## ---- Sequences of the significant ASVs, used by the matching step -----------
fa <- readDNAStringSet(file.path(DIR_DATA, "ASV.fasta"))
names(fa) <- sub("\\s.*$", "", names(fa))
keep <- intersect(unique(sig$taxon), names(fa))
cat("sequences found:", length(keep), "/", length(unique(sig$taxon)), "\n")
writeXStringSet(fa[keep], file.path(DIR_OUT, "fig4_sig_ASV.fasta"))
cat("length range of these ASVs:", range(width(fa[keep])), "\n")

## =============================================================================
##  ASV-level panels
##  Rows are the significant ASVs of the given pathogen (q < 0.05): 88 for
##  Athelia and 18 for Fusarium at |rho| >= 0.4, 14 for Athelia at |rho| >= 0.6.
##  Geometry follows the genus-level panels
##  (code/fig4_pathogen-family_spearman.R): 0.8 cm columns, 0.4 cm gap between
##  the two compartments, the same fonts and the same blue-white-yellow rho
##  scale, grey = not tested; device width 10.35 cm. Row labels are the ASV ID
##  followed by the genus in italics.
##  The 0.6 panel (rho06, formal) prints the Spearman rho of every tested cell
##  to two decimals, with the significance stars appended where they apply; rows
##  are 0.36 cm high so that the printed values stay legible. The two 0.4 panels
##  were the earlier compact version (every cell outlined in thin white, stars
##  only, rho carried by the colour): they are kept as reference material and are
##  not part of the submitted figure.
## =============================================================================

suppressPackageStartupMessages({
  library(grid)
  library(circlize)
  library(ComplexHeatmap)
})

DIR_FIG <- file.path(FIG4_ROOT, "figures")
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

ASV_SHOW_RHO <- RHO_MIN   # same |rho| as the significant associations
NA_COL       <- "grey94"

## Geometry shared with code/fig4_pathogen-family_spearman.R --------------------
ASV_WIDTH <- 10.35   # cm, device width of the genus-level panels
ASV_COL_W <- 0.8     # cm per column, as COL_W in the genus script
ASV_ROW_H <- 0.30    # cm per row, compact style of the 0.4 reference panels
ASV_ROW_H_VAL <- 0.36  # cm per row, 0.6 panel with printed rho values
FS_ROW <- 3.8; FS_COL <- 7; FS_COL_TITLE <- 9; FS_STAR <- 4.2; FS_PANEL <- 9
FS_VAL <- 4.2        # rho printed in the 0.6 panel

## Genus shown after the ASV ID. Abbreviations follow the genus-level panels:
## the two very long combined genus names do not fit the label area at this
## font size. ASVs without a genus assignment are labelled "unclassified"
## (their family is not a genus and is deliberately not substituted).
ASV_GENUS_ABBR <- c(
  "Burkholderia-Caballeronia-Paraburkholderia"         = "BCP group",
  "Allorhizobium-Neorhizobium-Pararhizobium-Rhizobium" = "Allorhizobium-N. group")

asv_genus <- function(g) {
  if (is.na(g) || !nzchar(trimws(g))) return("Unclassified")
  g <- trimws(g)
  if (g %in% names(ASV_GENUS_ABBR)) g <- ASV_GENUS_ABBR[[g]]
  g
}

asv_stage <- c("Seedling", "Podding", "Maturity", "All")
asv_niche <- c("Root", "Rhizosphere")
asv_cols  <- paste(rep(asv_niche, each = length(asv_stage)),
                   rep(asv_stage, length(asv_niche)), sep = "_")
asv_split <- factor(rep(asv_niche, each = length(asv_stage)), levels = asv_niche)
asv_clab  <- rep(asv_stage, length(asv_niche))

build_asv_panel <- function(pg, rho_cut = ASV_SHOW_RHO) {
  keep <- asv_res$pathogen == pg & asv_res$sig & abs(asv_res$rho) >= rho_cut
  ids  <- sort(unique(asv_res$taxon[keep]))
  if (!length(ids)) return(NULL)
  dd  <- asv_res[asv_res$pathogen == pg & asv_res$taxon %in% ids, , drop = FALSE]
  key <- paste(dd$niche, dd$block, sep = "_")
  rho_w <- q_w <- matrix(NA_real_, nrow = length(ids), ncol = length(asv_cols),
                         dimnames = list(ids, asv_cols))
  rho_w[cbind(match(dd$taxon, ids), match(key, asv_cols))] <- dd$rho
  q_w[cbind(match(dd$taxon, ids), match(key, asv_cols))]   <- dd$q_block
  star_w <- matrix("", dimnames = dimnames(rho_w), nrow = nrow(rho_w), ncol = ncol(rho_w))
  for (i in seq_len(nrow(rho_w))) for (j in seq_len(ncol(rho_w))) {
    r <- rho_w[i, j]; q <- q_w[i, j]
    if (!is.na(r) && !is.na(q) && abs(r) >= RHO_MIN && q < Q_MAX)
      star_w[i, j] <- if (q < 0.001) "***" else if (q < 0.01) "**" else "*"
  }
  rmx <- apply(abs(rho_w), 1, function(z) if (all(is.na(z))) -Inf else max(z, na.rm = TRUE))
  ord <- order(-rmx, rownames(rho_w))
  rho_w <- rho_w[ord, , drop = FALSE]; star_w <- star_w[ord, , drop = FALSE]

  ## Row labels: ASV ID in plain text, genus in italics (as in the genus panels)
  genus <- vapply(asv_res$Genus[match(rownames(rho_w), asv_res$taxon)], asv_genus,
                  character(1))
  lab <- lapply(seq_along(genus), function(i) {
    id <- paste0(rownames(rho_w)[i], " ")
    if (genus[i] == "Unclassified") bquote(plain(paste(.(id), "Unclassified")))
    else bquote(paste(.(id), italic(.(genus[i]))))
  })
  list(rho = rho_w, star = star_w, lab = as.expression(lab))
}

asv_probe <- function(ht, W, H) {
  f <- tempfile(fileext = ".png")
  png(f, width = W, height = H, units = "cm", res = 200)
  ComplexHeatmap::draw(ht)
  dev.off()
  im <- png::readPNG(f); h <- dim(im)[1]; w <- dim(im)[2]
  g <- (im[, , 1] + im[, , 2] + im[, , 3]) / 3
  d <- g < 0.985
  rr <- which(rowSums(d) > 0); cc <- which(colSums(d) > 0)
  unlink(f)
  c(l = (cc[1] - 1) / w * W, r = (w - cc[length(cc)]) / w * W,
    t = (rr[1] - 1) / h * H, b = (h - rr[length(rr)]) / h * H,
    empty = length(rr) == 0)
}

asv_col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("#9998FF", "white", "#EDC10B"))

asv_draw <- function(m, pg, stem, rho_cut, show_rho = FALSE) {
  n <- nrow(m$rho)
  row_h <- if (show_rho) ASV_ROW_H_VAL else ASV_ROW_H
  ht <- ComplexHeatmap::Heatmap(
    m$rho, col = asv_col_fun, na_col = NA_COL,
    cluster_rows = FALSE, cluster_columns = FALSE,
    column_split = asv_split, column_title = asv_niche,
    column_labels = asv_clab, column_gap = grid::unit(0.4, "cm"),
    row_names_side = "left",
    row_labels = m$lab,
    row_names_gp = grid::gpar(fontsize = FS_ROW),
    column_names_gp = grid::gpar(fontsize = FS_COL),
    column_names_rot = 45,
    column_title_gp = grid::gpar(fontsize = FS_COL_TITLE),
    show_heatmap_legend = FALSE,
    width  = grid::unit(ASV_COL_W * ncol(m$rho), "cm"),
    height = grid::unit(row_h * n, "cm"),
    cell_fun = function(j, i, x, y, w2, h2, fill) {
      v <- m$rho[i, j]
      if (is.na(v)) return(invisible(NULL))
      grid::grid.rect(x, y, w2, h2, gp = grid::gpar(col = "white", lwd = 0.15, fill = NA))
      st <- m$star[i, j]
      if (show_rho) {
        lbl <- if (nzchar(st)) paste0(sprintf("%.2f", v), st) else sprintf("%.2f", v)
        grid::grid.text(lbl, x, y,
                        gp = grid::gpar(fontsize = FS_VAL,
                                        col = if (nzchar(st)) "black" else "grey35"))
      } else if (nzchar(st)) {
        grid::grid.text(st, x, y, gp = grid::gpar(fontsize = FS_STAR, fontface = "bold"))
      }
    })

  W <- ASV_WIDTH
  lo <- 3; hi <- 48
  for (i in 1:8) {
    mid <- (lo + hi) / 2
    p <- asv_probe(ht, W, mid)
    if (p["empty"] == 0 && p["t"] >= 0.65 && p["b"] >= 0.30) hi <- mid else lo <- mid
  }
  H <- hi
  p <- asv_probe(ht, W, H)
  title_y <- 1 - (p["t"] / H) / 2
  cat("ASV PANEL", stem, " n =", n, " |rho| >=", rho_cut,
      " W =", round(W, 2), " H =", round(H, 2),
      " l/r =", round(p["l"], 2), "/", round(p["r"], 2), "\n")

  pdf(file.path(DIR_FIG, paste0(stem, ".pdf")), width = W / 2.54, height = H / 2.54)
  ComplexHeatmap::draw(ht)
  grid::grid.text(pg, x = 0.5, y = title_y, gp = grid::gpar(fontsize = FS_PANEL, fontface = "italic"))
  dev.off()

  png(file.path(DIR_FIG, paste0(stem, ".png")), width = W, height = H, units = "cm", res = 600)
  ComplexHeatmap::draw(ht)
  grid::grid.text(pg, x = 0.5, y = title_y, gp = grid::gpar(fontsize = FS_PANEL, fontface = "italic"))
  dev.off()
  invisible(c(W = W, H = H))
}

## Panels are written at two thresholds: the formal 0.6 set (stem suffixed
## _rho06), which prints rho in every tested cell, and the earlier 0.4 set
## (file stems unchanged), kept as reference material only. Fusarium has no
## significant ASV at |rho| >= 0.6 (its largest |rho| is 0.532), so the formal
## cut yields an Athelia panel only.
for (cut in c(ASV_SHOW_RHO, 0.6)) {
  tag <- if (isTRUE(all.equal(cut, ASV_SHOW_RHO))) "" else
    paste0("_rho", sprintf("%02d", round(cut * 10)))
  show_val <- !isTRUE(all.equal(cut, ASV_SHOW_RHO))
  for (pg in c("Athelia", "Fusarium")) {
    m <- build_asv_panel(pg, cut)
    if (!is.null(m))
      asv_draw(m, pg, paste0("fig4_ASV_", pg, tag), cut, show_rho = show_val)
  }
}
