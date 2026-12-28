#!/usr/bin/env Rscript
# =============================================================================
#  Figure S2  Phylum- and family-level composition at maturity
#
#  Draws eight stacked bar panels: for 16S and for ITS, in the root and in the
#  rhizosphere, at the phylum and at the family level, the mean relative
#  abundance of the four symptom classes (Healthy, G, B, BG) in the maturity
#  samples. Taxa are pooled by their last assigned rank, the eight most abundant
#  taxa are shown and the rest enter a single Others bar.
#
#  Input   data/16S/phylum_relative_abundance.csv
#          data/16S/family_relative_abundance.csv
#          data/ITS/phylum_relative_abundance.csv
#          data/ITS/family_relative_abundance.csv
#          each table carries the sample metadata in trailing columns: niche,
#          disease, type, grade, period
#  Output  figures/figS2_16S_root_phylum.png and .pdf, and the seven other
#          combinations, 6.0 x 8.0 cm
#  Usage   Rscript code/figS2_community_composition.R
#
#  The four classes are averaged over the samples within a compartment, so the
#  bars describe the mean community of each class rather than one pooled sample.
# =============================================================================

suppressMessages(library(ggplot2))

## ---- Project root -----------------------------------------------------------
if (!exists("FIGS2_ROOT")) {
  FIGS2_ROOT <- "."
  if (!dir.exists(file.path(FIGS2_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIGS2_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIGS2_ROOT, "data")
DIR_FIG  <- file.path(FIGS2_ROOT, "figures")
dir.create(DIR_FIG, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(DIR_DATA))

set.seed(123)

META_COLS <- c("niche", "disease", "type", "grade", "period", "SampleID", "Others")
TYPES <- c("Healthy", "B", "G", "BG")
NICHE <- c("Root", "Rhizosphere")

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

## ---- Taxonomy labels: keep the last assigned rank, pool the rest ----
clean_name <- function(s) {
  s <- as.character(s)
  if (grepl("f__", s)) {
    out <- sub("\\..*$", "", sub("^.*f__", "", s))
  } else if (grepl("o__", s)) {
    out <- paste0("o:", sub("\\..*$", "", sub("^.*o__", "", s)))
  } else if (grepl("c__", s)) {
    out <- paste0("c:", sub("\\..*$", "", sub("^.*c__", "", s)))
  } else if (grepl("p__", s)) {
    out <- paste0("p:", sub("\\..*$", "", sub("^.*p__", "", s)))
  } else {
    out <- s
  }
  if (out == "" || out == "__" ||
      grepl("__|Incertae|uncultured|Unknown|unknown", out, ignore.case = TRUE)) {
    out <- "unidentified"
  }
  out
}

## ---- Mean composition of each symptom class in one compartment ----
panel_data <- function(path, niche) {
  d <- read.csv(path, row.names = 1, check.names = FALSE, fileEncoding = "UTF-8-BOM")
  meta_cols <- intersect(c(META_COLS, "niche", "disease", "type", "grade", "period"),
                         names(d))
  taxa <- d[, setdiff(names(d), meta_cols), drop = FALSE]
  for (j in seq_along(taxa)) taxa[[j]] <- as.numeric(taxa[[j]])
  taxa[is.na(taxa)] <- 0
  names(taxa) <- vapply(names(taxa), clean_name, "")
  groups <- unique(names(taxa))
  taxa <- as.data.frame(
    do.call(cbind, lapply(groups, function(g) rowSums(taxa[, names(taxa) == g, drop = FALSE])))
  )
  names(taxa) <- groups

  d$type_clean <- toupper(trimws(d$type))
  d$type_clean[d$type_clean %in% c("NO", "NONE", "HEALTHY")] <- "Healthy"
  keep <- d$period == "Maturity" & d$type_clean %in% TYPES & d$niche %in% NICHE
  d <- d[keep, , drop = FALSE]
  taxa <- taxa[keep, , drop = FALSE]

  ni <- d$niche == niche
  tn <- taxa[ni, , drop = FALSE]
  tp <- d$type_clean[ni]
  rs <- rowSums(tn)
  ok <- rs > 0
  tn <- tn[ok, , drop = FALSE] / rs[ok]
  tp <- tp[ok]

  m <- do.call(rbind, lapply(TYPES, function(t) {
    if (t %in% tp) colMeans(tn[tp == t, , drop = FALSE]) else rep(0, ncol(tn))
  }))
  rownames(m) <- TYPES
  rs_m <- rowSums(m)
  m[rs_m > 0, ] <- m[rs_m > 0, ] / rs_m[rs_m > 0]
  m <- m[, colSums(m) > 0, drop = FALSE]

  if (ncol(m) > 8) {
    top <- names(sort(colSums(m), decreasing = TRUE))[1:8]
    plot_m <- cbind(m[, top, drop = FALSE],
                    Others = rowSums(m[, setdiff(colnames(m), top), drop = FALSE]))
  } else {
    plot_m <- m
  }
  df <- as.data.frame(as.matrix(plot_m) * 100)
  df$type <- factor(rownames(df), levels = TYPES)
  df
}

## ---- One stacked bar panel ----
plot_one <- function(df, tag, path) {
  cols <- c("#2E5C8A", "#5B9BD5", "#3AA6A6", "#E6B422", "#D97B29",
            "#7B5EA7", "#B07AA1", "#A8A8A8", "#C4B581")
  n <- ncol(df) - 1
  cols <- cols[seq_len(n)]
  df_long <- do.call(rbind, lapply(names(df)[seq_len(n)], function(tax) {
    data.frame(type = df$type, taxon = tax, value = df[[tax]])
  }))
  df_long$taxon <- factor(df_long$taxon, levels = names(df)[seq_len(n)])
  df_long$value <- pmin(pmax(df_long$value, 0), 100)

  p <- ggplot(df_long, aes(x = type, y = value, fill = taxon)) +
    geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = cols) +
    scale_y_continuous(limits = c(0, 100), expand = c(0, 0),
                       breaks = c(0, 25, 50, 75, 100), oob = scales::squish) +
    labs(x = NULL, y = "Relative abundance (%)", title = tag) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          plot.title = element_text(hjust = 0.5, size = 8),
          axis.text = element_text(size = 7, colour = "black"),
          axis.title = element_text(size = 7),
          axis.text.x = element_text(angle = 0, hjust = 1),
          legend.position = "bottom",
          legend.direction = "horizontal",
          legend.text = element_text(size = 4),
          legend.title = element_blank(),
          legend.key.width = unit(0.15, "cm"),
          legend.spacing.x = unit(0, "cm"),
          legend.key.height = unit(0.2, "cm"),
          legend.margin = margin(t = 0, b = 0, unit = "mm")) +
    guides(fill = guide_legend(nrow = 5, byrow = TRUE))
  save_png(p, path, 6.0, 8)
  ggsave(sub("\\.png$", ".pdf", path), p, width = 6.0, height = 8, units = "cm")
}

## ---- All eight panels ----
run <- function(tag, dir) {
  for (level in c("Phylum", "Family")) {
    for (nic in NICHE) {
      df <- panel_data(file.path(dir, paste0(tolower(level), "_relative_abundance.csv")),
                       nic)
      out <- file.path(DIR_FIG, sprintf("figS2_%s_%s_%s.png", tag, tolower(nic),
                                        tolower(level)))
      plot_one(df, sprintf("%s %s %s", tag, tolower(nic), tolower(level)), out)
      cat("saved:", basename(out), "\n")
    }
  }
}

run("16S", file.path(DIR_DATA, "16S"))
run("ITS", file.path(DIR_DATA, "ITS"))

cat("\n[out] 8 panels in", DIR_FIG, "\n")
