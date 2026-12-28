#!/usr/bin/env Rscript
# =============================================================================
#  Figure S4  Genera enriched in healthy or root-rot (G) plants
#
#  LEfSe was run separately for every developmental stage and compartment,
#  comparing healthy plants (No) with root-rot plants (G), with LDA >= 2 and
#  alpha = 0.05. This script draws one dot per genus, stage and compartment
#  (facets: root and rhizosphere; bacterial and fungal results in two files).
#  Dot size gives the LEfSe LDA score and dot colour gives the signed LogMax:
#  negative (green), enriched in healthy plants; positive (orange), enriched
#  in root-rot (G) plants. The size legend and the colour bar are written as
#  standalone legend files beside the panels.
#
#  The LEfSe step itself ran outside this script; its six significant-result
#  files per kingdom are kept in data/ so that the figure can be redrawn
#  without the ASV tables.
#
#  Input   data/bacteria/{root,rhizo}_{seed,pod,matur}_No_vs_G_LDA2.significant.res
#          data/fungi/{root,rhizo}_{seed,pod,matur}_No_vs_G_LDA2.significant.res
#  Output  figures/figS4_lefse_dot_{bacteria,fungi}.pdf|png
#          figures/figS4_lefse_dotlegend_{bacteria,fungi}.pdf|png
#  Usage   Rscript code/figS4_lefse_dot.R
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
  library(purrr)
})

## cowplot is not part of the tidyverse; check before it is needed deep inside the loop
if (!requireNamespace("cowplot", quietly = TRUE)) {
  stop("package 'cowplot' is needed for the standalone legend; run install.packages('cowplot')")
}

options(stringsAsFactors = FALSE)

## Keep incidental drawing (for example while cowplot extracts a legend) off
## disk; otherwise R opens a default device and leaves an Rplots.pdf behind.
if (!interactive()) grDevices::pdf(file = NULL)

## ---- Project root -----------------------------------------------------------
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

in_dir  <- file.path(FIG_ROOT, "data")
out_dir <- file.path(FIG_ROOT, "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

PANEL_W_CM <- 2.38   # width of each facet panel (Root, Rhizosphere), same in both figures
ROW_CM     <- 0.30   # vertical pitch per genus
FS         <- 7      # axis text size

periods <- c("Seedling", "Podding", "Maturity")
stage_map <- c(seed = "Seedling", pod = "Podding", matur = "Maturity")
comps   <- c("root", "rhizo")
comp_label <- c(root = "Root", rhizo = "Rhizosphere")

## Green for healthy-enriched genera, orange for G-enriched genera, white at 0.
## The five colours sit at these positions of the colour scale; the zero is
## fixed at 0.5 so that the two directions are symmetric.
col_low  <- "#1B7837"
col_mid  <- "#D9F0D3"
col_zero <- "#F7F7F7"
col_mid2 <- "#FEE0B6"
col_high <- "#D95F0E"
col_vec  <- c(col_low, col_mid, col_zero, col_mid2, col_high)
col_pos  <- c(0, 0.35, 0.5, 0.65, 1)

## Genus-rank labels that are named genera although they carry digits; every
## other alphanumeric label (Subgroup_10, P3OB_42, ADurb_Bin063_1, TK10 and
## the like) is an uncharacterized placeholder and is left out.
keep_digit <- c("Clostridium_sensu_stricto_5", "Clostridium_sensu_stricto_9",
                "Clostridium_sensu_stricto_12", "Ellin6055", "Ellin6067")

## Short labels used in the panel for the multi-genus groups and for the
## names that need a space instead of the SILVA underscore.
genus_display <- c(
  "Allorhizobium_Neorhizobium_Pararhizobium_Rhizobium" = "ANPR group",
  "Burkholderia_Caballeronia_Paraburkholderia"         = "BCP group",
  "Methylobacterium_Methylorubrum"                     = "Methylobacterium",
  "Clostridium_sensu_stricto_5"                        = "Clostridium sensu stricto 5",
  "Clostridium_sensu_stricto_9"                        = "Clostridium sensu stricto 9",
  "Clostridium_sensu_stricto_12"                       = "Clostridium sensu stricto 12",
  "Candidatus_Berkiella"                               = "Candidatus Berkiella",
  "Candidatus_Paracaedibacter"                         = "Candidatus Paracaedibacter",
  "Candidatus_Solibacter"                              = "Candidatus Solibacter"
)

expected_files <- function() {
  unlist(lapply(comps, function(cp) {
    paste0(cp, "_", names(stage_map), "_No_vs_G_LDA2.significant.res")
  }))
}

read_set <- function(dir) {
  files <- list.files(dir, pattern = "_No_vs_G_LDA2\\.significant\\.res$", full.names = TRUE)
  found <- sort(basename(files))
  want  <- sort(expected_files())
  if (!identical(found, want)) {
    stop(sprintf("files in %s do not match the expected six: %s",
                 dir, paste0(want, collapse = ", ")), call. = FALSE)
  }
  purrr::map_dfr(sort(files), function(f) {
    base <- sub("_No_vs_G_LDA2\\.significant\\.res$", "", basename(f))
    df <- read.delim(f, header = FALSE, sep = "\t", quote = "", comment.char = "",
                     colClasses = "character", fill = FALSE)
    if (ncol(df) != 5) {
      stop(sprintf("%s: expected 5 columns, found %d", basename(f), ncol(df)))
    }
    colnames(df) <- c("Taxa", "LogMax", "Group", "LDA", "p_val")
    cp <- sub("_.*$", "", base)
    st <- sub("^[^_]+_", "", base)
    if (!cp %in% comps) stop(sprintf("%s: unknown compartment '%s'", basename(f), cp))
    if (!st %in% names(stage_map)) stop(sprintf("%s: unknown stage '%s'", basename(f), st))
    df$Comp  <- cp
    df$Stage <- st
    df
  })
}

## A genus label that repeats its own family, order, class or phylum name is a
## propagated higher-rank name (for example g__Anaerolineae below c__Anaerolineae
## or g__Fimbriimonadaceae below f__Fimbriimonadaceae), not a genus.
is_propagated <- function(taxa) {
  parts  <- strsplit(taxa, ".", fixed = TRUE)[[1]]
  g      <- sub("^g__", "", parts[grepl("^g__", parts)])
  higher <- sub("^[dpcof]__", "", parts[grepl("^[dpcof]__", parts)])
  length(g) > 0 && any(higher == g)
}

prep <- function(dir) {
  raw <- read_set(dir)
  odd_group <- setdiff(unique(raw$Group), c("", "No", "G"))
  if (length(odd_group) > 0) {
    stop(sprintf("[%s] unexpected values in the group column: %s",
                 dir, paste(odd_group, collapse = ", ")), call. = FALSE)
  }

  d <- raw %>%
    dplyr::filter(Group %in% c("No", "G")) %>%
    dplyr::filter(stringr::str_detect(Taxa, "g__"),
                  !stringr::str_detect(Taxa, "s__")) %>%
    dplyr::mutate(LDA    = suppressWarnings(as.numeric(LDA)),
                  LogMax = suppressWarnings(as.numeric(LogMax)))
  if (anyNA(d$LDA) || anyNA(d$LogMax)) {
    stop(sprintf("[%s] a significant genus row has a non-numeric LDA or LogMax value",
                 dir), call. = FALSE)
  }

  d <- d %>%
    dplyr::mutate(
      Phylum = stringr::str_remove(stringr::str_extract(Taxa, "p__[^.|]+"), "^p__"),
      Genus  = stringr::str_remove(stringr::str_extract(Taxa, "g__[^|.]+"), "^g__")
    ) %>%
    dplyr::filter(!is.na(Genus), Genus != "") %>%
    dplyr::filter(!purrr::map_lgl(Taxa, is_propagated)) %>%
    dplyr::filter(!stringr::str_detect(
      stringr::str_to_lower(Genus),
      "^(uncultured|unidentified|unclassified|unknown|norank|metagenome|ambiguous)")) %>%
    dplyr::filter(!stringr::str_detect(Genus, "[0-9]") | Genus %in% keep_digit) %>%
    dplyr::mutate(Genus = ifelse(Genus %in% names(genus_display),
                                 unname(genus_display[Genus]), Genus)) %>%
    dplyr::mutate(Phylum = ifelse(is.na(Phylum) | Phylum == "", "Others", Phylum))

  dup <- d %>%
    dplyr::count(Comp, Stage, Genus) %>%
    dplyr::filter(n > 1)
  if (nrow(dup) > 0) {
    stop(sprintf("[%s] duplicate genus rows in one comparison: %s",
                 dir, paste(dup$Genus, collapse = ", ")), call. = FALSE)
  }

  d <- d %>%
    dplyr::mutate(
      SignedLogMax = dplyr::if_else(Group == "G", LogMax, -LogMax),
      Comp   = factor(unname(comp_label[Comp]), levels = c("Root", "Rhizosphere")),
      Period = factor(unname(stage_map[Stage]), levels = periods)
    )
  if (anyNA(d$Comp) || anyNA(d$Period)) {
    stop(sprintf("[%s] could not map every compartment or stage to a panel", dir), call. = FALSE)
  }
  d
}

## Order genera by phylum (largest first), then by compartment and earliest
## stage, so the dots form a monotone staircase rather than a scatter.
order_genera <- function(d) {
  first <- d %>%
    dplyr::mutate(pr = as.integer(Period), cr = as.integer(Comp)) %>%
    dplyr::group_by(Genus, Phylum) %>%
    dplyr::summarise(cr = min(cr), pr = min(pr), lda = max(LDA), .groups = "drop")
  phy_rank <- first %>%
    dplyr::count(Phylum, sort = TRUE) %>%
    dplyr::pull(Phylum)
  first %>%
    dplyr::mutate(Phylum = factor(Phylum, levels = phy_rank)) %>%
    dplyr::arrange(Phylum, cr, pr, dplyr::desc(lda)) %>%
    dplyr::pull(Genus) %>%
    rev()
}

## Axis labels: genus names in italics; the two multi-genus groups and the
## word Candidatus in roman type.
axis_expr <- function(g) {
  if (g %in% c("ANPR group", "BCP group")) return(g)
  if (startsWith(g, "Candidatus ")) {
    return(bquote("Candidatus " * italic(.(sub("^Candidatus ", "", g)))))
  }
  bquote(italic(.(g)))
}

fill_scale <- function(lim) {
  scale_fill_gradientn(
    colours  = col_vec,
    values   = col_pos,
    limits   = c(-lim, lim),
    breaks   = seq(-lim, lim, by = 2),
    oob      = scales::squish,
    na.value = "grey80",
    guide    = "none",
    name     = "LogMax"
  )
}

size_scale <- function() {
  scale_size_manual(
    values = c(low = 1.10, mid = 1.80, high = 2.50),
    labels = c("2\u20133", "3\u20134", "\u2265 4"),
    drop   = FALSE,
    name   = "LDA score"
  )
}

## Fix the two facet panels (Root and Rhizosphere) to the same physical width in
## both figures, so that the dot columns of the bacterial and fungal panels have
## an identical scale; the y-axis label column keeps its natural width, hence
## the total width differs between the two figures.
fix_panel_width <- function(p, panel_w) {
  g <- ggplotGrob(p)
  lay <- g$layout
  w <- grid::convertWidth(g$widths, "cm", valueOnly = TRUE)
  cols <- sort(unique(lay$l[grepl("^panel", lay$name)]))
  if (length(cols) != 2) stop(sprintf("expected 2 facet panels, found %d", length(cols)))
  g$widths[cols] <- grid::unit(rep(panel_w, length(cols)), "cm")
  list(g = g, width = sum(w) - sum(w[cols]) + length(cols) * panel_w)
}

make_dot <- function(dir, tag) {
  d <- prep(dir)
  if (nrow(d) == 0) {
    stop(sprintf("[%s] no rows survived filtering; check in_dir, file names and the genus regex", tag))
  }
  d$LDA_class <- cut(d$LDA, breaks = c(-Inf, 3.0, 4.0, Inf), right = FALSE,
                     labels = c("low", "mid", "high"))
  lim  <- ceiling(max(abs(d$SignedLogMax)))
  ylev <- order_genera(d)
  d$Genus <- factor(d$Genus, levels = ylev)
  n_row <- length(ylev)

  cat(sprintf("[%s] genera %d, dots %d (No %d, G %d), colour limits +/-%g\n",
              tag, n_row, nrow(d), sum(d$Group == "No"), sum(d$Group == "G"), lim))

  p <- ggplot(d, aes(x = Period, y = Genus)) +
    geom_point(aes(size = LDA_class, fill = SignedLogMax), shape = 21,
               colour = "grey30", stroke = 0.10) +
    facet_grid(~ Comp) +
    size_scale() +
    fill_scale(lim) +
    scale_y_discrete(labels = as.expression(lapply(ylev, axis_expr)),
                     expand = expansion(add = 0.45)) +
    scale_x_discrete(expand = expansion(add = 0.30)) +
    theme_bw(base_size = FS, base_family = "sans") +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "grey30", linewidth = 0.3),
      strip.background = element_blank(),
      strip.text = element_text(size = FS + 1.5, face = "plain", margin = margin(b = 1)),
      axis.text.y  = element_text(size = FS, colour = "black"),
      axis.text.x  = element_text(size = FS + 0.5, colour = "black", angle = 45, hjust = 1),
      axis.title = element_blank(),
      axis.ticks.y = element_blank(),
      axis.ticks.x = element_line(linewidth = 0.3),
      axis.ticks.length = unit(1, "mm"),
      panel.spacing.x = unit(2, "mm"),
      legend.position = "none",
      plot.margin = margin(2, 2, 2, 2, unit = "mm"),
      text = element_text(colour = "black")
    )

  fig_h_cm <- n_row * ROW_CM + 1.3
  gt <- fix_panel_width(p, PANEL_W_CM)
  ## cairo is used explicitly: the default ragg device cannot write to paths
  ## that contain non-ASCII characters.
  ggsave(file.path(out_dir, paste0("figS4_lefse_dot_", tag, ".pdf")), gt$g,
         width = gt$width, height = fig_h_cm, units = "cm", device = cairo_pdf)
  ggsave(file.path(out_dir, paste0("figS4_lefse_dot_", tag, ".png")), gt$g,
         width = gt$width, height = fig_h_cm, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")
  cat(sprintf("  page %.2f x %.2f cm (panel %.2f cm each)\n", gt$width, fig_h_cm, PANEL_W_CM))

  ## Standalone legend. The size key comes from a dummy plot. The colour bar is
  ## drawn as its own raster panel, because guide_colourbar fails to build under
  ## ggplot2 4.0 on this Windows/R installation. Both panels use fill_scale(), so
  ## the bar follows exactly the colours of the dots.
  p_lg <- ggplot(d, aes(x = Period, y = Genus)) +
    geom_point(aes(size = LDA_class, fill = SignedLogMax), shape = 21,
               colour = "grey30", stroke = 0.10) +
    size_scale() +
    fill_scale(lim) +
    guides(size = guide_legend(order = 1,
                               override.aes = list(fill = "grey40", colour = "grey30"))) +
    theme_bw(base_size = FS) +
    theme(legend.key = element_blank(),
          legend.text = element_text(size = FS - 0.5),
          legend.title = element_text(size = FS),
          legend.key.height = unit(3.6, "mm"),
          legend.key.width  = unit(4.0, "mm"))
  lg <- cowplot::get_legend(p_lg)
  lw <- grid::convertWidth(sum(lg$widths), "cm", valueOnly = TRUE) + 0.10
  lh <- grid::convertHeight(sum(lg$heights), "cm", valueOnly = TRUE) + 0.10

  ## The colour bar carries a label at each end of the scale: Healthy at the
  ## negative (green) end and G at the positive (orange) end.
  bar_df <- data.frame(x = seq(-lim, lim, length.out = 256))
  bar_w <- 3.2
  p_bar <- ggplot(bar_df, aes(x = x)) +
    geom_tile(aes(y = 0.31, fill = x), width = (2 * lim) / 255 * 1.02, height = 0.62) +
    annotate("text", x = -lim, y = 0.86, label = "Healthy", hjust = 0,
             size = (FS - 0.5) / .pt, colour = col_low) +
    annotate("text", x = lim, y = 0.86, label = "G", hjust = 1,
             size = (FS - 0.5) / .pt, colour = col_high) +
    scale_fill_gradientn(
      colours = col_vec,
      values  = col_pos,
      limits  = c(-lim, lim),
      oob     = scales::squish,
      guide   = "none"
    ) +
    scale_x_continuous(breaks = seq(-lim, lim, by = 2), expand = expansion(add = 0)) +
    scale_y_continuous(limits = c(0, 1), expand = expansion(add = 0)) +
    labs(x = "LogMax", y = NULL) +
    theme_minimal(base_size = FS) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(size = FS - 0.5),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.title.x = element_text(size = FS),
          axis.ticks.x = element_line(linewidth = 0.3),
          axis.ticks.length.x = unit(0.8, "mm"),
          plot.margin = margin(1, 1, 1, 1, unit = "mm"))

  leg <- cowplot::plot_grid(lg, p_bar, nrow = 1, rel_widths = c(lw, bar_w))
  tot_w <- lw + bar_w + 0.10
  tot_h <- max(lh, 2.0)
  ggsave(file.path(out_dir, paste0("figS4_lefse_dotlegend_", tag, ".pdf")), leg,
         width = tot_w, height = tot_h, units = "cm", device = cairo_pdf)
  ggsave(file.path(out_dir, paste0("figS4_lefse_dotlegend_", tag, ".png")), leg,
         width = tot_w, height = tot_h, units = "cm", dpi = 600,
         device = grDevices::png, type = "cairo")

  invisible(p)
}

make_dot(file.path(in_dir, "bacteria"), "bacteria")
make_dot(file.path(in_dir, "fungi"), "fungi")

cat("\nfiles written to", normalizePath(out_dir), ":\n")
print(sort(list.files(out_dir, pattern = "^figS4_lefse")))
