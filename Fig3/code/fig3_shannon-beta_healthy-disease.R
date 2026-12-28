#!/usr/bin/env Rscript
# =============================================================================
#  Figure 3C-3H  Diversity across developmental stages
#
#  Panels C-F are Bray-Curtis PCoA of the bacterial and fungal communities in
#  root and rhizosphere, comparing healthy and root-rot plants across the three
#  stages, with the PERMANOVA and ANOSIM statistics printed inside each panel.
#  Panels G-H are the Shannon diversity of the same samples, as mean and
#  standard error per stage x symptom category x compartment.
#
#  The PERMANOVA and ANOSIM values printed in panels C-F are the same objects
#  that are written to output/fig3_anosim.csv, so panel and table cannot drift
#  apart.
#
#  Input   data/16s_alpha_diversity.csv, data/its_alpha_diversity.csv
#          data/16s_bray_curtis_dist.csv, data/its_bray_curtis_dist.csv
#  Output  figures/fig3_16s_shannon.pdf|png, figures/fig3_its_shannon.pdf|png
#          figures/fig3_16S_PCoA12_root|rhizo.pdf|png
#          figures/fig3_its_PCoA12_root|rhizo.pdf|png
#          figures/fig3_PCoA_legend.pdf|png
#          output/fig3_anosim.csv          PERMANOVA and ANOSIM, four effect
#                                          rows per kingdom x compartment
#          output/fig3_alpha_test.csv      Kruskal-Wallis of the three alpha
#                                          diversity metrics within each
#                                          kingdom x compartment x category
#  Usage   Rscript code/fig3_shannon-beta_healthy-disease.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIG3_ROOT")) {
  FIG3_ROOT <- "."
  if (!dir.exists(file.path(FIG3_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG3_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG3_ROOT, "data")
DIR_OUT  <- file.path(FIG3_ROOT, "output")
DIR_FIG  <- file.path(FIG3_ROOT, "figures")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(agricolae)
  library(vegan)
})

## ---- Analysis settings ------------------------------------------------------
SEED        <- 123
PERMUTATIONS <- 999
NICHE_ORDER <- c("Root", "Rhizosphere")
TYPE_ORDER  <- c("Healthy", "G")
PERIODS     <- c("Seedling", "Podding", "Maturity")
METRICS     <- c("faith_pd", "observed_features", "shannon_entropy")

COL_TYPE    <- c(Healthy = "#B4DEA2", G = "#F7BF6C")
COL_PERIOD  <- c(Seedling = "#F5AB5E", Podding = "#77DCDD", Maturity = "#9C9BE9")
SHAPE_TYPE  <- c(Healthy = 17, G = 16)
SHAPE_NICHE <- c(Root = 16, Rhizosphere = 17)

SHANNON_W <- 8
SHANNON_H <- 6
PCOA_W    <- 6
PCOA_H    <- 6

## Two themes: the diversity panels carry no legend, the PCoA panels drop the
## legend into the shared key written at the end.
ggtheme <- theme_bw(base_family = "sans") +
  theme(
    plot.title        = element_text(hjust = 0.5, size = 10),
    plot.tag          = element_text(size = 10),
    axis.title.y      = element_text(size = 10),
    axis.text         = element_text(size = 10, colour = "black"),
    axis.text.x       = element_text(size = 10),
    strip.text        = element_text(size = 10),
    strip.background  = element_blank(),
    legend.position   = "bottom",
    panel.background  = element_rect(fill = "white", colour = NA),
    panel.grid        = element_blank(),
    panel.border      = element_rect(colour = "black", linewidth = 0.5)
  )

theme_pcoa <- theme_bw(base_family = "sans") +
  theme(
    panel.grid      = element_blank(),
    plot.title      = element_text(hjust = 0.5, size = 8),
    legend.position = "none",
    legend.text     = element_text(size = 8, colour = "black"),
    legend.title    = element_text(size = 8, colour = "black"),
    axis.text       = element_text(size = 8, colour = "black"),
    axis.title      = element_text(size = 8)
  )

save_panel <- function(p, stem, width, height, bg = "white") {
  ggsave(file.path(DIR_FIG, paste0(stem, ".pdf")), p,
         width = width, height = height, units = "cm", bg = bg)
  ## cairo is used explicitly: the default ragg device cannot write to paths that
  ## contain non-ASCII characters.
  ggsave(file.path(DIR_FIG, paste0(stem, ".png")), p,
         width = width, height = height, units = "cm", dpi = 600, bg = bg,
         device = grDevices::png, type = "cairo")
}

## ---- Inputs -----------------------------------------------------------------
## One table per kingdom holds the alpha diversity metrics next to the sample
## annotation; the Bray-Curtis distances sit in a square sample x sample table.
## Symptom category stays a plain character here, because the tables also carry
## the pooled categories B and BG that Fig. 3 does not use; the panels take the
## two-level factor they need from samples_healthy_g().
read_alpha <- function(file) {
  utils::read.csv(file.path(DIR_DATA, file), check.names = FALSE) %>%
    dplyr::mutate(type   = ifelse(type == "No", "Healthy", type),
                  period = factor(period, levels = PERIODS),
                  niche  = factor(niche,  levels = NICHE_ORDER))
}

read_dist <- function(file) {
  utils::read.csv(file.path(DIR_DATA, file), row.names = 1, check.names = FALSE)
}

KINGDOMS <- list(
  `16S` = list(tag   = "16S",
               alpha = read_alpha("16s_alpha_diversity.csv"),
               dist  = read_dist("16s_bray_curtis_dist.csv"),
               label = "Bacteria"),
  ITS   = list(tag   = "ITS",
               alpha = read_alpha("its_alpha_diversity.csv"),
               dist  = read_dist("its_bray_curtis_dist.csv"),
               label = "Fungus")
)

## Only the healthy and root-rot samples enter Fig. 3; the pooled symptom
## categories B and BG are handled in Fig. 2.
samples_healthy_g <- function(alpha) {
  alpha %>%
    dplyr::filter(type %in% TYPE_ORDER, !is.na(shannon_entropy)) %>%
    dplyr::mutate(type = factor(type, levels = TYPE_ORDER))
}

## ---- Panel G-H: Shannon diversity -------------------------------------------
## Mean and standard error per stage x category x compartment. The panels show
## the same four trajectories as Fig. 3A and 3B, so the reader can compare the
## pathogen load with the diversity of the community that carries it.
shannon_panel <- function(alpha, label) {
  ## Symptom category is a factor while the summary is built, which fixes the row
  ## order of the data (healthy before root-rot within each stage) and therefore
  ## the order of the error bars. It is turned back into a character afterwards
  ## so that ggplot orders the four grouped lines alphabetically, as in the
  ## submitted panels.
  sm <- samples_healthy_g(alpha) %>%
    dplyr::group_by(niche, period, type) %>%
    dplyr::summarise(n    = dplyr::n(),
                     mean = mean(shannon_entropy, na.rm = TRUE),
                     se   = sd(shannon_entropy, na.rm = TRUE) / sqrt(dplyr::n()),
                     .groups = "drop") %>%
    dplyr::mutate(type = as.character(type))

  p <- ggplot(sm,
              aes(x = period, y = mean, colour = type, shape = niche,
                  group = interaction(niche, type))) +
    geom_errorbar(aes(ymin = mean - se, ymax = mean + se),
                  width = 0.08, linewidth = 0.5, linetype = "solid") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 4.2) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
    scale_x_discrete(limits = PERIODS, expand = expansion(mult = c(0.05, 0.08))) +
    scale_colour_manual(values = COL_TYPE, drop = FALSE, name = NULL) +
    scale_shape_manual(values = SHAPE_NICHE, name = NULL) +
    labs(x = "", y = "Shannon index", title = label) +
    ggtheme +
    theme(legend.position = "none")
  list(plot = p, summary = sm)
}

## ---- Panels C-F: PCoA -------------------------------------------------------
## The annotation is placed in the corner of each panel that the points leave
## free: top right for bacterial roots, top left for the bacterial rhizosphere,
## bottom left for both fungal panels.
ANNOT_CORNER <- list(
  `16S-Root`        = list(x =  Inf, y =  Inf, hjust =  1.05, vjust =  1.2),
  `16S-Rhizosphere` = list(x = -Inf, y =  Inf, hjust = -0.05, vjust =  1.9),
  `ITS-Root`        = list(x = -Inf, y = -Inf, hjust = -0.05, vjust = -0.1),
  `ITS-Rhizosphere` = list(x = -Inf, y = -Inf, hjust = -0.05, vjust = -0.1)
)

## PERMANOVA is reported for four effects, each from its own fit, as in Fig. 2:
## the joint period + type model, the two single-factor models, and the period x
## type interaction taken from the by-term table. The two ANOSIM tests give the
## marginal effect of stage and of disease status. Reporting only the interaction
## would leave the dominant stage effect out of the table, and its R2 would be an
## increment rather than a share of the total variation.
##
## The interaction fit and the two ANOSIM tests are run first and in their
## original order, so that their p values stay exactly where they were before the
## main-effect fits were added: vegan draws from one stream, and any extra fit
## placed ahead of them would shift every draw that follows.
stage_tests <- function(alpha, dist, tag, niche) {
  ni <- niche
  md <- dplyr::filter(samples_healthy_g(alpha), niche == ni)
  dm <- dist[rownames(dist) %in% md$SampleID,
             colnames(dist) %in% md$SampleID]
  md <- md[match(rownames(dm), md$SampleID), ]
  md$period <- factor(as.character(md$period), levels = PERIODS)
  md$type   <- factor(as.character(md$type),   levels = TYPE_ORDER)

  set.seed(SEED)
  ai <- vegan::adonis2(dm ~ period * type, data = md,
                       permutations = PERMUTATIONS, by = "terms")
  ap <- vegan::anosim(dm, md$period, permutations = PERMUTATIONS)
  at <- vegan::anosim(dm, md$type,   permutations = PERMUTATIONS)

  set.seed(SEED)
  a0 <- vegan::adonis2(dm ~ period + type, data = md,
                       permutations = PERMUTATIONS)
  set.seed(SEED)
  a1 <- vegan::adonis2(dm ~ period, data = md, permutations = PERMUTATIONS)
  set.seed(SEED)
  a2 <- vegan::adonis2(dm ~ type,   data = md, permutations = PERMUTATIONS)

  tab <- data.frame(
    dataset          = tag,
    period           = "Stages",
    subset           = niche,
    effect           = c("overall", "period", "type", "period:type"),
    permanova_design = c("period + type", "period", "type", "period * type"),
    permanova_R2     = round(c(a0["Model", "R2"], a1["Model", "R2"],
                               a2["Model", "R2"], ai["period:type", "R2"]), 3),
    permanova_F      = round(c(a0["Model", "F"], a1["Model", "F"],
                               a2["Model", "F"], ai["period:type", "F"]), 3),
    permanova_p      = c(a0["Model", "Pr(>F)"], a1["Model", "Pr(>F)"],
                         a2["Model", "Pr(>F)"], ai["period:type", "Pr(>F)"]),
    anosim_R         = round(c(NA, ap$statistic, at$statistic, NA), 3),
    anosim_p         = c(NA, ap$signif, at$signif, NA),
    stringsAsFactors = FALSE
  )
  list(table = tab, adonis_joint = a0, adonis_period = a1, adonis_type = a2,
       adonis_inter = ai, anosim_period = ap, anosim_type = at,
       meta = md, dist = dm)
}

## The p values are printed to three decimals, except that anything below 0.001
## is printed as such, which keeps the labels compact inside the panels.
fmt_p <- function(p) ifelse(p < 0.001, "< 0.001", round(p, 3))

## The panel carries the stage effect, which is the effect the figure is about,
## and the two ANOSIM statistics the text quotes. The period x type interaction
## is not printed here: it is never significant, and adding it would push the
## label past the panel edge. It stays in the table and in the caption.
stat_label <- function(res) {
  paste0(
    "PERMANOVA period\n",
    "R\u00b2 = ", round(res$adonis_period["Model", "R2"], 3),
    ", P = ", fmt_p(res$adonis_period["Model", "Pr(>F)"]), "\n",
    "ANOSIM period: R = ", round(res$anosim_period$statistic, 3),
    ", P = ", fmt_p(res$anosim_period$signif), "\n",
    "         type: R = ", round(res$anosim_type$statistic, 3),
    ", P = ", fmt_p(res$anosim_type$signif)
  )
}

pcoa_panel <- function(alpha, dist, tag, label, niche) {
  res <- stage_tests(alpha, dist, tag, niche)
  md  <- res$meta
  dm  <- res$dist

  pcoa  <- stats::cmdscale(dm, k = nrow(dm) - 1, eig = TRUE)
  eig   <- pcoa$eig
  eigtot <- sum(eig[eig > 0])
  sc    <- as.data.frame(vegan::scores(pcoa))[, 1:5]
  names(sc) <- c("PCoA1", "PCoA2", "PCoA3", "PCoA4", "PCoA5")
  xy    <- cbind(md, sc)
  xy$grp <- interaction(xy$period, xy$type, drop = TRUE)

  corner <- ANNOT_CORNER[[paste0(tag, "-", niche)]]

  p <- ggplot(xy, aes(x = PCoA1, y = PCoA2, colour = period, shape = type)) +
    geom_point(alpha = 0.85, size = 2.2) +
    scale_colour_manual(values = COL_PERIOD, name = "Period") +
    scale_shape_manual(values = SHAPE_TYPE, name = NULL) +
    labs(x = paste0("PCoA1 (", round(100 * eig[1] / eigtot, 2), "%)"),
         y = paste0("PCoA2 (", round(100 * eig[2] / eigtot, 2), "%)"),
         title = paste0(label, "-", niche)) +
    annotate("text", x = corner$x, y = corner$y, label = stat_label(res),
             hjust = corner$hjust, vjust = corner$vjust, size = 1.6,
             colour = "black") +
    theme_pcoa

  ## Groups of four or more samples get a 60% confidence ellipse; groups of
  ## three are too small for one and are enclosed by their convex hull instead.
  for (g in levels(xy$grp)) {
    d   <- xy[xy$grp == g, ]
    per <- as.character(d$period[1])
    if (nrow(d) >= 4) {
      p <- p + stat_ellipse(data = d, aes(x = PCoA1, y = PCoA2),
                            geom = "polygon", type = "t", level = 0.6,
                            fill = COL_PERIOD[[per]], colour = COL_PERIOD[[per]],
                            alpha = 0.10, linewidth = 0.5,
                            inherit.aes = FALSE, show.legend = FALSE)
    } else if (nrow(d) == 3) {
      p <- p + geom_polygon(data = d, aes(x = PCoA1, y = PCoA2, group = 1),
                            fill = COL_PERIOD[[per]], colour = COL_PERIOD[[per]],
                            alpha = 0.10, linewidth = 0.5,
                            inherit.aes = FALSE, show.legend = FALSE)
    }
  }
  list(plot = p, tests = res, meta = xy)
}

## ---- Draw C-H ---------------------------------------------------------------
tests_all <- list()
for (k in names(KINGDOMS)) {
  cfg <- KINGDOMS[[k]]

  sh <- shannon_panel(cfg$alpha, cfg$label)
  save_panel(sh$plot, paste0("fig3_", tolower(cfg$tag), "_shannon"),
             SHANNON_W, SHANNON_H)

  for (nic in NICHE_ORDER) {
    pc <- pcoa_panel(cfg$alpha, cfg$dist, cfg$tag, cfg$label, nic)
    save_panel(pc$plot,
               paste0("fig3_", ifelse(cfg$tag == "16S", "16S", "its"),
                      "_PCoA12_", ifelse(nic == "Root", "root", "rhizo")),
               PCOA_W, PCOA_H)
    tests_all[[paste(k, nic)]] <- pc$tests$table
  }
}

## ---- Shared PCoA legend -----------------------------------------------------
## Only the keys are wanted, so the legend is drawn from a single dummy point and
## then extracted; the keys are the ones the four panels use.
leg_plot <- {
  dummy <- expand.grid(PCoA1 = 0, PCoA2 = 0,
                       period = factor(PERIODS, levels = PERIODS),
                       type   = factor(TYPE_ORDER, levels = TYPE_ORDER))
  ggplot(dummy, aes(PCoA1, PCoA2, colour = period, shape = type)) +
    geom_point(size = 3.2, alpha = 0.85) +
    scale_colour_manual(values = COL_PERIOD, name = "Period", breaks = PERIODS) +
    scale_shape_manual(values = SHAPE_TYPE, name = NULL) +
    theme_bw(base_family = "sans") +
    theme(legend.position    = "top",
          legend.box         = "horizontal",
          legend.title       = element_text(size = 8),
          legend.text        = element_text(size = 8),
          legend.key         = element_blank(),
          legend.background  = element_blank(),
          legend.margin      = margin(0, 0, 0, 0),
          plot.background    = element_rect(fill = NA, colour = NA))
}

p_legend <- cowplot::ggdraw(cowplot::get_legend(leg_plot))
ggsave(file.path(DIR_FIG, "fig3_PCoA_legend.pdf"), p_legend,
       width = 8, height = 2.5, units = "cm")
ggsave(file.path(DIR_FIG, "fig3_PCoA_legend.png"), p_legend,
       width = 8, height = 2.5, units = "cm", dpi = 600, bg = "transparent",
       device = grDevices::png, type = "cairo")

## ---- Tables -----------------------------------------------------------------
## PERMANOVA and ANOSIM, one block of four rows per kingdom x compartment.
anosim_tab <- do.call(rbind, tests_all)
anosim_tab <- anosim_tab[, c("dataset", "period", "subset", "effect",
                             "permanova_design", "permanova_R2", "permanova_F",
                             "permanova_p", "anosim_R", "anosim_p")]
utils::write.csv(anosim_tab, file.path(DIR_OUT, "fig3_anosim.csv"), row.names = FALSE)

## Kruskal-Wallis of the three alpha diversity metrics within each kingdom x
## compartment x symptom category, with stage as the grouping variable. The
## statistic and the compact letter display come from the same call, so the
## letters follow the same ranking as the test.
alpha_tab <- do.call(rbind, lapply(names(KINGDOMS), function(k) {
  cfg <- KINGDOMS[[k]]
  a   <- cfg$alpha
  m <- a[a$type %in% TYPE_ORDER & !is.na(a$shannon_entropy), ]

  do.call(rbind, lapply(NICHE_ORDER, function(nic) {
    do.call(rbind, lapply(TYPE_ORDER, function(tp) {
      d <- m[m$niche == nic & m$type == tp, ]
      do.call(rbind, lapply(METRICS, function(met) {
        dm <- d[!is.na(d[[met]]), ]
        g  <- factor(dm$period, levels = PERIODS)
        kw <- agricolae::kruskal(dm[[met]], g, group = TRUE, p.adj = "fdr")
        kt <- stats::kruskal.test(dm[[met]], g)
        data.frame(dataset = cfg$tag,
                   metric  = met,
                   niche   = nic,
                   type    = tp,
                   period  = rownames(kw$groups),
                   letter  = trimws(kw$groups[, "groups"]),
                   chi_sq  = unname(kt$statistic),
                   p_value = kt$p.value,
                   n       = vapply(rownames(kw$groups),
                                    function(per) sum(g == per), integer(1)),
                   stringsAsFactors = FALSE)
      }))
    }))
  }))
}))

## Benjamini-Hochberg within each kingdom x metric block, which is the family of
## four stage comparisons that a reader scans together: two compartments x two
## symptom categories. The long table repeats each comparison once per stage, but
## the repeated values leave the adjustment unchanged.
alpha_tab$p_adj <- NA_real_
for (k in c("16S", "ITS")) {
  for (met in METRICS) {
    i <- alpha_tab$dataset == k & alpha_tab$metric == met
    alpha_tab$p_adj[i] <- stats::p.adjust(alpha_tab$p_value[i], method = "BH")
  }
}
alpha_tab$chi_sq  <- round(alpha_tab$chi_sq, 3)
alpha_tab$p_value <- round(alpha_tab$p_value, 4)
alpha_tab$p_adj   <- round(alpha_tab$p_adj, 4)
alpha_tab <- alpha_tab[, c("dataset", "metric", "niche", "type", "period", "letter",
                           "chi_sq", "p_value", "p_adj", "n")]
utils::write.csv(alpha_tab, file.path(DIR_OUT, "fig3_alpha_test.csv"), row.names = FALSE)

message("Done. Panels in ", DIR_FIG, ", statistics in ", DIR_OUT)
