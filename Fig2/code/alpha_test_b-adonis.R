#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2  Community-level test statistics
#
#  PERMANOVA and ANOSIM of Bray-Curtis dissimilarities at maturity, and
#  Kruskal-Wallis tests of alpha diversity among symptom categories, for the
#  bacterial (16S) and fungal (ITS) datasets. These are the numerical values
#  quoted for PERMANOVA and ANOSIM in Fig. 2E and 2F and in the Results.
#
#  The stage-resolved counterpart of this script (Fig. 3) is provided with the
#  Fig. 3 code, so that each figure has its own self-contained pipeline.
#
#  Input   data/16s_metadata.csv, data/its-metadata.csv
#          data/16s_bray_curtis_dist.csv, data/its_bray_curtis_dist.csv
#          data/16s_alpha_diversity.csv, data/its_alpha_diversity.csv
#  Output  output/fig2_anosim.csv    one row per test: dataset, period, subset
#                                    (All, Root, Rhizosphere), effect, the design
#                                    behind the PERMANOVA R2, that R2, F and P,
#                                    then the ANOSIM R and P for the same factor
#          output/fig2_alpha_test.csv
#  Usage   Rscript code/alpha_test_b-adonis.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIG2_ROOT")) {
  FIG2_ROOT <- "."
  if (!dir.exists(file.path(FIG2_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG2_ROOT <- ".."
    } else {
      stop("Run this script from the project root, or call it through run_all.R.",
           call. = FALSE)
    }
  }
}

suppressPackageStartupMessages({
  library(vegan)
  library(agricolae)
})

DIR_DATA <- file.path(FIG2_ROOT, "data")
DIR_OUT  <- file.path(FIG2_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

SEED    <- 123
PERMUT  <- 999
METRICS <- c("faith_pd", "observed_features", "shannon_entropy")

set.seed(SEED)

## ---- Input ------------------------------------------------------------------
metaB <- utils::read.csv(file.path(DIR_DATA, "16s_metadata.csv"),
                         check.names = FALSE, fileEncoding = "UTF-8-BOM")
metaF <- utils::read.csv(file.path(DIR_DATA, "its-metadata.csv"),
                         check.names = FALSE, fileEncoding = "UTF-8-BOM")
names(metaB)[1] <- "SampleID"
names(metaF)[names(metaF) == "sample-id"] <- "SampleID"

distB <- utils::read.csv(file.path(DIR_DATA, "16s_bray_curtis_dist.csv"),
                         row.names = 1, check.names = FALSE)
distF <- utils::read.csv(file.path(DIR_DATA, "its_bray_curtis_dist.csv"),
                         row.names = 1, check.names = FALSE)

## =============================================================================
##  1) PERMANOVA and ANOSIM at maturity
## =============================================================================
## One row per test result. The four PERMANOVA rows of the All subset come from
## four separate fits: a joint type + niche model, two one-factor models and one
## by-term interaction model. permanova_design records which fit produced the R2
## on that row, so no cell has to be read two ways. ANOSIM has its own columns
## because its statistic is an R rather than an R2, and because it is run one
## factor at a time.
rows <- list()

add_test <- function(dataset, subset, effect, design,
                     R2 = NA_real_, Fv = NA_real_, p = NA_real_,
                     anosim_R = NA_real_, anosim_p = NA_real_) {
  rows[[length(rows) + 1]] <<- data.frame(
    dataset          = dataset,
    period           = "Maturity",
    subset           = subset,
    effect           = effect,
    permanova_design = design,
    permanova_R2     = round(R2, 3),
    permanova_F      = round(Fv, 3),
    permanova_p      = p,
    anosim_R         = round(anosim_R, 3),
    anosim_p         = anosim_p,
    stringsAsFactors = FALSE)
}

run_permanova <- function(tag, dist, meta) {

  ## Maturity samples, all four symptom categories and both compartments
  m   <- meta[meta$period == "Maturity", ]
  ids <- rownames(dist)[rownames(dist) %in% m$SampleID]
  mm  <- m[match(ids, m$SampleID), ]
  DM  <- dist[ids, ids]
  D   <- as.dist(DM)
  mm$type  <- factor(mm$type,  levels = c("Healthy", "G", "B", "BG"))
  mm$niche <- factor(mm$niche, levels = c("Root", "Rhizosphere"))

  set.seed(SEED)
  a0 <- as.data.frame(vegan::adonis2(D ~ type + niche, data = mm, permutations = PERMUT))
  set.seed(SEED)
  a1 <- as.data.frame(vegan::adonis2(D ~ type, data = mm, permutations = PERMUT))
  set.seed(SEED)
  a2 <- as.data.frame(vegan::adonis2(D ~ niche, data = mm, permutations = PERMUT))
  set.seed(SEED)
  ai <- as.data.frame(vegan::adonis2(D ~ type * niche, data = mm, permutations = PERMUT,
                                     by = "terms"))

  ## ANOSIM is run without an explicit seed on purpose: vegan draws its own
  ## permutations here and the reported P is a Monte Carlo estimate on 999
  ## permutations, which is reproducible as part of this fixed sequence.
  an_ty <- vegan::anosim(D, grouping = mm$type,  permutations = PERMUT)
  an_ni <- vegan::anosim(D, grouping = mm$niche, permutations = PERMUT)

  add_test(tag, "All", "overall", "type + niche",
           a0["Model", "R2"], a0["Model", "F"], a0["Model", "Pr(>F)"])
  add_test(tag, "All", "type", "type",
           a1["Model", "R2"], a1["Model", "F"], a1["Model", "Pr(>F)"],
           an_ty$statistic, an_ty$signif)
  add_test(tag, "All", "niche", "niche",
           a2["Model", "R2"], a2["Model", "F"], a2["Model", "Pr(>F)"],
           an_ni$statistic, an_ni$signif)
  add_test(tag, "All", "type:niche", "type * niche",
           ai["type:niche", "R2"], ai["type:niche", "F"], ai["type:niche", "Pr(>F)"])

  ## Within a compartment symptom type is the only factor, so PERMANOVA and
  ## ANOSIM test the same hypothesis and are reported side by side.
  for (nic in c("Root", "Rhizosphere")) {
    k <- mm$niche == nic
    set.seed(SEED)
    a3 <- as.data.frame(vegan::adonis2(as.dist(DM[k, k]) ~ type, data = mm[k, ],
                                       permutations = PERMUT))
    an3 <- vegan::anosim(as.dist(DM[k, k]), grouping = mm$type[k], permutations = PERMUT)
    add_test(tag, nic, "type", "type",
             a3["Model", "R2"], a3["Model", "F"], a3["Model", "Pr(>F)"],
             an3$statistic, an3$signif)
  }
}

run_permanova("16S", distB, metaB)
run_permanova("ITS", distF, metaF)

res_permanova <- do.call(rbind, rows)
utils::write.csv(res_permanova, file.path(DIR_OUT, "fig2_anosim.csv"), row.names = FALSE)
print(res_permanova)

## =============================================================================
##  2) Kruskal-Wallis tests of alpha diversity at maturity
## =============================================================================
a16  <- utils::read.csv(file.path(DIR_DATA, "16s_alpha_diversity.csv"), check.names = FALSE)
aits <- utils::read.csv(file.path(DIR_DATA, "its_alpha_diversity.csv"), check.names = FALSE)

rows <- list()

add_row <- function(dataset, scope, niche, metric, test, comparison, type,
                    statistic, p, group, n) {
  rows[[length(rows) + 1]] <<- data.frame(
    dataset = dataset, scope = scope, niche = niche, metric = metric,
    test = test, comparison = comparison, type = type,
    statistic = if (is.null(statistic)) NA else round(statistic, 3),
    p         = if (is.null(p)) NA else round(p, 4),
    group     = if (is.null(group)) NA else group,
    n = n, stringsAsFactors = FALSE)
}

kw_rows <- function(tag, scope, niche, d, group_col, levels_order,
                    comparison, emit_letters) {
  for (met in METRICS) {
    g  <- factor(d[[group_col]], levels = levels_order)
    kw <- agricolae::kruskal(d[[met]], g, group = TRUE, p.adj = "fdr")
    add_row(tag, scope, niche, met, "KruskalWallis", comparison, NA,
            kw$statistics$Chisq, kw$statistics$p.chisq, NA, nrow(d))
    if (emit_letters) {
      for (tp in levels_order) {
        if (tp %in% rownames(kw$groups)) {
          add_row(tag, scope, niche, met, "KruskalWallis", "letter", tp,
                  kw$groups[tp, 1], NA, trimws(kw$groups[tp, "groups"]),
                  sum(g == tp))
        }
      }
    }
  }
}

for (tag in c("16S", "ITS")) {
  a <- if (tag == "16S") a16 else aits
  m <- a[a$period == "Maturity", ]
  for (nic in c("Root", "Rhizosphere")) {
    d <- m[m$niche == nic, ]
    kw_rows(tag, "Maturity", nic, d, "type", c("Healthy", "B", "G", "BG"),
            "across_types", TRUE)
  }
}

res_alpha <- do.call(rbind, rows)
utils::write.csv(res_alpha, file.path(DIR_OUT, "fig2_alpha_test.csv"), row.names = FALSE)
print(res_alpha)

message("Done. Tables written to ", DIR_OUT)
