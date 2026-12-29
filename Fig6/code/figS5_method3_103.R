# =====================================================================
#  Fig. S5, Method 3 (pathogen-associated core ASVs, main-text screen)
#  ---------------------------------------------------------------------
#  Builds the Method-3 ASV list used in the three-way comparison of
#  Fig. S5 from the block-wise association screen of Fig. 4.
#
#  Selection criteria (identical to the main-text Fig. 4 screen):
#    Spearman correlation of each core ASV with the relative abundance
#    of each pathogen taxon in each compartment, computed within each
#    developmental stage (block). Benjamini-Hochberg correction is
#    applied within each block across all tested ASVs. An ASV is
#    retained when |rho| >= 0.40 and q_block < 0.05 for at least one
#    block (pathogen x compartment x stage combination).
#
#  Input   data/fig4_asv_allstat.csv          per-pair statistics from the
#                                             Fig. 4 screen (block-wise BH)
#  Output  data/method3_103.csv               one row per qualifying ASV
#
#  Run from the Fig6 project root:  Rscript code/figS5_method3_103.R
# =====================================================================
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

RHO_CUTOFF <- 0.4
Q_CUTOFF   <- 0.05

d <- read.csv(file.path(DIR_DATA, "fig4_asv_allstat.csv"),
              stringsAsFactors = FALSE, check.names = FALSE)

cat("input rows:", nrow(d), " unique ASVs:", length(unique(d$taxon)), "\n")

qual <- d[abs(d$rho) >= RHO_CUTOFF & d$q_block < Q_CUTOFF, ]
cat("qualifying pairs:", nrow(qual), "\n")

collapse <- function(x) paste(sort(unique(x)), collapse = ",")

out <- lapply(split(qual, qual$taxon), function(g) {
  best <- g[which.max(abs(g$rho)), ][1, ]
  data.frame(
    ASV          = best$taxon,
    best_block   = best$block,
    best_pathogen = best$pathogen,
    best_niche   = best$niche,
    rho          = best$rho,
    p            = best$p,
    q            = best$q_block,
    n            = best$n,
    n_pairs      = nrow(g),
    n_layers     = length(unique(g$block)),
    layers       = collapse(g$block),
    pathogens    = collapse(g$pathogen),
    niches       = collapse(g$niche),
    direction    = if (all(g$rho > 0)) "positive" else
                   if (all(g$rho < 0)) "negative" else "mixed",
    n_pos        = sum(g$rho > 0),
    n_neg        = sum(g$rho < 0),
    rho_cutoff   = RHO_CUTOFF,
    q_cutoff     = Q_CUTOFF,
    criteria     = "|rho|>=0.4 & q_block<0.05 in any block",
    Phylum       = best$Phylum,
    Family       = best$Family,
    Genus        = best$Genus,
    stringsAsFactors = FALSE
  )
})

res <- do.call(rbind, out)
res <- res[order(res$ASV), ]
rownames(res) <- NULL

n_expected <- 103
cat("unique qualifying ASVs:", nrow(res), "(expected", n_expected, ")\n")
stopifnot(nrow(res) == n_expected)

fp <- file.path(DIR_DATA, "method3_103.csv")
write.csv(res, fp, row.names = FALSE, quote = TRUE)
cat("written:", fp, "\n")

cat("direction table:\n")
print(table(res$direction))
cat("pathogen table:\n")
print(table(res$best_pathogen))
