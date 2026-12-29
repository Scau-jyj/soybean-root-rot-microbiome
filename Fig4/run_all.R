#!/usr/bin/env Rscript
# =============================================================================
#  Figure 4  Full analysis pipeline
#
#  Runs the three scripts that produce Fig. 4 in order. Steps 2 and 3 are
#  sequential: the strain matching reads the ASV sequences written by the
#  association step. Step 1 is independent of the other two and shares no input
#  with them.
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIG4_ROOT <- "."
if (!dir.exists(file.path(FIG4_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG4_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIG4_ROOT, "output"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG4_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
steps <- c(
  "code/fig4_pathogen-family_spearman.R",   # genus-level heatmaps and legend
  "code/fig4_core_asv_association.R",       # core-ASV Spearman, block-wise BH
  "code/fig4_core_asv_strain_match.R"       # ASV to cultured strain matching
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIG4_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

## ---- Session record ---------------------------------------------------------
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIG4_ROOT, "output", "sessionInfo.txt"))
