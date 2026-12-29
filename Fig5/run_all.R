#!/usr/bin/env Rscript
# =============================================================================
#  Figure 5  Full analysis pipeline
#
#  Runs the six scripts of this project in order:
#    1. code/match9_annotate.R                    9 strains x core ASV matches -> data/match9_*.csv
#    2. code/field_pot_analysis.R                 field pot cleaning, statistics -> output/
#    3. code/field_pot_plot.R                     per-trait box plots -> figures/
#    4. code/field_pot_disease_index.R            disease index table and bar plot
#    5. code/figS14_build_tree_and_annotations.R  Figure S14 union tree and annotations
#    6. code/figS14_plot_tree.R                   Figure S14 circular tree -> figures/
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIG_ROOT <- "."
if (!dir.exists(file.path(FIG_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIG_ROOT, "output"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
steps <- c(
  "code/match9_annotate.R",
  "code/field_pot_analysis.R",
  "code/field_pot_plot.R",
  "code/field_pot_disease_index.R",
  "code/figS14_build_tree_and_annotations.R",
  "code/figS14_plot_tree.R"
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIG_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), " min")

## ---- Session record ---------------------------------------------------------
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIG_ROOT, "output", "sessionInfo.txt"))
