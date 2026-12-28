#!/usr/bin/env Rscript
# =============================================================================
#  Figure 3  Full analysis pipeline
#
#  Runs the three scripts that produce Fig. 3 in order. Each step can also be run
#  on its own; every script reads from data/ and writes to output/ and figures/,
#  and no script depends on the output of another.
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIG3_ROOT <- "."
if (!dir.exists(file.path(FIG3_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG3_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIG3_ROOT, "output"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG3_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
## The three steps are independent: A-B, C-H and I-J are separate analyses on
## separate inputs, so they can be run in any order.
steps <- c(
  "code/fig3_pathogen_abundance_period.R",       # Fig. 3A-3B
  "code/fig3_shannon-beta_healthy-disease.R",    # Fig. 3C-3H
  "code/fig3_period_deseq2.R"                    # Fig. 3I-3J
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIG3_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

## ---- Session record ---------------------------------------------------------
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIG3_ROOT, "output", "sessionInfo.txt"))
