#!/usr/bin/env Rscript
# =============================================================================
#  Figure S2  Full analysis pipeline
#
#  Runs the single script that produces the eight composition panels. The two
#  sequencing targets and the two compartments are all drawn from one script
#  because they share the same pooling, averaging and plotting steps.
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIGS2_ROOT <- "."
if (!dir.exists(file.path(FIGS2_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIGS2_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIGS2_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
steps <- c(
  "code/figS2_community_composition.R"   # phylum and family panels, 16S and ITS
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIGS2_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

## ---- Session record ---------------------------------------------------------
dir.create(file.path(FIGS2_ROOT, "output"), recursive = TRUE, showWarnings = FALSE)
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIGS2_ROOT, "output", "sessionInfo.txt"))
