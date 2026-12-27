#!/usr/bin/env Rscript
# =============================================================================
#  Figure 2  Full analysis pipeline
#
#  Runs every script needed to reproduce Fig. 2 in order. Each step can also be
#  run on its own; the scripts read from data/ and output/ and write to output/
#  and figures/.
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIG2_ROOT <- "."
if (!dir.exists(file.path(FIG2_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG2_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIG2_ROOT, "output"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG2_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
## Order matters for the first two: the genus-level summary consumes the DESeq2
## result table written by the previous step.
steps <- c(
  "code/fig2_deseq2_maturity.R",              # DESeq2 contrasts, Table S-level output
  "code/fig2_lefse-deseq2_bar.R",             # genus summary and Fig. 2G-2J bars
  "code/fig2_shannon-beta_analysis_maturity.R",  # Fig. 2C-2F
  "code/fig2_pathogen_abundance_maturity.R",  # Fig. 2A-2B
  "code/alpha_test_b-adonis.R"                # PERMANOVA, ANOSIM, alpha tests
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIG2_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

## ---- Session record ---------------------------------------------------------
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIG2_ROOT, "output", "sessionInfo.txt"))
