#!/usr/bin/env Rscript
# =============================================================================
#  Figure S7  run all
#
#  Usage   Rscript run_all.R      (from this folder)
#
#  One drawing step, then the package record used to make the panels.
# =============================================================================

ROOT <- "."
if (!file.exists(file.path(ROOT, "code", "figS7_field_disease_grade.R"))) ROOT <- ".."
stopifnot(file.exists(file.path(ROOT, "code", "figS7_field_disease_grade.R")))

FIGS7_ROOT <- ROOT
source(file.path(ROOT, "code", "figS7_field_disease_grade.R"), local = FALSE)

si <- file.path(ROOT, "output", "sessionInfo.txt")
if (file.exists(si)) file.remove(si)
writeLines(capture.output(sessionInfo()), si)
cat("[out] ", si, "\n")
