#!/usr/bin/env Rscript
# =============================================================================
#  Figure 6  Full analysis pipeline
#
#  Runs the nine scripts that produce Fig. 6 in order. The first four are the
#  figure panels and are independent of each other: the dual-culture step reads
#  the plate workbook, the greenhouse step reads the pot scoring sheet, the
#  field step reads the field disease index and efficacy tables, and the
#  strain-tree step reads the exported tree geometry and annotation sheet; none
#  writes anything another reads.
#
#  The last five steps (formerly Fig. S5) compare the three ASV-screening
#  methods. They read the Fig. 4 tables and the Fig. 3 DESeq2 master table, and
#  run in order: methods 1 to 3 write the three ASV lists, the table step builds
#  tables/ from them and the Venn step draws the diagram from the lists.
#
#  Usage   Rscript run_all.R        (from the project root)
# =============================================================================

## ---- Project root -----------------------------------------------------------
FIG6_ROOT <- "."
if (!dir.exists(file.path(FIG6_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG6_ROOT <- ".."
  } else {
    stop("Run run_all.R from the project root (the folder containing data/).",
         call. = FALSE)
  }
}

dir.create(file.path(FIG6_ROOT, "output"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(FIG6_ROOT, "figures"), recursive = TRUE, showWarnings = FALSE)

## ---- Steps ------------------------------------------------------------------
steps <- c(
  "code/fig6_dual_culture.R",            # colony radius and growth inhibition
  "code/fig6_greenhouse.R",              # pot disease grade, root length and nodules
  "code/fig6_field.R",                   # field disease index and control efficacy
  "code/fig6_strain_tree.R",             # collection phylogeny
  "code/figS5_method1_strain_match.R",   # method 1: 83 inhibitors vs 1683 core ASVs
  "code/figS5_method2_core_stage.R",     # method 2: stage-wise differential ASVs
  "code/figS5_method3_103.R",            # method 3: pathogen-associated ASVs
  "code/figS5_make_tables.R",            # tables/ of the three-method comparison
  "code/figS5_three_methods.R"           # three-set Venn and the region table
)

t0 <- Sys.time()
for (s in steps) {
  message("\n========== ", s, " ==========")
  source(file.path(FIG6_ROOT, s), local = FALSE)
}
message("\nAll steps finished in ",
        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")

## ---- Session record ---------------------------------------------------------
utils::capture.output(utils::sessionInfo(),
                      file = file.path(FIG6_ROOT, "output", "sessionInfo.txt"))
