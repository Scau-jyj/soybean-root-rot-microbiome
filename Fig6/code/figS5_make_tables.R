#!/usr/bin/env Rscript
# =============================================================================
#  Figure S5: supplementary tables derived from the three method lists
#
#  Builds the five released tables of the screening step from the method lists:
#
#    tables/membership_273.csv      membership of every union ASV (M1/M2/M3)
#    tables/shared_all_three.csv    the ASVs shared by all three methods, with
#                                   the strain, differential and association
#                                   evidence of each
#    tables/tableS_method3_103.csv  the 103 pathogen-associated ASVs in full,
#                                   with the cultured-strain matches of the
#                                   658-isolate library where present
#    tables/methods_thresholds.csv  threshold and model of each method
#    tables/set_definitions.csv     one-paragraph definition of each set
#
#  Input   data/method1_99.csv            strain-anchored ASVs
#          data/method2_114.csv           stage-wise differential ASVs (DESeq2)
#          data/method3_103.csv           pathogen-associated ASVs (Fig. 4 screen)
#          data/fig4_asv_strain_matches.csv  ASV x isolate matches against the
#                                            658-isolate library (Fig. 4 output)
#  Usage   Rscript code/figS5_make_tables.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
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
DIR_TAB  <- file.path(FIG6_ROOT, "tables")
dir.create(DIR_TAB, recursive = TRUE, showWarnings = FALSE)

strip_tax <- function(v) {
  v <- as.character(v)
  v[is.na(v)] <- ""
  v <- trimws(sub("^\\s*[a-z]__\\s*", "", v))
  v[v %in% c("uncultured", "unclassified", "unknown", "uncultured_bacterium",
             "uncultured_fungus")] <- ""
  v
}

m1 <- read.csv(file.path(DIR_DATA, "method1_99.csv"),  stringsAsFactors = FALSE)
m2 <- read.csv(file.path(DIR_DATA, "method2_114.csv"), stringsAsFactors = FALSE)
m3 <- read.csv(file.path(DIR_DATA, "method3_103.csv"), stringsAsFactors = FALSE)
cat("M1:", nrow(m1), " M2:", nrow(m2), " M3:", nrow(m3), "\n")
stopifnot(nrow(m1) == 99, nrow(m2) == 114, nrow(m3) == 103)

for (df in list(m1, m2, m3)) {
  for (cl in c("Phylum", "Family", "Genus")) df[[cl]] <- strip_tax(df[[cl]])
}

## ---- membership table --------------------------------------------------------
uni <- sort(unique(c(m1$ASV, m2$ASV, m3$ASV)))
cat("union ASVs:", length(uni), "(expected 273)\n")
stopifnot(length(uni) == 273)

tax_lookup <- function(df, asv, cl) {
  out <- rep("", length(asv))
  hit <- match(asv, df$ASV)
  keep <- !is.na(hit)
  out[keep] <- df[[cl]][hit[keep]]
  out
}

tax_ph <- tax_lookup(m3, uni, "Phylum")
empty <- tax_ph == ""
tax_ph[empty] <- tax_lookup(m2, uni[empty], "Phylum")
empty <- tax_ph == ""
tax_ph[empty] <- tax_lookup(m1, uni[empty], "Phylum")
tax_fa <- tax_lookup(m3, uni, "Family")
empty <- tax_fa == ""
tax_fa[empty] <- tax_lookup(m2, uni[empty], "Family")
empty <- tax_fa == ""
tax_fa[empty] <- tax_lookup(m1, uni[empty], "Family")
tax_ge <- tax_lookup(m3, uni, "Genus")
empty <- tax_ge == ""
tax_ge[empty] <- tax_lookup(m2, uni[empty], "Genus")
empty <- tax_ge == ""
tax_ge[empty] <- tax_lookup(m1, uni[empty], "Genus")

membership <- data.frame(
  ASV = uni,
  Method1 = uni %in% m1$ASV,
  Method2 = uni %in% m2$ASV,
  Method3 = uni %in% m3$ASV,
  Phylum = tax_ph, Family = tax_fa, Genus = tax_ge,
  stringsAsFactors = FALSE)
stopifnot(sum(membership$Method1) == 99, sum(membership$Method2) == 114,
          sum(membership$Method3) == 103)
write.csv(membership, file.path(DIR_TAB, "membership_273.csv"), row.names = FALSE)
cat("[out] tables/membership_273.csv  rows:", nrow(membership), "\n")

## ---- shared by all three methods --------------------------------------------
tri <- Reduce(intersect, list(m1$ASV, m2$ASV, m3$ASV))
cat("shared by all three:", length(tri), ":", paste(tri, collapse = ", "), "\n")
stopifnot(length(tri) == 2)

lib <- read.csv(file.path(DIR_DATA, "fig4_asv_strain_matches.csv"),
                stringsAsFactors = FALSE, check.names = FALSE)

lib_info <- function(asv) {
  h <- lib[lib[["ASV ID"]] == asv, , drop = FALSE]
  if (nrow(h) == 0) {
    return(list(lib_n_strain = 0, lib_best_strain = "", lib_best_pident = NA_real_,
                lib_best_aln = NA_integer_))
  }
  h <- h[order(-h[["Identity (%)"]], -h[["Alignment length (bp)"]],
               h[["Strain (original ID)"]], method = "radix"), ]
  list(lib_n_strain = length(unique(h[["Strain (original ID)"]])),
       lib_best_strain = h[["Strain (original ID)"]][1],
       lib_best_pident = h[["Identity (%)"]][1],
       lib_best_aln = h[["Alignment length (bp)"]][1])
}

rows <- lapply(tri, function(a) {
  i1 <- match(a, m1$ASV); i2 <- match(a, m2$ASV); i3 <- match(a, m3$ASV)
  li <- lib_info(a)
  data.frame(
    ASV = a,
    n_strain = m1$n_strain[i1], best_strain = m1$best_strain[i1],
    best_pident = m1$best_pident[i1], best_aln = m1$best_aln[i1],
    Phylum = tax_ph[match(a, uni)], Family = tax_fa[match(a, uni)],
    Genus = tax_ge[match(a, uni)],
    n_comparisons = m2$n_comparisons[i2], periods = m2$periods[i2],
    niches = m2$niches[i2], directions = m2$directions[i2],
    max_abs_log2FC = m2$max_abs_log2FC[i2], min_padj = m2$min_padj[i2],
    best_niche = m3$best_niche[i3], best_pathogen = m3$best_pathogen[i3],
    rho = m3$rho[i3], p = m3$p[i3], q = m3$q[i3], n = m3$n[i3],
    layers = m3$layers[i3], pathogens = m3$pathogens[i3], n_pairs = m3$n_pairs[i3],
    lib_n_strain = li$lib_n_strain, lib_best_strain = li$lib_best_strain,
    lib_best_pident = li$lib_best_pident, lib_best_aln = li$lib_best_aln,
    stringsAsFactors = FALSE)
})
shared <- do.call(rbind, rows)
write.csv(shared, file.path(DIR_TAB, "shared_all_three.csv"), row.names = FALSE)
cat("[out] tables/shared_all_three.csv  rows:", nrow(shared), "\n")

## ---- full method-3 table with library matches --------------------------------
lib_by_asv <- split(lib, lib[["ASV ID"]])
t3 <- m3[order(as.integer(sub("^ASV_", "", m3$ASV))), ]
lib_n <- sapply(t3$ASV, function(a) if (is.null(lib_by_asv[[a]])) 0 else
  length(unique(lib_by_asv[[a]][["Strain (original ID)"]])))
best_hit <- sapply(t3$ASV, function(a) {
  h <- lib_by_asv[[a]]
  if (is.null(h) || nrow(h) == 0) return("")
  h <- h[order(-h[["Identity (%)"]], h[["Strain (original ID)"]], method = "radix"), ]
  h[["Strain (original ID)"]][1]
})
best_pid <- sapply(t3$ASV, function(a) {
  h <- lib_by_asv[[a]]
  if (is.null(h) || nrow(h) == 0) return(NA_real_)
  max(h[["Identity (%)"]])
})
best_aln <- sapply(t3$ASV, function(a) {
  h <- lib_by_asv[[a]]
  if (is.null(h) || nrow(h) == 0) return(NA_integer_)
  h[["Alignment length (bp)"]][which.max(h[["Identity (%)"]])]
})
tableS <- data.frame(
  ASV = t3$ASV, Phylum = t3$Phylum, Family = t3$Family, Genus = t3$Genus,
  Compartment = t3$best_niche, Pathogen = t3$best_pathogen,
  rho = round(t3$rho, 3), p = signif(t3$p, 3), q = signif(t3$q, 3),
  n = t3$n, Stages = t3$layers, n_stages = t3$n_layers,
  No_of_correlations = t3$n_pairs,
  Matched_strains = lib_n, Best_hit = best_hit,
  Hit_type = ifelse(is.na(best_pid), "none", "reference sequence"),
  Identity_pct = best_pid, Alignment_bp = best_aln,
  stringsAsFactors = FALSE, check.names = FALSE)
write.csv(tableS, file.path(DIR_TAB, "tableS_method3_103.csv"), row.names = FALSE)
cat("[out] tables/tableS_method3_103.csv  rows:", nrow(tableS), "\n")

## ---- thresholds and definitions ----------------------------------------------
thr <- data.frame(
  set = c("Method1", "Method2", "Method3"),
  name = c("Strain-anchored ASVs", "Differential ASVs", "Pathogen-associated ASVs"),
  n_ASV = c(99, 114, 103),
  unit = c("ASV_ID", "ASV_ID", "ASV_ID"),
  data_source = c(
    "16S rRNA sequences of the 83 reproducible inhibitors (44 isolates with sequences >= 300 bp) vs core ASV representative sequences (DADA2)",
    "16S ASV count table; core ASVs of each compartment (root 1001, rhizosphere 1312); Healthy vs root-rot (G) fitted separately for each developmental stage (Seedling, Podding, Maturity) and compartment",
    "16S ASV table vs ITS-inferred pathogen abundance (Athelia and Fusarium), per niche and stage"),
  analysis = c(
    "Sequence similarity search (local pairwise alignment, cross-validated with BLASTn)",
    "Differential abundance (negative binomial Wald test)",
    "Rank-based association (Spearman correlation)"),
  model = c(
    "Smith-Waterman local alignment via pwalign, best hit per ASV",
    "DESeq2 via microeco::trans_diff (design = ~ type, Healthy vs G), fitted separately for each stage x compartment",
    "cor.test(method = 'spearman', exact = FALSE), computed per niche in each stage and across all stages combined"),
  effect_size_cutoff = c("identity >= 97%", "|log2FC| > 2 (both directions; positive log2FC denotes enrichment in Healthy plants)", "|rho| >= 0.4"),
  significance_cutoff = c("none", "padj < 0.05", "q_block < 0.05 (Benjamini-Hochberg adjusted)"),
  multiple_testing = c(
    "none",
    "Benjamini-Hochberg across all core ASVs tested",
    "Benjamini-Hochberg within each stage block across all tested ASVs (block-wise)"),
  direction_rule = c(
    "any of the 83 inhibitors may anchor an ASV",
    "both directions retained: log2FC < 0 denotes enrichment in G, log2FC > 0 enrichment in Healthy",
    "rho > 0 denotes co-variation with pathogen abundance"),
  extra_requirement = c(
    "alignment covers >= 90% of the ASV length",
    "core ASVs of the compartment passing the abundance filter (mean relative abundance >= 1e-4 in that model)",
    ">= 4 non-zero samples per ASV; layers seedling n = 11, podding n = 9, maturity n = 72 / 71, all stages n = 92 / 91"),
  software = c(
    "pwalign in R 4.5.2; cross-validated with BLAST+ 2.17.0 (task blastn, E <= 1e-5)",
    "DESeq2 in R 4.5.2 (microeco::trans_diff)", "R 4.5.2"),
  output_table = c("method1_99.csv", "method2_114.csv", "method3_103.csv"),
  table_note = c(
    "ASVs were assigned when the 16S sequence of at least one of the 83 reproducible inhibitors matched a core ASV at >=97% identity over >=90% of the ASV length. 16S sequences were available for 44 of the 83 inhibitors. A BLASTn cross-check (task blastn, E <= 1e-5, same thresholds) returned identical results.",
    "ASVs were called differentially abundant when padj < 0.05 and |log2FC| > 2 in the Healthy versus root-rot (G) comparison within a developmental stage and compartment. Six models were fitted (3 stages x 2 compartments) on the core ASVs of the corresponding compartment; positive log2FC denotes enrichment in Healthy plants and negative values enrichment in G plants. In total 125 ASV x stage x compartment results passed the thresholds and merged into 114 distinct ASVs; periods, niches, directions and n_comparisons in method2_114.csv summarise these hits. padj, Benjamini-Hochberg adjusted P value.",
    "ASVs were retained when |rho| >= 0.40 and the block-wise Benjamini-Hochberg adjusted P value q_block < 0.05 for at least one pathogen x niche x stage combination. This is the main-text screen of Fig. 4. rho, Spearman rank correlation coefficient; p, nominal P value of the correlation; q_block, P value adjusted within each stage block across all tested ASVs; n, number of samples in the block."),
  stringsAsFactors = FALSE)
write.csv(thr, file.path(DIR_TAB, "methods_thresholds.csv"), row.names = FALSE)

defs <- data.frame(
  set = c("Method1", "Method2", "Method3"),
  name = c("Strain-anchored ASVs", "Differential ASVs", "Pathogen-associated ASVs"),
  n_ASV = c(99, 114, 103),
  definition = c(
    "16S sequences of the 83 reproducible inhibitors aligned against the 1683 core ASVs; hits with >=97% identity and >=90% ASV coverage",
    "Core ASVs enriched in G (root-rot) or Healthy plants in any developmental stage and compartment. DESeq2 (design = ~ type, Healthy vs G) was fitted separately for each of the three stages (Seedling, Podding, Maturity) in each compartment on the core ASVs passing the abundance filter (mean relative abundance >= 1e-4); ASVs with padj<0.05 and |log2FC|>2 (both directions) were retained; 125 ASV x comparison results merged into 114 distinct ASVs",
    "Core ASVs correlated with ITS-inferred pathogen abundance (Athelia and Fusarium). Spearman correlations were computed within each niche in each stage (seedling n=11, podding n=9, maturity n=72/71) and across all stages combined (n=92/91); ASVs with |rho|>=0.4 and Benjamini-Hochberg q<0.05 within a stage block (the Fig. 4 screen) in any analysis were retained"),
  stringsAsFactors = FALSE)
write.csv(defs, file.path(DIR_TAB, "set_definitions.csv"), row.names = FALSE)
cat("[out] tables/methods_thresholds.csv, tables/set_definitions.csv\n")
