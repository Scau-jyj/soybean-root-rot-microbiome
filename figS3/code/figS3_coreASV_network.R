#!/usr/bin/env Rscript
# =============================================================================
#  Figure S3 add-on  Co-occurrence networks built from the core ASVs
#
#  Same construction and grouping as code/figS3_network.R in the parent folder
#  (bacterial 16S and fungal ITS communities; root and rhizosphere; the four
#  symptom categories Healthy, G, B and BG at the maturity stage), with one
#  change: the core ASV set of each compartment replaces the whole ASV table
#  and no prevalence or abundance filter is applied, so that every core ASV
#  with non-zero counts in the group enters the correlation step. Core ASVs
#  with zero counts in all samples of a group have no variance and are removed
#  by microtable$tidy_dataset(); the number retained is recorded in
#  output/coreASV_network_inputs.csv.
#
#  Edges are retained exactly as in Fig. S3: |Spearman r| >= 0.75 with
#  Benjamini-Hochberg adjusted P < 0.01. Each network is exported as GEXF with
#  its node and edge tables and one row of the eight topology metrics (nodes,
#  edges, positive edges, negative edges, mean degree, density, modularity and
#  clustering), together with the sample size and group labels.
#
#  Input   data/16s_metadata.txt, data/its-metadata.txt
#          data/16s_ASV_table.csv, data/16s_ASV_taxonomy.csv
#          data/its_ASV_table.csv, data/its_ASV_taxonomy.csv
#          data/16s_core_ASV_Root.csv, data/16s_core_ASV_Rhizosphere.csv
#          data/its_core_ASV_Root.csv, data/its_core_ASV_Rhizosphere.csv
#  Output  output/<kingdom>_Maturity_<niche>_<group>.gexf, _nodes.csv, _edges.csv
#          output/Maturity_network_summary_16s.csv, _its.csv
#          output/coreASV_network_summary.csv
#          output/coreASV_network_inputs.csv
#  Usage   Rscript code/figS3_coreASV_network.R
# =============================================================================

## ---- Project root -----------------------------------------------------------
if (!exists("FIG_ROOT")) {
  FIG_ROOT <- "."
  if (!dir.exists(file.path(FIG_ROOT, "data"))) {
    if (dir.exists(file.path("..", "data"))) {
      FIG_ROOT <- ".."
    } else {
      stop("Run from the project root (the folder containing data/).", call. = FALSE)
    }
  }
}

DIR_DATA <- file.path(FIG_ROOT, "data")
DIR_OUT  <- file.path(FIG_ROOT, "output")
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(microeco)
  library(igraph)
  library(rgexf)
})

## ---- Settings ---------------------------------------------------------------
COR_cut        <- 0.75    # |Spearman r| for an edge, as in Fig. S3
COR_p_thres    <- 0.01    # BH-adjusted P for an edge, as in Fig. S3
filter_thres   <- 0       # no mean relative abundance filter
min_samples    <- 5L      # smallest group accepted

NICHES <- c("Root", "Rhizosphere")
GROUPS <- c("Healthy", "G", "B", "BG")

## microeco addresses ASV-level features with taxa_level = "OTU"; the value
## refers to the feature rank of the table, not to a taxonomic assignment.
TAXA_LEVEL <- "OTU"

KINGDOMS <- list(
  `16s` = list(meta = "16s_metadata.txt",
               asv  = "16s_ASV_table.csv",
               tax  = "16s_ASV_taxonomy.csv",
               core = c(Root        = "16s_core_ASV_Root.csv",
                        Rhizosphere = "16s_core_ASV_Rhizosphere.csv")),
  its   = list(meta = "its-metadata.txt",
               asv  = "its_ASV_table.csv",
               tax  = "its_ASV_taxonomy.csv",
               core = c(Root        = "its_core_ASV_Root.csv",
                        Rhizosphere = "its_core_ASV_Rhizosphere.csv"))
)

## ---- Helpers ----------------------------------------------------------------
## Node labels are stored with their rank prefix in the taxonomy table; Gephi
## needs the bare names, and unassigned ranks are grouped as "Unclassified".
clean_rank <- function(v) {
  v <- trimws(as.character(v))
  v <- sub("^[a-z]__", "", v)
  v[is.na(v) | v == "" | v == "NA"] <- "Unclassified"
  v
}

export_net <- function(net, prefix, n_samples, tax_df) {
  g <- net$res_network
  if (!inherits(g, "igraph")) stop("Network object is not igraph: ", prefix)
  if (ecount(g) == 0) stop("Network has zero edges: ", prefix)

  ids <- V(g)$name
  V(g)$Genus       <- clean_rank(tax_df[ids, "Genus"])
  V(g)$Phylum      <- clean_rank(tax_df[ids, "Phylum"])
  V(g)$Degree      <- as.numeric(degree(g))
  V(g)$Betweenness <- as.numeric(betweenness(g, directed = FALSE,
                                             normalized = TRUE, weights = NA))
  net$res_network <- g

  net$save_network(filepath = file.path(DIR_OUT, paste0(prefix, ".gexf")))

  nodes <- igraph::as_data_frame(g, what = "vertices")
  edges <- igraph::as_data_frame(g, what = "edges")
  write.csv(nodes, file.path(DIR_OUT, paste0(prefix, "_nodes.csv")), row.names = FALSE)
  write.csv(edges, file.path(DIR_OUT, paste0(prefix, "_edges.csv")), row.names = FALSE)

  stopifnot(nrow(nodes) == vcount(g), nrow(edges) == ecount(g),
            sum(degree(g)) == 2L * ecount(g))

  data.frame(
    Network     = prefix,
    Sample_N    = n_samples,
    Group       = sub("^.*_([A-Za-z]+)$", "\\1", prefix),
    Nodes       = vcount(g),
    Edges       = ecount(g),
    Positive    = sum(E(g)$label == "+", na.rm = TRUE),
    Negative    = sum(E(g)$label == "-", na.rm = TRUE),
    MeanDegree  = mean(degree(g)),
    Density     = edge_density(g),
    Modularity  = modularity(cluster_fast_greedy(g, weights = NA)),
    Clustering  = transitivity(g, type = "average", isolates = "zero"),
    stringsAsFactors = FALSE
  )
}

## No prevalence or abundance cut: the whole core set enters the correlation
## step. tidy_dataset() removes only ASVs with zero counts in every sample of
## the group.
prepare_ds <- function(md, asv_table, asv_tax, core_ids) {
  md <- md[rownames(md) %in% colnames(asv_table), , drop = FALSE]
  if (nrow(md) < min_samples) stop("Group has < 5 samples: n = ", nrow(md))
  core_counts <- asv_table[core_ids, rownames(md), drop = FALSE]
  if (sum(rowSums(core_counts) > 0) < 2L) {
    stop("Fewer than two core ASVs have non-zero counts in the group")
  }
  ds <- microtable$new(sample_table = md,
                       otu_table = core_counts,
                       tax_table = asv_tax[core_ids, , drop = FALSE])
  ds$tidy_dataset()
  ds
}

## ---- Networks ---------------------------------------------------------------
all_summary <- list()
all_inputs  <- list()

for (tag in names(KINGDOMS)) {
  cfg <- KINGDOMS[[tag]]

  metadata <- read.delim(file.path(DIR_DATA, cfg$meta), row.names = 1,
                         check.names = FALSE, stringsAsFactors = FALSE)
  asv_tax  <- read.csv(file.path(DIR_DATA, cfg$tax), row.names = 1,
                       check.names = FALSE, stringsAsFactors = FALSE)
  asv_table <- read.csv(file.path(DIR_DATA, cfg$asv), row.names = 1,
                        check.names = FALSE)

  stopifnot(all(c("niche", "type", "period") %in% names(metadata)),
            all(c("Phylum", "Genus") %in% colnames(asv_tax)))

  ## Samples and features are intersected by identifier, without a diversity
  ## table standing in for the sample list.
  sample_ids <- intersect(rownames(metadata), colnames(asv_table))
  asv_ids    <- intersect(rownames(asv_table), rownames(asv_tax))
  metadata   <- metadata[sample_ids, , drop = FALSE]
  asv_table  <- asv_table[asv_ids, sample_ids, drop = FALSE]
  asv_tax    <- asv_tax[asv_ids, , drop = FALSE]
  asv_table[] <- lapply(asv_table, as.numeric)

  stopifnot(identical(colnames(asv_table), rownames(metadata)),
            identical(rownames(asv_table), rownames(asv_tax)),
            all(colSums(asv_table) > 0))

  summary_list <- list()

  for (ni in NICHES) {
    core <- read.csv(file.path(DIR_DATA, cfg$core[[ni]]), stringsAsFactors = FALSE)
    stopifnot(all(c("asv", "fill") %in% names(core)))
    core_ids <- intersect(unique(core$asv[core$fill == "core"]), rownames(asv_table))
    if (length(core_ids) == 0L) stop("No core ASV found for ", tag, " ", ni)
    message("== ", tag, " ", ni, ": ", length(core_ids), " core ASVs; ",
            sum(!core$asv[core$fill == "core"] %in% rownames(asv_table)),
            " not present in the ASV table")

    md_niche <- metadata[metadata$niche == ni & metadata$period == "Maturity", , drop = FALSE]

    for (grp in GROUPS) {
      md <- md_niche[md_niche$type == grp, , drop = FALSE]
      if (nrow(md) < min_samples) {
        stop("Too few samples: ", tag, " ", ni, " ", grp, " n = ", nrow(md))
      }

      ds <- prepare_ds(md, asv_table, asv_tax, core_ids)
      n_core_in_group <- nrow(ds$otu_table)

      net <- trans_network$new(dataset = ds, cor_method = "spearman",
                               taxa_level = TAXA_LEVEL,
                               use_WGCNA_pearson_spearman = FALSE,
                               filter_thres = filter_thres)
      net$cal_network(COR_p_thres = COR_p_thres, COR_p_adjust = "BH",
                      COR_cut = COR_cut)
      net$cal_module(method = "cluster_fast_greedy")

      prefix <- paste0(tag, "_Maturity_", ni, "_", grp)
      sm <- export_net(net, prefix, nrow(md), asv_tax)
      summary_list[[prefix]] <- sm
      all_summary[[prefix]] <- sm

      all_inputs[[prefix]] <- data.frame(
        Network            = prefix,
        Kingdom            = if (tag == "16s") "Bacteria" else "Fungus",
        Niche              = ni,
        Group              = grp,
        Sample_N           = nrow(md),
        Core_ASVs_total    = length(core_ids),
        Core_ASVs_nonzero  = n_core_in_group,
        Nodes              = sm$Nodes,
        Edges              = sm$Edges,
        stringsAsFactors   = FALSE
      )

      print(sm)
    }
  }

  write.csv(dplyr::bind_rows(summary_list),
            file.path(DIR_OUT, paste0("Maturity_network_summary_", tag, ".csv")),
            row.names = FALSE)
}

write.csv(dplyr::bind_rows(all_summary),
          file.path(DIR_OUT, "coreASV_network_summary.csv"), row.names = FALSE)
write.csv(dplyr::bind_rows(all_inputs),
          file.path(DIR_OUT, "coreASV_network_inputs.csv"), row.names = FALSE)

message("Done. Core-ASV networks in ", DIR_OUT)
