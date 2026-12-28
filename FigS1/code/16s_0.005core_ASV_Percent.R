library(tidyverse)
library(vegan)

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


#============================================
# 1. Input and output
# ============================================================
metadata <- read.table(file.path(FIG_ROOT, 'data', '16s_metadata.txt'), header = T, check.names = T)
rownames(metadata) <- metadata$SampleID
ASV <- read.csv(file.path(FIG_ROOT, 'data', '16s_ASV_table.csv'), header = T, row.names = 1, check.names = F)
ASV <- ASV[, sapply(ASV, is.numeric)]  # 只保留数字列

core_root_file <- file.path(FIG_ROOT, 'data', 'dadou16s_root_0.005core_ASV.csv')
core_rhiz_file <- file.path(FIG_ROOT, 'data', 'dadou16s_0.005rhiz_core_ASV.csv')

output_dir <- file.path(FIG_ROOT, 'output')
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

file.exists(file.path(FIG_ROOT, 'data', '16s_metadata.txt'))
file.exists("./data/16s_ASV_table.csv")
file.exists(core_root_file)
file.exists(core_rhiz_file)



##### 1. Select Root samples
metadata_root <- subset(metadata, niche == "Root")

ASV_root <- ASV[ , colnames(ASV) %in% rownames(metadata_root), drop = FALSE]
ASV_root <- ASV_root[rowSums(ASV_root) > 0, ,drop = FALSE]

# 2. Filter and rarefy
ASV_t_root <- t(ASV_root)

ASV_filtered_root <- ASV_t_root[rowSums(ASV_t_root) >= 10000, , drop = FALSE]

set.seed(123)
ASV_rare_root <- rrarefy(ASV_filtered_root,  sample = 10000)

asv_root <- t(ASV_rare_root)
asv_root <- asv_root[rowSums(asv_root) > 0, ,drop = FALSE]

# 3. Read selected core ASVs
core_root <- read.csv(core_root_file,stringsAsFactors = FALSE)
core_ids_root <- unique(core_root$asv)
matched_core_root <- intersect( core_ids_root, rownames(asv_root))

# 4. Calculate proportions
total_asv_root <- nrow(asv_root)
core_asv_root <- length(matched_core_root)

core_asv_percent_root <- core_asv_root /
  total_asv_root * 100

core_abundance_percent_root <- sum(
  asv_root[matched_core_root, , drop = FALSE]
) / sum(asv_root) * 100

# 5. Summary
root_summary <- data.frame(
  Niche = "Root",
  Total_ASVs = total_asv_root,
  Core_ASVs = core_asv_root,
  Core_ASV_Percent = round(core_asv_percent_root, 2),
  Core_Abundance_Percent = round(core_abundance_percent_root, 2)
)

print(root_summary)

cat("Unmatched core ASVs:",
    length(setdiff(core_ids_root, matched_core_root)),"\n")





# 1. Select Rhizosphere samples
metadata_rhiz <- subset(metadata, niche == "Rhizosphere")

ASV_rhiz <- ASV[
  ,
  colnames(ASV) %in% rownames(metadata_rhiz),
  drop = FALSE
]

ASV_rhiz <- ASV_rhiz[
  rowSums(ASV_rhiz) > 0,
  ,
  drop = FALSE
]

# 2. Filter and rarefy
ASV_t_rhiz <- t(ASV_rhiz)

ASV_filtered_rhiz <- ASV_t_rhiz[
  rowSums(ASV_t_rhiz) >= 10000,
  ,
  drop = FALSE
]

set.seed(123)

ASV_rare_rhiz <- rrarefy(
  ASV_filtered_rhiz,
  sample = 10000
)

asv_rhiz <- t(ASV_rare_rhiz)

asv_rhiz <- asv_rhiz[
  rowSums(asv_rhiz) > 0,
  ,
  drop = FALSE
]

# 3. Read selected core ASVs
core_rhiz <- read.csv(
  core_rhiz_file,
  stringsAsFactors = FALSE
)

core_ids_rhiz <- unique(core_rhiz$asv)

matched_core_rhiz <- intersect(
  core_ids_rhiz,
  rownames(asv_rhiz)
)

# 4. Calculate proportions
total_asv_rhiz <- nrow(asv_rhiz)
core_asv_rhiz <- length(matched_core_rhiz)

core_asv_percent_rhiz <- core_asv_rhiz /
  total_asv_rhiz * 100

core_abundance_percent_rhiz <- sum(
  asv_rhiz[matched_core_rhiz, , drop = FALSE]
) / sum(asv_rhiz) * 100

# 5. Summary
rhiz_summary <- data.frame(
  Niche = "Rhizosphere",
  Total_ASVs = total_asv_rhiz,
  Core_ASVs = core_asv_rhiz,
  Core_ASV_Percent = round(core_asv_percent_rhiz, 2),
  Core_Abundance_Percent = round(core_abundance_percent_rhiz, 2)
)

print(rhiz_summary)

cat(
  "Unmatched core ASVs:",
  length(setdiff(core_ids_rhiz, matched_core_rhiz)),
  "\n"
)


# Merge Root and Rhizosphere results
core_summary <- rbind(root_summary,rhiz_summary)

# Display results
print(core_summary)

# Export CSV
write.csv(core_summary, file.path(FIG_ROOT, "output", "figS1_16s_core_ASV_proportions.csv"),row.names = FALSE)





