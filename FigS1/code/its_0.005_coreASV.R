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


library(minpack.lm)
library(tidyverse)
library(reshape2)
library(permute)
library(vegan)
library(ggsci)
library(parallel)

## Neutral community model function. The numerically stabilized variant in
## its_root_sncm.fit.R is used here: the standard sncm.fit.R fails at the MLE
## step on the ITS root data (non-finite finite-difference value), which is why
## this variant was written. Both define the same sncm.fit() interface.
source(file.path(FIG_ROOT, "code", "its_root_sncm.fit.R"))
theme_set(theme_light())

metadata <- read.table(file.path(FIG_ROOT, 'data', 'its-metadata.txt'), header = T ,check.names = T)
rownames(metadata) <- metadata$sample.id

ASV <- read.csv(file.path(FIG_ROOT, 'data', 'its_ASV_table.csv'), header = T, row.names = 1, check.names = F)
ASV <- ASV[, sapply(ASV, is.numeric)]  # 只保留数字列

#---------------------------------------------------------------------
###################        root
#---------------------------------------------------------------------

#######======== 读取：its_root_sncm.fit文件
#######
#####
metadata_root <- subset(metadata, niche == "Root")
ASV_root <- ASV[, colnames(ASV) %in% rownames(metadata_root)]
ASV_root <- ASV_root[rowSums(ASV_root, na.rm = T) > 0, ]

###
ASV_t_root <- as.data.frame(t(ASV_root)) 
ASV_filtered_root <- ASV_t_root[rowSums(ASV_t_root) >= 10000, ]
any(ASV_filtered_root != floor(ASV_filtered_root))

set.seed(123)
ASV_rare_root <- rrarefy(ASV_filtered_root, sample = 10000)
rowSums(ASV_rare_root)

asv_root <- as.data.frame(t(ASV_rare_root))
asv_root <- asv_root[rowSums(asv_root) > 0,]

#------------------
###========== 计算occupancy-abundance =======
###抽平
nReads_root <- 10000

asv_PA_root <- 1*((asv_root>0)==1)
asv_occ_root <- rowSums(asv_PA_root)/ncol(asv_PA_root)

asv_rel_root <- apply(decostand(asv_root, method="total", MARGIN=2),1, mean)
occ_abun_root <- data.frame(asv_occ=asv_occ_root, asv_rel=asv_rel_root) %>%    
  rownames_to_column('asv')

ggplot(data=occ_abun_root, aes(x=log10(asv_rel), y=asv_occ)) +
  geom_point(pch=21, fill='white') +
  labs(x="log10(mean relative abundance)", y="Occupancy")

###
## ASVs are ranked by per-sample occupancy following Burns et al. (2016); the
## core cut itself comes from the Bray-Curtis curve below. The delivered core
## sets were generated with this occupancy ranking.
asv_ranked_root <- occ_abun_root %>% arrange(desc(asv_occ)) %>%
  transmute(asv = asv, rank = asv_occ)


# calculating BC dissimilarity based on addition of ranked asvs
##all
# 样本对名称
sample_names_root <- colnames(asv_root)
pair_names_root <- apply(combn(length(sample_names_root), 2), 2,
                         function(idx) paste(sample_names_root[idx], collapse = ' - '))
M_root <- length(pair_names_root)

# 计算某个前 i 个 ASV 的 Bray-Curtis 距离向量
calc_BC_root <- function(i, asv_root, asv_ranked_root, nReads_root) {
  current_asvs <- asv_ranked_root$asv[1:i]
  current_matrix <- as.matrix(asv_root[current_asvs, , drop = FALSE])
  
  dist_vec <- apply(combn(ncol(current_matrix), 2), 2, function(idx) {
    sum(abs(current_matrix[, idx[1]] - current_matrix[, idx[2]])) / (2 * nReads_root)
  })
  return(dist_vec)
}

# 开并行
cl <- makeCluster(detectCores() - 4)
clusterExport(cl, c("asv_root", "asv_ranked_root", "nReads_root", "calc_BC_root"))

# 统一计算 1:nrow(asv_ranked)
results_root <- parLapply(cl, 1:nrow(asv_ranked_root), function(i) {
  calc_BC_root(i, asv_root, asv_ranked_root, nReads_root)
})

stopCluster(cl)

# 整理结果矩阵
result_matrix_root <- matrix(NA, nrow = M_root, ncol = nrow(asv_ranked_root))
colnames(result_matrix_root) <- as.character(1:nrow(asv_ranked_root))

for (j in seq_along(results_root)) {
  result_matrix_root[, j] <- results_root[[j]]
}

# 合并成数据框
BCaddition_root <- data.frame(x_names = pair_names_root, result_matrix_root, check.names = FALSE)

# write.csv(BCaddition_root, file = file.path(FIG_ROOT, 'data', '16s_root_all_asv_BCaddition.csv'))


##转换
BCfull_root <- BCaddition_root
rownames(BCfull_root) <- BCfull_root$x_names
temp_BC_root <- BCfull_root
temp_BC_root$x_names <- NULL
temp_BC_root_matrix <- as.matrix(temp_BC_root)

#######
BC_ranked_root <- data.frame(rank = as.factor(row.names(t(temp_BC_root_matrix))),t(temp_BC_root_matrix)) %>% 
  gather(comparison, BC, -rank) %>%
  group_by(rank) %>%
  summarise(MeanBC=mean(BC)) %>%
  arrange(desc(-MeanBC)) %>%
  mutate(proportionBC=MeanBC/max(MeanBC))

Increase_root <- BC_ranked_root$MeanBC[-1]/BC_ranked_root$MeanBC[-length(BC_ranked_root$MeanBC)]
increaseDF_root <- data.frame(IncreaseBC=c(0,(Increase_root)), rank=factor(c(1:(length(Increase_root)+1))))
BC_ranked_root <- left_join(BC_ranked_root, increaseDF_root)
BC_ranked_root <- BC_ranked_root[-nrow(BC_ranked_root),]

#Creating thresholds for core inclusion 
#(A)
fo_difference_root <- function(pos){
  left <- (BC_ranked_root$MeanBC[pos] - BC_ranked_root$MeanBC[1]) / pos
  right <- (BC_ranked_root$MeanBC[nrow(BC_ranked_root)] - BC_ranked_root$MeanBC[pos]) / (nrow(BC_ranked_root) - pos)
  return(left - right)
}

BC_ranked_root$fo_diffs <- NA
if (nrow(BC_ranked_root) > 2) {BC_ranked_root$fo_diffs[1:(nrow(BC_ranked_root)-1)] <- sapply(1:(nrow(BC_ranked_root)-1), fo_difference_root)}

elbow_root <- which.max(BC_ranked_root$fo_diffs)


#(B)
lastCall_root <- last(as.numeric(as.character(BC_ranked_root$rank[(BC_ranked_root$IncreaseBC>=1.005)])))

#######
df_plot_root <- BC_ranked_root[1:400, ]
ggplot(df_plot_root, aes(x = factor(rank, levels = rank))) +
  geom_point(aes(y = proportionBC)) + theme_classic() +
  theme(strip.background = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line = element_line(size = 0.8)) +
  geom_vline(xintercept = elbow_root, lty = 3, col = 'red', cex = .5) +
  geom_vline(xintercept = lastCall_root, lty = 3, col = 'blue', cex = .5) +
  labs(x = 'ranked asvs', y = 'Bray-Curtis similarity') +
  annotate(geom = "text", x = elbow_root + 10, y = .1, 
           label = paste("Elbow method (", elbow_root, ")", sep=''), color = "red") +
  annotate(geom = "text", x = lastCall_root + 10, y = .5, 
           label = paste("Last 0.5% increase (", lastCall_root, ")", sep=''), color = "blue")

df_type_root <- BC_ranked_root[1:400,]
df_type_root$color_group <- 'color1'
df_type_root$color_group[257:400] <- 'color2'

p1_root <- ggplot(df_type_root, aes(x = factor(rank, levels = rank))) +
  geom_point(aes(y = proportionBC, color = color_group), size = 0.3, alpha = 0.7) +
  scale_color_manual(values = c("color1" = "#669900", "color2" = "grey60"), guide = "none") +
  scale_x_discrete(expand = expansion(add = 5)) +
  theme_classic() +
  theme(strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_text(size = 8, colour = "black", vjust = -2),
        axis.title.y = element_text(size = 8, colour = "black", vjust = 3),
        axis.ticks.x = element_blank(),
        axis.line = element_line(linewidth = 0.8),
        plot.margin = margin(t = 10, r = 20, b = 20, l = 20)) +
  geom_vline(xintercept = elbow_root,    linetype = 3, colour = "red",     linewidth = 0.4) +
  geom_vline(xintercept = lastCall_root, linetype = 3, colour = "#669900", linewidth = 0.4) +
  labs(x = "ranked ASVs",
       y = "Bray-Curtis similarity \nattributed to ranked membership") +
  annotate("text", x = elbow_root + 100, y = 0.1,
           label = paste0("Elbow method (", elbow_root, ")"), colour = "red", size = 2.8) +
  annotate("text", x = lastCall_root + 10, y = 0.5,
           label = paste0("Last 0.5% increase (", lastCall_root, ")"), colour = "#669900", size = 2.8)
p1_root

ggsave(file.path(FIG_ROOT, "figures", "figS1_its_root_ranked_ASV_line.png"),
       p1_root , width = 9, height = 6, dpi = 600, bg = "white", units = "cm")
ggsave(file.path(FIG_ROOT, "figures", "figS1_its_root_ranked_ASV_line.pdf"),
       p1_root , width = 9, height = 6, dpi = 600, bg = "white", units = "cm")

#' Exercise 1:
#' Create a vector with all "core" asvs.

spp_root <- t(asv_root)
taxon_root <- as.vector(rownames(asv_root))

obs.np_root <- sncm.fit(spp_root, taxon_root, stats=FALSE, pool=NULL)
sta.np_root <- sncm.fit(spp_root, taxon_root, stats=TRUE, pool=NULL)

above.pred_root <- sum(obs.np_root$freq > (obs.np_root$pred.upr), na.rm=TRUE)/sta.np_root$Richness
below.pred_root <- sum(obs.np_root$freq < (obs.np_root$pred.lwr), na.rm=TRUE)/sta.np_root$Richness
neutral.pred_root <- 1 - above.pred_root - below.pred_root
neutral.pred_root #####0.7021277

occ_abun_root$fill <- 'no'
occ_abun_root$fill[occ_abun_root$asv %in% asv_ranked_root$asv[1:lastCall_root]] <- 'core'

p2_root <- ggplot() +
  geom_point(data=occ_abun_root[occ_abun_root$fill=='no',], aes(x=log10(asv_rel), y=asv_occ), pch=21, fill='gray45', color='gray45', alpha=0.8, size=1.8)+
  geom_point(data=occ_abun_root[occ_abun_root$fill!='no',], aes(x=log10(asv_rel), y=asv_occ), pch=21, fill='#669900', color='#669900', size=1.8) +
  theme_classic() +
  theme(axis.text= element_text(size = 5, color = "black"),
        axis.title.x = element_text(size = 8, color = "black", vjust = -2),
        axis.title.y = element_text(size = 8, color = "black", vjust = 3),
        axis.ticks = element_blank(),
        axis.line = element_line(size = 0.8),
        plot.margin = margin(t = 20, r = 20, b = 20, l = 20)) +
  geom_line(color='black', data=obs.np_root, size=1, aes(y=obs.np_root$freq.pred, x=log10(obs.np_root$p)), alpha=0.25) +
  geom_line(color='black', lty='twodash', size=1, data=obs.np_root, aes(y=obs.np_root$pred.upr, x=log10(obs.np_root$p)), alpha=0.25)+
  geom_line(color='black', lty='twodash', size=1, data=obs.np_root, aes(y=obs.np_root$pred.lwr, x=log10(obs.np_root$p)), alpha=0.25)+
  labs(x="log10(mean relative abundance)", y="Occupancy")
p2_root

ggsave(file.path(FIG_ROOT, "figures", "figS1_its_root_core_ASV.png"),
       p2_root , width = 9, height = 8, dpi = 600, bg = "white", units = "cm")
ggsave(file.path(FIG_ROOT, "figures", "figS1_its_root_core_ASV.pdf"),
       p2_root , width = 9, height = 8, dpi = 600, bg = "white", units = "cm")

data1_root <- occ_abun_root[occ_abun_root$fill =='core',]
write.csv(data1_root, file.path(FIG_ROOT, 'data', 'dadou_its_root_0.005core_ASV.csv'),row.names = F)




# --------------------------------------------------------------------------------------------------------------------
  # ------------------------- Rhizosphere -------------------------------------------------------------
  ##############========= Rhizosphere ============
metadata_rhiz <- subset(metadata, niche == "Rhizosphere")
ASV_rhiz <- ASV[, colnames(ASV) %in% rownames(metadata_rhiz)]
ASV_rhiz <- ASV_rhiz[rowSums(ASV_rhiz, na.rm = T) > 0, ]

###
ASV_t_rhiz <- as.data.frame(t(ASV_rhiz)) 
ASV_filtered_rhiz <- ASV_t_rhiz[rowSums(ASV_t_rhiz) >= 10000, ]
any(ASV_filtered_rhiz != floor(ASV_filtered_rhiz))
##"FALSE"

set.seed(123)
ASV_rare_rhiz <- rrarefy(ASV_filtered_rhiz, sample = 10000)
rowSums(ASV_rare_rhiz)

asv_rhiz <- as.data.frame(t(ASV_rare_rhiz))
asv_rhiz <- asv_rhiz[rowSums(asv_rhiz) > 0,]

#------------------
###========== 计算occupancy-abundance =======
###抽平
nReads_rhiz <- 10000

asv_PA_rhiz <- 1*((asv_rhiz>0)==1)
asv_occ_rhiz <- rowSums(asv_PA_rhiz)/ncol(asv_PA_rhiz)

asv_rel_rhiz <- apply(decostand(asv_rhiz, method="total", MARGIN=2),1, mean)
occ_abun_rhiz <- data.frame(asv_occ=asv_occ_rhiz, asv_rel=asv_rel_rhiz) %>%    
  rownames_to_column('asv')

ggplot(data=occ_abun_rhiz, aes(x=log10(asv_rel), y=asv_occ)) +
  geom_point(pch=21, fill='white') +
  labs(x="log10(mean relative abundance)", y="Occupancy")

###
## ASVs are ranked by per-sample occupancy following Burns et al. (2016); the
## core cut itself comes from the Bray-Curtis curve below. The delivered core
## sets were generated with this occupancy ranking.
asv_ranked_rhiz <- occ_abun_rhiz %>% arrange(desc(asv_occ)) %>%
  transmute(asv = asv, rank = asv_occ)


# calculating BC dissimilarity based on addition of ranked asvs
##all
# 样本对名称
sample_names_rhiz <- colnames(asv_rhiz)
pair_names_rhiz <- apply(combn(length(sample_names_rhiz), 2), 2,
                         function(idx) paste(sample_names_rhiz[idx], collapse = ' - '))
M_rhiz <- length(pair_names_rhiz)

# 计算某个前 i 个 ASV 的 Bray-Curtis 距离向量
calc_BC_rhiz <- function(i, asv_rhiz, asv_ranked_rhiz, nReads_rhiz) {
  current_asvs <- asv_ranked_rhiz$asv[1:i]
  current_matrix <- as.matrix(asv_rhiz[current_asvs, , drop = FALSE])
  
  dist_vec <- apply(combn(ncol(current_matrix), 2), 2, function(idx) {
    sum(abs(current_matrix[, idx[1]] - current_matrix[, idx[2]])) / (2 * nReads_rhiz)
  })
  return(dist_vec)
}

# 开并行
cl <- makeCluster(detectCores() - 4)
clusterExport(cl, c("asv_rhiz", "asv_ranked_rhiz", "nReads_rhiz", "calc_BC_rhiz"))

# 统一计算 1:nrow(asv_ranked)
results_rhiz <- parLapply(cl, 1:nrow(asv_ranked_rhiz), function(i) {
  calc_BC_rhiz(i, asv_rhiz, asv_ranked_rhiz, nReads_rhiz)
})

stopCluster(cl)

# 整理结果矩阵
result_matrix_rhiz <- matrix(NA, nrow = M_rhiz, ncol = nrow(asv_ranked_rhiz))
colnames(result_matrix_rhiz) <- as.character(1:nrow(asv_ranked_rhiz))

for (j in seq_along(results_rhiz)) {
  result_matrix_rhiz[, j] <- results_rhiz[[j]]
}

# 合并成数据框
BCaddition_rhiz <- data.frame(x_names = pair_names_rhiz, result_matrix_rhiz, check.names = FALSE)

# write.csv(BCaddition_rhiz, file = file.path(FIG_ROOT, 'data', '16s_rhiz_all_asv_BCaddition.csv'))


##转换
BCfull_rhiz <- BCaddition_rhiz
rownames(BCfull_rhiz) <- BCfull_rhiz$x_names
temp_BC_rhiz <- BCfull_rhiz
temp_BC_rhiz$x_names <- NULL
temp_BC_rhiz_matrix <- as.matrix(temp_BC_rhiz)

#######
BC_ranked_rhiz <- data.frame(rank = as.factor(row.names(t(temp_BC_rhiz_matrix))),t(temp_BC_rhiz_matrix)) %>% 
  gather(comparison, BC, -rank) %>%
  group_by(rank) %>%
  summarise(MeanBC=mean(BC)) %>%
  arrange(desc(-MeanBC)) %>%
  mutate(proportionBC=MeanBC/max(MeanBC))

Increase_rhiz <- BC_ranked_rhiz$MeanBC[-1]/BC_ranked_rhiz$MeanBC[-length(BC_ranked_rhiz$MeanBC)]
increaseDF_rhiz <- data.frame(IncreaseBC=c(0,(Increase_rhiz)), rank=factor(c(1:(length(Increase_rhiz)+1))))
BC_ranked_rhiz <- left_join(BC_ranked_rhiz, increaseDF_rhiz)
BC_ranked_rhiz <- BC_ranked_rhiz[-nrow(BC_ranked_rhiz),]

#Creating thresholds for core inclusion 
#(A)
fo_difference_rhiz <- function(pos){
  left <- (BC_ranked_rhiz$MeanBC[pos] - BC_ranked_rhiz$MeanBC[1]) / pos
  right <- (BC_ranked_rhiz$MeanBC[nrow(BC_ranked_rhiz)] - BC_ranked_rhiz$MeanBC[pos]) / (nrow(BC_ranked_rhiz) - pos)
  return(left - right)
}

BC_ranked_rhiz$fo_diffs <- NA
if (nrow(BC_ranked_rhiz) > 2) {BC_ranked_rhiz$fo_diffs[1:(nrow(BC_ranked_rhiz)-1)] <- sapply(1:(nrow(BC_ranked_rhiz)-1), fo_difference_rhiz)}

elbow_rhiz <- which.max(BC_ranked_rhiz$fo_diffs)


#(B)1%
lastCall_rhiz <- last(as.numeric(as.character(BC_ranked_rhiz$rank[(BC_ranked_rhiz$IncreaseBC>=1.005)])))

#######
df_plot_rhiz <- BC_ranked_rhiz[1:400, ]
ggplot(df_plot_rhiz, aes(x = factor(rank, levels = rank))) +
  geom_point(aes(y = proportionBC)) + theme_classic() +
  theme(strip.background = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), axis.line = element_line(size = 0.8)) +
  geom_vline(xintercept = elbow_rhiz, lty = 3, col = 'red', cex = .5) +
  geom_vline(xintercept = lastCall_rhiz, lty = 3, col = 'blue', cex = .5) +
  labs(x = 'ranked asvs', y = 'Bray-Curtis similarity') +
  annotate(geom = "text", x = elbow_rhiz + 30, y = .1, 
           label = paste("Elbow method (", elbow_rhiz, ")", sep=''), color = "red") +
  annotate(geom = "text", x = lastCall_rhiz + 30, y = .5, 
           label = paste("Last 0.5% increase (", lastCall_rhiz, ")", sep=''), color = "blue")


df_type_rhiz <- BC_ranked_rhiz[1:400,]
df_type_rhiz$color_group <- 'color1'
df_type_rhiz$color_group[267:400] <- 'color2'

p1_rhiz <- ggplot(df_type_rhiz, aes(x = factor(rank, levels = rank))) +
  geom_point(aes(y = proportionBC, color = color_group), size = 0.3, alpha = 0.7) +
  scale_color_manual(values = c("color1" = "#F3A332", "color2" = "grey60"), guide = "none") +
  scale_x_discrete(expand = expansion(add = 5)) +
  theme_classic() +
  theme(strip.background = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_text(size = 8, colour = "black", vjust = -2),
        axis.title.y = element_text(size = 8, colour = "black", vjust = 3),
        axis.ticks.x = element_blank(),
        axis.line = element_line(linewidth = 0.8),
        plot.margin = margin(t = 10, r = 20, b = 20, l = 20)) +
  geom_vline(xintercept = elbow_rhiz,    linetype = 3, colour = "red",     linewidth = 0.4) +
  geom_vline(xintercept = lastCall_rhiz, linetype = 3, colour = "#F3A332", linewidth = 0.4) +
  labs(x = "ranked ASVs",
       y = "Bray-Curtis similarity \nattributed to ranked membership") +
  annotate("text", x = elbow_rhiz + 100, y = 0.1,
           label = paste0("Elbow method (", elbow_rhiz, ")"), colour = "red", size = 2.8) +
  annotate("text", x = lastCall_rhiz + 10, y = 0.5,
           label = paste0("Last 0.5% increase (", lastCall_rhiz, ")"), colour = "#F3A332", size = 2.8)
p1_rhiz

ggsave(file.path(FIG_ROOT, "figures", "figS1_its_rhiz_ranked_ASV_line.png"),
       p1_rhiz , width = 9, height = 6, dpi = 600, bg = "white", units = "cm")
ggsave(file.path(FIG_ROOT, "figures", "figS1_its_rhiz_ranked_ASV_line.pdf"),
       p1_rhiz , width = 9, height = 6, dpi = 600, bg = "white", units = "cm")

#' Exercise 1:
#' Create a vector with all "core" asvs.

spp_rhiz <- t(asv_rhiz)
taxon_rhiz <- as.vector(rownames(asv_rhiz))

obs.np_rhiz <- sncm.fit(spp_rhiz, taxon_rhiz, stats=FALSE, pool=NULL)
sta.np_rhiz <- sncm.fit(spp_rhiz, taxon_rhiz, stats=TRUE, pool=NULL)

above.pred_rhiz <- sum(obs.np_rhiz$freq > (obs.np_rhiz$pred.upr), na.rm=TRUE)/sta.np_rhiz$Richness
below.pred_rhiz <- sum(obs.np_rhiz$freq < (obs.np_rhiz$pred.lwr), na.rm=TRUE)/sta.np_rhiz$Richness
neutral.pred_rhiz <- 1 - above.pred_rhiz - below.pred_rhiz
neutral.pred_rhiz ## 0.727955

occ_abun_rhiz$fill <- 'no'
occ_abun_rhiz$fill[occ_abun_rhiz$asv %in% asv_ranked_rhiz$asv[1:lastCall_rhiz]] <- 'core'

p2_rhiz <- ggplot() +
  geom_point(data=occ_abun_rhiz[occ_abun_rhiz$fill=='no',], aes(x = log10(asv_rel), y = asv_occ), pch=21, fill='gray45', color='gray45', alpha=0.8, size=1.8)+
  geom_point(data=occ_abun_rhiz[occ_abun_rhiz$fill!='no',], aes(x = log10(asv_rel), y = asv_occ), pch=21, fill="#F3A332", color="#F3A332", size=1.8) +
  theme_classic() +
  theme(axis.text= element_text(size = 5, color = "black"),
        axis.title.x = element_text(size = 8, color = "black", vjust = -2),
        axis.title.y = element_text(size = 8, color = "black", vjust = 3),
        axis.ticks = element_blank(),
        axis.line = element_line(size = 0.8),
        plot.margin = margin(t = 20, r = 20, b = 20, l = 20)) +
  geom_line(color='black', data=obs.np_rhiz, size=1, aes(y=obs.np_rhiz$freq.pred, x=log10(obs.np_rhiz$p)), alpha=0.25) +
  geom_line(color='black', lty='twodash', size=1, data=obs.np_rhiz, aes(y=obs.np_rhiz$pred.upr, x=log10(obs.np_rhiz$p)), alpha=0.25)+
  geom_line(color='black', lty='twodash', size=1, data=obs.np_rhiz, aes(y=obs.np_rhiz$pred.lwr, x=log10(obs.np_rhiz$p)), alpha=0.25)+
  labs(x="log10(mean relative abundance)", y="Occupancy")
p2_rhiz

ggsave(file.path(FIG_ROOT, "figures", "figS1_its_rhiz_core_ASV.png"),
       p2_rhiz , width = 9, height = 8, dpi = 600, bg = "white", units = "cm")
ggsave(file.path(FIG_ROOT, "figures", "figS1_its_rhiz_core_ASV.pdf"),
       p2_rhiz , width = 9, height = 8, dpi = 600, bg = "white", units = "cm")

data1_rhiz <- occ_abun_rhiz[occ_abun_rhiz$fill =='core',]
write.csv(data1_rhiz, file.path(FIG_ROOT, 'data', 'dadou_its_0.005rhiz_core_ASV.csv'),row.names = F)
