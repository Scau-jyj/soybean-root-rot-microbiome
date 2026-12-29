library(tidyverse)
library(Hmisc)
library(ComplexHeatmap)
library(circlize)

## ---- 项目根目录 -------------------------------------------------------------
## 从项目根目录（含 data/ 的那一层）运行时指向 "."，从 code/ 内运行时指向 ".."
## 全部使用相对路径，因此整个文件夹可以移动或改名而不必改代码
FIG_ROOT <- "."
if (!dir.exists(file.path(FIG_ROOT, "data"))) {
  if (dir.exists(file.path("..", "data"))) {
    FIG_ROOT <- ".."
  } else {
    stop("Run from the project root (the folder that contains data/).", call. = FALSE)
  }
}
DIR_DATA <- file.path(FIG_ROOT, "data")
DIR_FIG  <- file.path(FIG_ROOT, "figures")
DIR_OUT  <- file.path(FIG_ROOT, "output")
dir.create(DIR_FIG, recursive = TRUE, showWarnings = FALSE)
dir.create(DIR_OUT, recursive = TRUE, showWarnings = FALSE)

#===== 读入数据 =====
genus_16s <- read.csv(file.path(DIR_DATA, "16s_level-6.csv"), row.names = 1, check.names = FALSE)

pathogen <- read.csv(file.path(DIR_DATA, "pathogen_genes_relative_abundance.csv"),
                     row.names = 1, check.names = FALSE)
pathogen_tab <- pathogen[, 1:2]
patho_cols <- colnames(pathogen_tab)
stopifnot(all(c("Fusarium", "Athelia") %in% patho_cols))

genus_16s$sampleID    <- rownames(genus_16s)
pathogen_tab$sampleID <- rownames(pathogen_tab)

comb_all <- dplyr::left_join(genus_16s, pathogen_tab, by = "sampleID")

#===== 清理列，过滤坏属（复合属保留）=====
meta_cols  <- c("sampleID", "period", "niche", "type", "disease", "grade")
taxa_all   <- setdiff(colnames(comb_all), c(meta_cols, patho_cols))

# 提取 g__ 短名：数字判断必须在短名上做，整条谱系都以 d__ 开头，直接匹配 ^[0-9] 永远失效
g_short <- function(x) {
  if (is.na(x) || !grepl("g__", x)) return(as.character(x))
  parts <- strsplit(x, ";", fixed = TRUE)[[1]]
  g <- parts[grepl("^g__", parts)]
  if (length(g) == 0) return("")
  g <- sub("^g__", "", g)
  g <- g[g != ""]
  paste(g, collapse = "/")
}
short_all <- vapply(taxa_all, g_short, character(1))

drop_taxa <- taxa_all[
  grepl("^[0-9]", short_all) |
    grepl("unclassified|uncultured|unknown|^NA$|^$", short_all, ignore.case = TRUE) |
    grepl(";__$", taxa_all)
]

bac_col <- setdiff(taxa_all, drop_taxa)
bac_col <- bac_col[!is.na(bac_col) & bac_col != ""]
cat("清理后保留的属数量：", length(bac_col), "\n")

#===== 至少 20% 样本中检出的属才进入相关分析 =====
det <- colMeans(comb_all[bac_col] > 0, na.rm = TRUE)
bac_col <- intersect(bac_col, names(det)[det >= 0.2])
cat("检出率>=20%的属数量：", length(bac_col), "\n")

#===== 属列数值化 =====
comb_all[taxa_all] <- lapply(comb_all[taxa_all], function(z) {
  if (is.numeric(z)) z else as.numeric(as.character(z))
})

#===== 细菌 reads 归一化为相对丰度 =====
depth_16s <- rowSums(comb_all[taxa_all], na.rm = TRUE)
comb_all[bac_col] <- lapply(comb_all[bac_col], function(z) z / depth_16s)
cat("16S 每样本总 reads：min", round(min(depth_16s)),
    " max", round(max(depth_16s)), "\n")

#===== 分块网格 =====
stage_vec  <- c("Seedling", "Podding", "Maturity")
niche_vec  <- c("Root", "Rhizosphere")
block_grid <- expand.grid(stage = c(stage_vec, "All"), niche = niche_vec,
                          stringsAsFactors = FALSE)

cor_res_raw <- tibble::tibble()

#===== 循环分块计算 Spearman =====
# 两个病原菌各占 rcorr 结果的一列，相关系数彼此独立计算
for (b in seq_len(nrow(block_grid))) {
  s_now <- block_grid$stage[b]
  n_now <- block_grid$niche[b]

  if (s_now == "All") {
    sub_df <- dplyr::filter(comb_all, niche == n_now)
  } else {
    sub_df <- dplyr::filter(comb_all, period == s_now, niche == n_now)
  }

  if (nrow(sub_df) < 5) next
  if (all(sub_df$Fusarium == 0, na.rm = TRUE) &&
      all(sub_df$Athelia == 0, na.rm = TRUE)) next
  cat(n_now, s_now, "n =", nrow(sub_df), "\n")

  bac_here <- bac_col[bac_col %in% colnames(sub_df)]
  if (length(bac_here) < 2) next

  mat_taxa  <- dplyr::select(sub_df, dplyr::all_of(bac_here)) %>% as.matrix()
  mat_patho <- dplyr::select(sub_df, dplyr::all_of(patho_cols)) %>% as.matrix()
  mat_all   <- cbind(mat_taxa, mat_patho)

  cor_out <- rcorr(mat_all, type = "spearman")
  rho_mat <- cor_out$r
  p_mat   <- cor_out$P

  for (pg in patho_cols) {
    cor_res_raw <- dplyr::bind_rows(
      cor_res_raw,
      tibble::tibble(genus    = bac_here,
                     pathogen = pg,
                     niche    = n_now,
                     stage    = s_now,
                     rho      = rho_mat[bac_here, pg],
                     pval     = p_mat[bac_here, pg]))
  }
}

#===== 分板块 BH 校正 =====
# 每个 "病原 x 区室 x 时期" 板块内，跨属做一次 BH
cor_res_q <- cor_res_raw %>%
  dplyr::group_by(pathogen, niche, stage) %>%
  dplyr::mutate(q_block = p.adjust(pval, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(sig = !is.na(rho) & !is.na(q_block) &
                  abs(rho) >= 0.4 & q_block < 0.05)

write.csv(cor_res_q, file.path(DIR_OUT, "fig4_spearman_allstat.csv"), row.names = FALSE)

#===== 统一门槛：|rho| >= 0.4 的属全部进入图 =====
ok_genus <- function(x) !is.na(x) & grepl("g__", x)

tax_plot <- function(pg) {
  cor_res_q %>%
    dplyr::filter(pathogen == pg, abs(rho) >= 0.4 & q_block < 0.05, ok_genus(genus)) %>%
    dplyr::pull(genus) %>% unique()
}
tax_F <- tax_plot("Fusarium")
tax_A <- tax_plot("Athelia")
cat("Fusarium 入图属数：", length(tax_F), "  Athelia 入图属数：", length(tax_A), "\n")

#===== 短属名提取：取 g__ 后面的部分 =====
short_genus <- function(x) {
  if (is.na(x) || !grepl("g__", x)) return(as.character(x))
  parts <- strsplit(x, ";", fixed = TRUE)[[1]]
  g <- parts[grepl("^g__", parts)]
  if (length(g) == 0) return("Unclassified")
  g <- sub("^g__", "", g)
  g <- g[g != ""]
  g[g == "Burkholderia-Caballeronia-Paraburkholderia"] <- "BCP group"
  if (length(g) == 0) return("Unclassified")
  paste(g, collapse = "/")
}

for (tx in list(F = tax_F, A = tax_A)) {
  d <- unique(vapply(tx, short_genus, character(1)))
  d <- d[duplicated(d)]
  if (length(d)) cat("注意：短属名重复：", paste(d, collapse = ", "), "\n")
}

#===== 版面参数 =====
COL_W   <- 0.8
ROW_H   <- 0.5

## 缺失格的填充色。rho 无法计算（该属在该板块的全部样本中丰度为 0，方差为 0）
## 与 rho = 0 是两件事，后者由色标中点 white 表示，因此缺失格必须与白色区分。
## grey94 在 8 cm 单栏宽下仍能看出是浅灰而非白，同时不压过淡的色块。
NA_COL  <- "grey94"

stage_order <- c("Seedling", "Podding", "Maturity", "All")
niche_order <- c("Root", "Rhizosphere")

#===== 构造热图矩阵：Root 和 Rhizosphere 拼成 8 列，行集共用 =====
build_mat2 <- function(dat, sel_pathogen, tax_set) {
  dd <- dplyr::filter(dat, pathogen == sel_pathogen, genus %in% tax_set)

  rho_w <- dd %>%
    dplyr::select(genus, niche, stage, rho) %>%
    tidyr::pivot_wider(names_from = c(niche, stage), values_from = rho) %>%
    tibble::column_to_rownames("genus")
  q_w <- dd %>%
    dplyr::select(genus, niche, stage, q_block) %>%
    tidyr::pivot_wider(names_from = c(niche, stage), values_from = q_block) %>%
    tibble::column_to_rownames("genus")
  all_cols <- paste(rep(niche_order, each = length(stage_order)),
                    rep(stage_order, length(niche_order)), sep = "_")
  miss_c <- setdiff(all_cols, colnames(rho_w))
  if (length(miss_c)) { rho_w[miss_c] <- NA_real_; q_w[miss_c] <- NA_real_ }
  rho_w <- rho_w[, all_cols, drop = FALSE]
  q_w   <- q_w[, all_cols, drop = FALSE]

  miss_r <- setdiff(tax_set, rownames(rho_w))
  if (length(miss_r)) {
    add <- matrix(NA_real_, nrow = length(miss_r), ncol = ncol(rho_w),
                  dimnames = list(miss_r, colnames(rho_w)))
    rho_w <- rbind(rho_w, add); q_w <- rbind(q_w, add)
  }
  # 星号：只在 |rho| >= 0.4 且 q < 0.05 的格子
  star_w <- matrix("", nrow = nrow(rho_w), ncol = ncol(rho_w), dimnames = dimnames(rho_w))
  for (i in seq_len(nrow(rho_w))) {
    for (j in seq_len(ncol(rho_w))) {
      r <- rho_w[i, j]; q <- q_w[i, j]
      if (!is.na(r) && !is.na(q) && abs(r) >= 0.4 && q < 0.05) {
        star_w[i, j] <- if (q < 0.001) "***" else if (q < 0.01) "**" else "*"
      }
    }
  }
  # 行按全图最大 |rho| 排序
  ord <- order(-apply(abs(rho_w), 1, max, na.rm = TRUE))
  rho_w  <- rho_w[ord, , drop = FALSE]
  star_w <- star_w[ord, , drop = FALSE]
  rn <- vapply(rownames(rho_w), short_genus, character(1))
  rownames(rho_w)  <- rn
  rownames(star_w) <- rn
  col_split <- factor(sub("^([^_]*)_.*$", "\\1", all_cols), levels = niche_order)
  list(rho = as.matrix(rho_w), star = star_w,
       col_split = col_split, col_lab = sub("^[^_]*_", "", all_cols))
}

probe_pad <- function(ht, W, H) {
  f <- tempfile(fileext = ".png")
  png(f, width = W, height = H, units = "cm", res = 200)
  ComplexHeatmap::draw(ht)
  dev.off()
  im <- png::readPNG(f)
  h <- dim(im)[1]; w <- dim(im)[2]
  g <- (im[, , 1] + im[, , 2] + im[, , 3]) / 3
  d <- g < 0.985
  rr <- which(rowSums(d) > 0); cc <- which(colSums(d) > 0)
  unlink(f)
  c(l = (cc[1] - 1) / w * W, r = (w - cc[length(cc)]) / w * W,
    t = (rr[1] - 1) / h * H, b = (h - rr[length(rr)]) / h * H,
    empty = length(rr) == 0)
}

#===== 绘图函数：8 列一张图，column_split 分 Root / Rhizosphere =====
draw_ht <- function(mat_list, pathogen_name, stem, force_W = NULL) {
  n <- nrow(mat_list$rho)
  body_w <- COL_W * ncol(mat_list$rho)
  body_h <- ROW_H * n

  col_fun <- circlize::colorRamp2(c(-1, 0, 1), c("#9998FF", "white", "#EDC10B"))
  ht <- ComplexHeatmap::Heatmap(
    mat_list$rho,
    col = col_fun,
    cluster_rows = FALSE, cluster_columns = FALSE,
    na_col = NA_COL,
    name = "Spearman rho",
    column_split = mat_list$col_split,
    column_title = niche_order,
    column_labels = mat_list$col_lab,
    column_gap = grid::unit(0.4, "cm"),
    row_names_side = "left",
    row_names_gp = grid::gpar(fontsize = 6, fontface = "italic"),
    column_names_gp = grid::gpar(fontsize = 7),
    column_names_rot = 45,
    column_title_gp = grid::gpar(fontsize = 9),
    show_heatmap_legend = FALSE,
    width  = grid::unit(body_w, "cm"),
    height = grid::unit(body_h, "cm"),
    heatmap_legend_param = list(
      title = "Spearman rho",
      title_gp = grid::gpar(fontsize = 6),
      labels_gp = grid::gpar(fontsize = 6),
      legend_height = grid::unit(3.8, "cm"),
      grid_width  = grid::unit(0.5, "cm")
    ),
    cell_fun = function(j, i, x, y, w2, h2, fill) {
      v <- mat_list$rho[i, j]
      if (is.na(v)) return()
      txt <- sprintf("%.2f", v)
      star <- mat_list$star[i, j]
      if (nzchar(star)) txt <- paste0(txt, star)
      grid::grid.text(txt, x, y,
                      gp = grid::gpar(fontsize = 6,
                                      fontface = ifelse(nzchar(star), "bold", "plain")))
    }
  )
  # 按内容自适应画布
  min_dim <- function(which, other, need) {
    lo <- 3; hi <- 36
    for (i in 1:8) {
      mid <- (lo + hi) / 2
      p <- if (which == "W") probe_pad(ht, mid, other) else probe_pad(ht, other, mid)
      if (p["empty"] == 0 && all(p[names(need)] >= need)) hi <- mid else lo <- mid
    }
    hi
  }
  W <- if (is.null(force_W)) min_dim("W", 30, c(l = 0.35, r = 0.45)) else force_W
  H <- min_dim("H", W, c(t = 0.65, b = 0.30))
  p <- probe_pad(ht, W, H)
  title_y <- 1 - (p["t"] / H) / 2
  cat("SIZE", stem, "W =", round(W, 2), "H =", round(H, 2),
      "t/b/l/r =", paste(round(p[c("t","b","l","r")], 2), collapse = "/"), "\n")

  pdf(file.path(DIR_FIG, paste0(stem, ".pdf")), width = W / 2.54, height = H / 2.54)
  ComplexHeatmap::draw(ht)
  grid::grid.text(pathogen_name, x = 0.5, y = title_y,
                  gp = grid::gpar(fontsize = 9, fontface = "italic"))
  dev.off()

  png(file.path(DIR_FIG, paste0(stem, ".png")),
      width = W, height = H, units = "cm", res = 600)
  ComplexHeatmap::draw(ht)
  grid::grid.text(pathogen_name, x = 0.5, y = title_y,
                  gp = grid::gpar(fontsize = 9, fontface = "italic"))
  dev.off()

  invisible(c(W = W, H = H))
}

#===== 两张图 =====
m_F <- build_mat2(cor_res_q, "Fusarium", tax_F)
m_A <- build_mat2(cor_res_q, "Athelia", tax_A)

## 行名区宽度决定热图本体在图幅内的起点。两图行数不同，最长属名也不同
## （Fusarium 侧为 Clostridium_sensu_stricto_11），若各按内容取宽，本体起点
## 相差约 0.4 cm，上下叠放时列不对齐。取两者最长属名为共同宽度，较短的一侧
## 在左侧补空格，使两图行名区等宽、本体起点一致。
## 文本宽度要用图形设备度量；此时还没有开画布，若直接调用，R 会打开默认
## pdf 设备并在项目根留下 Rplots.pdf。量文本用的是 pdf 设备的默认字体，
## 与 draw_ht 写出的 pdf 一致，因此开一个临时 pdf 量完关掉、删除。
.METRIC_DEV <- tempfile(fileext = ".pdf")
pdf(.METRIC_DEV, width = 7, height = 7)
lab_w <- function(s) {
  g <- grid::textGrob(s, gp = grid::gpar(fontsize = 6, fontface = "italic"))
  grid::convertWidth(grid::grobWidth(g), "cm", valueOnly = TRUE)
}
pad_labels <- function(m, target) {
  lab  <- rownames(m$rho)
  n_sp <- ceiling((target - vapply(lab, lab_w, numeric(1))) / lab_w(" "))
  new  <- paste0(vapply(pmax(n_sp, 0L), function(k) strrep(" ", k), character(1)), lab)
  rownames(m$rho) <- new; rownames(m$star) <- new
  m
}
lab_target <- max(vapply(c(rownames(m_F$rho), rownames(m_A$rho)), lab_w, numeric(1)))
cat("行名区共同宽度：", round(lab_target, 2), "cm\n")
m_F <- pad_labels(m_F, lab_target)
m_A <- pad_labels(m_A, lab_target)
dev.off(); unlink(.METRIC_DEV)

sz_F <- draw_ht(m_F, "Fusarium", "fig4_Fusarium")
draw_ht(m_A, "Athelia", "fig4_Athelia", force_W = unname(sz_F["W"]))

#===== 单独输出图例 =====
col_fun_lgd <- circlize::colorRamp2(c(-1, 0, 1), c("#9998FF", "white", "#EDC10B"))
lgd_rho <- ComplexHeatmap::Legend(
  col_fun = col_fun_lgd,
  title = "Spearman's \u03c1",
  title_position = "topcenter",
  title_gp = grid::gpar(fontsize = 6),
  labels_gp = grid::gpar(fontsize = 6),
  legend_height = grid::unit(3, "cm"),
  grid_width = grid::unit(0.4, "cm")
)
## 同一图例内说明缺失格，读者不必回图注才能判断灰格含义
## 灰格填充很浅，图例方块加一圈细边，保证在白底上仍能看出这是图例项
lgd_na <- ComplexHeatmap::Legend(
  labels = "Not detected",
  type = "points",
  pch = 22,
  size = grid::unit(0.4, "cm"),
  legend_gp = grid::gpar(fill = NA_COL, col = "grey55", lwd = 0.4),
  labels_gp = grid::gpar(fontsize = 6),
  grid_height = grid::unit(0.4, "cm"),
  grid_width = grid::unit(0.4, "cm")
)
lgd_all <- ComplexHeatmap::packLegend(lgd_rho, lgd_na, direction = "vertical",
                                      gap = grid::unit(0.35, "cm"))

png(file.path(DIR_FIG, "fig4_legend.png"), width = 2.8, height = 5.0, units = "cm", res = 600)
ComplexHeatmap::draw(lgd_all)
dev.off()
cairo_pdf(file.path(DIR_FIG, "fig4_legend.pdf"), width = 2.8 / 2.54, height = 5.0 / 2.54)
ComplexHeatmap::draw(lgd_all)
dev.off()

#===== 核对统计 =====
cat("\n|rho| >= 0.4 且 q < 0.05 的板块计数：\n")
print(cor_res_q %>% dplyr::filter(abs(rho) >= 0.4 & q_block < 0.05) %>%
        dplyr::count(pathogen, niche))

## sessionInfo 由 run_all.R 在四步跑完后统一记录。本脚本不再写该文件：若单独
## 运行第一步，用只加载了热图依赖的会话覆盖完整记录，会把实际用到的
## pwalign、Biostrings 等从记录里抹掉。
