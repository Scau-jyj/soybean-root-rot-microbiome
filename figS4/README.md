# Fig. S4（改）：健康与根腐病（G）植株的 LEfSe 富集属点图

## 数据来源

LEfSe 按 **发育时期 × 生态位** 分别比较健康（No）与根腐病（G）植株，LDA ≥ 2、alpha = 0.05；本目录只读取每个比较的 `.significant.res` 结果，共 12 个文件，均原样复制，未改动内容。

- 细菌：`D:\大豆\xijun\lefse热图\type_G\` 下 6 个
  `{root,rhizo}_{seed,pod,matur}_No_vs_G_LDA2.significant.res`
- 真菌：`D:\大豆\zhenjun（136）\lefse_heatmap\lef\` 下 6 个
  `{root,rhizo}_{seed,pod,matur}_No_vs_G_LDA2.significant.res`

文件放在 `data/bacteria/` 与 `data/fungi/`。

## 读取与筛选规则

1. 只纳入第 3 列为 `No` 或 `G` 的行。原 `.significant.res` 由 `grep -E 'No|G'` 生成，混入了 taxon 名称含 G 或 No 的不显著行（第 3 列为空），这些行不纳入。
2. 只保留属水平行：taxon 字符串含 `g__` 且不含 `s__`；`Group` 为 No/G 的行中无种水平记录。
3. 剔除“属名与自身更高阶元同名”的占位行：g__ 标签等于同一 taxon 字符串中的 f__、o__、c__ 或 p__ 名称时，视为分类器沿用的科/目/纲名而非属。本次剔除：Anaerolineae、Babeliales、Fimbriimonadaceae、Pedosphaeraceae、Saccharimonadales，以及 TK10、bacteriap25、Subgroup_7、SJA_15、67_14、MB_A2_108、IMCC26256、4_29_1、JG30_KF_CM66 等。
4. 剔除占位词：uncultured、unidentified 等（uncultured 20 行、unidentified 11 行）。
5. 带数字的标签中，只保留确有命名的属：Clostridium sensu stricto 5、9、12，Ellin6055，Ellin6067；其余未培养类群的编号占位（Subgroup_10、P3OB_42、ADurb_Bin063_1 等）不纳入。
6. 保留 Candidatus 属（Candidatus Berkiella、Candidatus Paracaedibacter、Candidatus Solibacter）。
7. 多属合并类群在图中用短名：ANPR group、BCP group；Methylobacterium_Methylorubrum 记为 Methylobacterium。Clostridium sensu stricto 5/9/12 与 Candidatus 属名中的下划线改为空格。
8. 每个 (生态位, 时期, 属) 只允许一条记录；脚本遇到重复会直接报错并停止（当前数据无重复）。

纳入数量（已与原始文件独立核对）：

- 细菌：**72 属 / 89 个点**（No 富集 53 个，G 富集 36 个）
- 真菌：**48 属 / 54 个点**（No 富集 37 个，G 富集 17 个）；真菌根、苗期无显著属

## 编码与图例

- 横轴：时期（Seedling、Podding、Maturity）；分面：Root、Rhizosphere。
- 纵轴：属名（斜体；ANPR group、BCP group 及 Candidatus 的 “Candidatus” 用正体），按门（仅用于排序，不再着色）、生态位和最早时期排列。
- 点大小：LEfSe LDA score（第 4 列），三档：2–3、3–4、≥ 4；图例名 **LDA score**。
- 点颜色：**LogMax**（第 2 列按分组定符号，No 富集为负、G 富集为正），绿色 = 健康富集，白色 = 0，橙色 = G 富集；连续渐变色条范围 −6 到 6，刻度 −6 到 6、步长 2。
- 色条两端直接标注方向：左端（负值、绿色）标 **Healthy**，右端（正值、橙色）标 **G**，文字颜色与对应端点一致；色条标题仍为 “LogMax”。

## 文件

- `code/figS4_lefse_dot.R`：绘图脚本，从项目根运行 `Rscript code/figS4_lefse_dot.R`（相对路径，输出到 `figures/`）。
- `data/bacteria/`、`data/fungi/`：12 个 LEfSe 结果文件。
- `figures/figS4_lefse_dot_{bacteria,fungi}.pdf|png`：主图，600 dpi。两张图的 Root / Rhizosphere 绘图区（分面）宽度统一固定为 2.38 cm，属名栏按各自最长属名自然取宽，因此细菌外框 8.51 × 22.90 cm、真菌 7.37 × 15.70 cm。分面标题（Root、Rhizosphere）不加粗。
- `figures/figS4_lefse_dotlegend_{bacteria,fungi}.pdf|png`：独立图例（LDA score 大小图例 + LogMax 渐变色条，色条两端标 Healthy 与 G）。

注：ggplot2 4.0 下 `guide_colourbar` 在本机报错，图例中的色条改用栅格面板单独绘制；主图、独立图例的大小与色条使用同一套标度函数，颜色与点一致。
