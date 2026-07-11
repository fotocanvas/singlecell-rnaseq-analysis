# 可视化参考代码

> 本文件汇总了用户提供的可视化脚本代码，在绘制图表时应参考这些模式。

---

## 1. UMAP图美化（ggunchull + ggrepel）

来源: `UMP优化脚本.txt`

### 核心代码

```r
library(ggunchull)
library(ggrepel)
library(ggplot2)
library(dplyr)

# 定义色板
cols <- c(colorRampPalette(c("#1f78b4", "#a6cee3"))(3),
          colorRampPalette(c("#33a02c", "#b2df8a"))(3), "#df65b0",
          colorRampPalette(c("#fdbf6f", "#ff7f00"))(3),
          "#696969", "#d8bfd8", "#008b00", "#fb9a99", "#8b5a2b", "#da70d6",
          colorRampPalette(c("#66cdaa", "#5f9ea0"))(2),
          colorRampPalette(c("#cab2d6", "#6a3d9a"))(6),
          "#1c6597", "#cc6805", "#c6abd4", "#569395", "#dc65d8", "#f99190",
          "#057605", "#575757"
)

# 为cell type重新排序（根据实际数据调整levels）
obj$cell_type <- factor(obj$cell_type,
                        levels = c("FB-I", "FB-III", "FB-prolif",
                                   "Spi-I", "Spi-II", "Spi-mig", "Gra",
                                   "Bas-I", "Bas-mig", "Bas-prolif",
                                   "MEL", "HF", "PC-vSMC", "LE", "VE", "Mast-cell",
                                   "Th", "NK-cell",
                                   "Mono-Mac", "cDC1", "cDC2", "DC3",
                                   "Plasma_Bcell", "LC"),
                        ordered = TRUE)

meta <- cbind(obj@meta.data, obj@reductions$umap@cell.embeddings)

# 为每个cell type指定颜色
names(cols) <- levels(factor(c(levels(meta$cell_type), levels(meta$main_type)),
                      levels = c(levels(meta$cell_type), levels(meta$main_type)),
                      ordered = TRUE))

# 计算每个label所处的位置（细胞大类标签定位，可手动调整）
main_type_med <- meta %>%
                 group_by(main_type) %>%
                 summarise(UMAP_1 = median(UMAP_1) - 1, UMAP_2 = median(UMAP_2) - 1)

# 绘制美化UMAP
ggplot(meta, aes(x = UMAP_1, y = UMAP_2)) +
       stat_unchull(aes(fill = main_type, color = main_type),
                    alpha = 0.05, size = 1, lty = 2, delta = 0.25, show.legend = FALSE) +
       geom_point(aes(color = cell_type), size = 0.2, show.legend = FALSE) +
       scale_x_continuous(breaks = NULL) +
       scale_y_continuous(breaks = NULL) +
       scale_color_manual(values = cols) +
       geom_text_repel(aes(label = main_type, color = main_type),
                       fontface = "bold", data = main_type_med, show.legend = FALSE, size = 6) +
       theme(aspect.ratio = 1,
             panel.background = element_blank(),
             panel.grid = element_blank(),
             axis.line = element_line(arrow = arrow(type = "closed")),
             axis.title = element_text(hjust = 0.05, size = 12))
```

### 要点说明
- `stat_unchull` 给cluster加外轮廓线，`delta` 控制曲线外扩距离，`lty=2` 为虚线
- `geom_text_repel` 添加细胞大类label，`data` 指定label位置
- 箭头状坐标轴通过 `scale_x/y_continuous(breaks = NULL)` 和 `theme(axis.line = element_line(arrow = ...))` 实现
- `aspect.ratio = 1` 保证图形比例一致

---

## 2. 气泡图（DotPlot）分群和配色

来源: `气泡图分群和配色.txt`

### 基础DotPlot代码

```r
deg <- FindAllMarkers(object = sce, min.pct = 0.1, only.pos = TRUE,
                      test.use = "wilcox")
top5_genes <- deg %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC, with_ties = FALSE) %>%
  ungroup() %>%
  distinct(gene, .keep_all = TRUE)

genes_to_plot <- top5_genes$gene

DotPlot(sce, features = genes_to_plot) +
  RotatedAxis() +
  theme(axis.text.x = element_text(face = "italic"))
```

### 配色方案1（RdBu）

```r
DotPlot(sce, features = gene_list) +
  scale_color_gradientn(
    colors = rev(brewer.pal(7, "RdBu")),
    guide = guide_colorbar(title = "Mean expression", barwidth = 0.8, barheight = 4)
  ) +
  scale_size_continuous(
    range = c(0, 5),
    breaks = c(25, 50, 75, 100),
    labels = c("25", "50", "75", "100")
  ) +
  guides(size = guide_legend(
    title = "Fraction of cells (%)",
    override.aes = list(shape = 21, colour = "black", fill = NA, stroke = 0.5)
  )) +
  theme_bw() +
  theme(
    strip.background = element_blank(),
    strip.text = element_blank(),
    panel.spacing = unit(0.1, "lines"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.major = element_line(color = "grey95", linewidth = 0.2),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "italic"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_blank(),
    plot.margin = margin(10, 10, 10, 10)
  )
```

### 配色方案2（蓝-白-红）

```r
scale_color_gradientn(
  colors = c("#2166ac", "#f7f7f7", "#b2182b"),
  guide = guide_colorbar(title = "Mean expression")
)
```

### 要点说明
- 基因名用斜体 `face = "italic"`
- `theme_bw()` + 细网格线 (`panel.grid.major = element_line(color = "grey95", linewidth = 0.2)`)
- 自定义图例标题和样式
- `scale_size_continuous(range = c(0, 5))` 控制点大小范围

---

## 3. 多组差异分析综合火山图

来源: `多组差异分析火山图R.txt`

### 核心代码

```r
library(tidyverse)
library(ggrepel)
library(ggfun)
library(ggnewscale)

# 数据预处理
all_deg <- all_deg %>%
  dplyr::mutate(group = paste(sampleA, "VS", sampleB)) %>%
  left_join(gene_id2name, by = "gene_id") %>%
  mutate(direction = case_when(
    log2FoldChange > 1 & padj < 0.05 ~ "Up",
    log2FoldChange < -1 & padj < 0.05 ~ "Down",
    TRUE ~ "Ns"
  ))

# 选择每组每方向top5基因
top5_genes <- all_deg %>%
  dplyr::filter(direction %in% c("Up", "Down")) %>%
  dplyr::group_by(group, direction) %>%
  dplyr::slice_max(order_by = abs(log2FoldChange), n = 5, with_ties = FALSE) %>%
  dplyr::ungroup() %>%
  na.omit()

# 添加jitter位置
set.seed(123)
all_deg <- all_deg %>%
  mutate(jittered_group = jitter(as.numeric(as.factor(group)), amount = 0.4))

top5_genes <- top5_genes %>%
  left_join(
    all_deg %>% select(group, gene_name, jittered_group),
    by = c("group", "gene_name")
  )

# 绘图
ggplot(data = all_deg) +
  # Ns点
  geom_jitter(
    data = all_deg %>% filter(direction == "Ns"),
    aes(x = jittered_group, y = log2FoldChange,
        color = direction, size = abs(log2FoldChange), alpha = abs(log2FoldChange)),
    width = 0, shape = 16
  ) +
  # Up/Down点
  geom_jitter(
    data = all_deg %>% filter(direction != "Ns"),
    aes(x = jittered_group, y = log2FoldChange,
        color = direction, size = abs(log2FoldChange), alpha = abs(log2FoldChange)),
    width = 0, shape = 16
  ) +
  # 底部group色块
  geom_tile(
    aes(x = as.numeric(as.factor(group)), y = 0, fill = group),
    height = 1.5, alpha = 0.6
  ) +
  geom_text(
    data = all_deg %>% select(group) %>% distinct(group, .keep_all = TRUE),
    aes(x = as.numeric(as.factor(group)), y = 0, label = group),
    size = 4.5
  ) +
  scale_fill_manual(values = c("#8dd3c7", "#ffffb3", "#bebada", "#fb8072")) +
  new_scale_fill() +
  # Top5高亮点
  geom_jitter(
    data = top5_genes,
    aes(x = jittered_group, y = log2FoldChange,
        size = abs(log2FoldChange), fill = direction),
    width = 0, shape = 21, stroke = 1.2, color = "black", alpha = 0.8
  ) +
  # 基因标签
  geom_text_repel(
    data = top5_genes,
    aes(x = jittered_group, y = log2FoldChange, label = gene_name),
    box.padding = unit(0.4, "lines"),
    point.padding = unit(0.2, "lines"),
    segment.color = "black",
    force = 1.5,
    max.overlaps = Inf
  ) +
  # 参考线
  geom_hline(yintercept = c(-1, 1)) +
  scale_y_continuous(limits = c(-10, 10)) +
  scale_size(range = c(0.2, 5)) +
  scale_alpha(range = c(0.05, 0.6)) +
  scale_color_manual(
    values = c("Up" = "#f46d43", "Ns" = "#bdbdbd", "Down" = "#0080BB")
  ) +
  scale_fill_manual(
    values = c("Up" = "#f46d43", "Down" = "#0080BB"),
    guide = "none"
  ) +
  scale_x_continuous(
    breaks = 1:length(unique(all_deg$group)),
    labels = unique(all_deg$group)
  ) +
  labs(x = "group", y = "log2 Fold Change",
       title = "Gene Expression by Group and Direction") +
  theme_bw() +
  theme(
    axis.text = element_text(color = "#000000", size = 12),
    axis.title = element_text(color = "#000000", size = 14),
    panel.grid = element_blank(),
    legend.background = element_rect(color = "#969696")
  )

# 保存
ggsave("volcano_plot.pdf", height = 6, width = 12, dpi = 600)
```

### 要点说明
- 使用 `ggnewscale::new_scale_fill()` 实现同一图中两个fill映射
- x轴用 `jitter(as.numeric(as.factor(group)), amount = 0.4)` 实现分组内抖动
- 底部 `geom_tile` + `geom_text` 添加group标签色块
- Up = `#f46d43` (橙红), Down = `#0080BB` (蓝), Ns = `#bdbdbd` (灰)
- `shape = 21` 空心圆 + `fill` 填充 + `color = "black"` 黑边

---

## 4. scop热图风格（GroupHeatmap参考）

来源: `单细胞工具算法/scop/R/GroupHeatmap.R`

### 关键参数模式

```r
# scop::GroupHeatmap 的关键风格特征：
# - exp_method = "zscore" (Z-score标准化)
# - 配色: RdBu, limits = c(-2, 2)
# - 添加dot: add_dot = TRUE, exp_cutoff = 0
# - border = TRUE
# - 按group分组
# - feature_split 支持基因分群
# - flip = FALSE (默认)
```

### 等效ComplexHeatmap风格

```r
library(ComplexHeatmap)
library(circlize)

# 计算平均表达
avg_exp <- AverageExpression(seurat_obj, features = marker_genes, group.by = "cell_type")
avg_exp_matrix <- as.matrix(avg_exp$RNA)
avg_exp_scaled <- t(scale(t(avg_exp_matrix)))

# 列注释
col_annotation <- HeatmapAnnotation(
  Celltype = colnames(avg_exp_scaled),
  col = list(Celltype = cell_type_colors),
  annotation_name_gp = gpar(fontsize = 10)
)

# 绘制
Heatmap(
  avg_exp_scaled,
  name = "Z-score",
  col = colorRamp2(c(-2, 0, 2), c("#0080BB", "white", "#f46d43")),
  row_names_gp = gpar(fontsize = 12),
  row_names_side = "left",
  show_row_dend = TRUE,
  column_names_gp = gpar(fontsize = 12),
  column_names_rot = 45,
  show_column_dend = FALSE,
  top_annotation = col_annotation,
  cluster_rows = TRUE,
  cluster_columns = FALSE,
  rect_gp = gpar(col = "white", lwd = 0.8),
  width = unit(14, "cm"),
  height = unit(12, "cm")
)
```

### 要点说明
- Z-score标准化: `t(scale(t(matrix)))`
- 配色: 蓝(`#0080BB`)-白-红(`#f46d43`) 或 RdBu
- `rect_gp = gpar(col = "white", lwd = 0.8)` 给单元格加白边
- 列注释 `HeatmapAnnotation` 添加细胞类型色条
- `cluster_columns = FALSE` 保持列顺序（按用户定义）

---

## 5. scop火山图风格（DEtestPlot参考）

来源: `单细胞工具算法/scop/R/DEtestPlot.R`

### 关键风格特征

```r
# scop::DEtestPlot 的关键参数：
# - plot_type = "volcano" | "manhattan" | "ring"
# - DE_threshold = "avg_log2FC > 0 & p_val_adj < 0.05"
# - threshold_method = "rectangular" | "hyperbolic"
# - hyperbola_c = 6
# - palette = "RdBu"
# - cols.background = "grey80"
# - cols.highlight = "black"
# - nlabel = 5 (每标注基因数)
# - pt.size = 1
```

### 简化实现模式

```r
# 添加显著性标签
deg_data$significance <- case_when(
  deg_data$avg_log2FC > 0.5 & deg_data$p_val_adj < 0.05 ~ "Up",
  deg_data$avg_log2FC < -0.5 & deg_data$p_val_adj < 0.05 ~ "Down",
  TRUE ~ "NS"
)

# 选择top基因
top_genes <- deg_data %>%
  filter(significance %in% c("Up", "Down")) %>%
  group_by(significance) %>%
  slice_min(order_by = p_val_adj, n = 5) %>%
  ungroup()

# 绘制
ggplot(deg_data, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
  geom_point(aes(color = significance), alpha = 0.6, size = 1) +
  scale_color_manual(values = c("Up" = "#f46d43", "Down" = "#0080BB", "NS" = "#bdbdbd")) +
  geom_text_repel(data = top_genes, aes(label = gene), size = 3, max.overlaps = 10) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", alpha = 0.5) +
  labs(title = "Volcano Plot", x = "Log2 Fold Change", y = "-Log10 Adjusted P-value") +
  theme_bw() +
  theme(panel.grid = element_blank())
```

---

## 配色总结

| 用途 | 配色方案 | 来源 |
|------|----------|------|
| UMAP cell_type | colorRampPalette多色（见UMP脚本） | UMP优化脚本.txt |
| 热图Z-score | RdBu 或 `#0080BB`-白-`#f46d43` | scop / ComplexHeatmap |
| DotPlot表达 | `rev(brewer.pal(7, "RdBu"))` 或 `#2166ac`-白-`#b2182b` | 气泡图分群和配色.txt |
| 火山图Up | `#f46d43` (橙红) | 多组差异分析火山图R.txt |
| 火山图Down | `#0080BB` (蓝) | 多组差异分析火山图R.txt |
| 火山图NS | `#bdbdbd` (灰) | 多组差异分析火山图R.txt |
| 分组色块 | `#8dd3c7`, `#ffffb3`, `#bebada`, `#fb8072` | 多组差异分析火山图R.txt |
