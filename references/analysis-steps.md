# 单细胞RNA测序分析详细步骤

> 这是 `SKILL.md` 中核心工作流的详细展开版本。在编写具体R代码时参考此文档。

---

## 一、前置基础设施

### 1.1 包加载策略

在写代码前，先读取用户环境已安装的包版本（`references/r-package-versions.md`）。
只安装缺失的包，不要重复安装已有包（除非用户要求升级）。

核心包列表：
- Seurat 5.3.0, SeuratObject, dplyr 1.1.4, ggplot2 3.5.2
- SingleCellExperiment 1.26.0, scater 1.34.0, scran 1.34.0
- scDblFinder（双细胞检测，必须）
- clustree 0.5.1, pheatmap 1.0.13, ComplexHeatmap, patchwork 1.3.1
- ggrepel, RColorBrewer 1.1-3, viridis 0.6.5, cowplot 1.2.0
- Matrix 1.7-0, harmony 1.2.3
- hdWGCNA 0.4.06, enrichR 3.4, clusterProfiler 4.12.6
- tidyverse, readr, stringr, openxlsx

外部工具包（按需加载）：
- recall（GitHub: lcrawlab/recall）— 自动聚类
- CHOIR（本地路径: `单细胞工具算法/CHOIR-main/`）— 层次化自动聚类
- irGSEA（本地路径: `单细胞工具算法/irGSEA/`）— 基因集富集
- scop（本地路径: `单细胞工具算法/scop/`）— 高级可视化
- ICellbioRpy（本地路径: `单细胞工具算法/ICellbioRpy-main/`）— 数据格式转换
- ggunchull, ggnewscale

### 1.2 目录结构

```
results/
|-- QC/
|-- doublets/
|-- clustering/
|-- visualization/
|-- differential_expression/
|-- cell_annotation/
|-- cell_proportion/
|-- gene_set_analysis/
|-- checkpoints/
```

### 1.3 检查点系统

检查点函数位于 `scripts/checkpoint_manager.R`。核心逻辑：
- `save_checkpoint(step_name, seurat_obj, extra_data=NULL)` - 保存RData
- `load_checkpoint(step_name)` - 加载到.GlobalEnv
- `find_latest_checkpoint()` - 返回最新的检查点名称
- `cleanup_old_checkpoints(current_step)` - 删除当前步骤前2步之前的旧检查点

检查点序列：
`01_data_loading` -> `02_qc_filtering` -> `03_doublet_removal` -> `04_normalization` -> `05_scaling_pca` -> `06_clustering` -> `07_markers` -> `08_annotation` -> `09_de_analysis` -> `10_cell_proportion` -> `11_gene_set_analysis`

---

## 二、主分析流程（12步）

### STEP 0: 物种检测

**目的**: 确定线粒体基因命名模式，对后续QC中的 `percent.mt` 计算至关重要。

**检测逻辑**:
```r
detect_species <- function(gene_names) {
  n_mt_lower <- sum(grepl("^mt-", gene_names))
  n_mt_upper <- sum(grepl("^MT-", gene_names))
  n_mt_title <- sum(grepl("^Mt-", gene_names))

  if (n_mt_lower > 5) {
    return(list(species = "mouse", mt_pattern = "^mt-", rb_pattern = "^Rp[sl]"))
  } else if (n_mt_upper > 5) {
    return(list(species = "human", mt_pattern = "^MT-", rb_pattern = "^RP[SL]"))
  } else if (n_mt_title > 5) {
    return(list(species = "rat", mt_pattern = "^Mt-", rb_pattern = "^Rp[sl]"))
  } else {
    return(list(species = "unknown", mt_pattern = "^MT-", rb_pattern = "^RP[SL]"))
  }
}
```

**优先级**: 用户指定 > 自动检测。如果用户提供了物种信息，直接使用。

**物种与线粒体模式对照表**:

| 物种 | 线粒体前缀 | 核糖体前缀 | 示例基因 |
|------|-----------|-----------|----------|
| Human | `^MT-` | `^RP[SL]` | MT-ND1, MT-CO1 |
| Mouse | `^mt-` | `^Rp[sl]` | mt-Nd1, mt-Co1 |
| Rat | `^Mt-` | `^Rp[sl]` | Mt-Nd1, Mt-Co1 |

**输出**: `SPECIES`, `MT_PATTERN`, `RB_PATTERN` 变量

---

### STEP 1: 数据加载

**输入**: 数据目录路径

**格式识别逻辑**:
1. 如果目录下有 `barcodes.tsv.gz` + `features.tsv.gz` + `matrix.mtx.gz` -> 10X格式 -> `Read10X()`
2. 如果数据目录直接包含 `_matrix.mtx.gz` 文件（扁平结构）-> `ReadMtx()` 逐样本加载
3. 如果文件扩展名是 `.rds` 且读取后为Seurat对象 -> 直接加载
4. 如果文件扩展名是 `.rds` 且读取后为SingleCellExperiment -> `as.Seurat()` 转换
5. 如果文件扩展名是 `.h5ad` -> 使用 `ICellbioRpy` 或 `SeuratDisk::Convert()`
6. 如果文件扩展名是 `.zip` 且含1Cellbio结果 -> `ICellbioRpy::read1Cellbio()`

**分组信息整合**:
- 支持 `group.xlsx`（openxlsx::read.xlsx）或 `group.csv`（read.csv）
- 格式: sample_name | group
- 合并所有样本后调用 `clean_group_labels()` 简化标签

**输出**: 合并后的Seurat对象
**检查点**: `checkpoint_01_data_loading.RData`

---

### STEP 2: 质控与细胞过滤

**计算QC指标**（使用物种特异性模式）:
```r
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = MT_PATTERN)
seurat_obj[["percent.rb"]] <- PercentageFeatureSet(seurat_obj, pattern = RB_PATTERN)
```

**QC可视化**:
- 过滤前小提琴图: `VlnPlot(features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"))`
- 散点图: `FeatureScatter(feature1 = "nCount_RNA", feature2 = "percent.mt")`
- 过滤后再次绘制确认效果

**细胞过滤**（参数可配置）:
```r
seurat_obj <- subset(seurat_obj, subset =
  nFeature_RNA > 200 & nFeature_RNA < 6000 &
  nCount_RNA > 500 & nCount_RNA < 30000 &
  percent.mt < 20
)
```

**输出**: 过滤后的Seurat对象 + QC图表
**检查点**: `checkpoint_02_qc_filtering.RData`

---

### STEP 3: 双细胞检测与去除（scDblFinder）

**必须步骤** — 不可跳过。

**完整流程**:
```r
# Seurat v5: 先JoinLayers
seurat_obj <- JoinLayers(seurat_obj)

# 转SCE
sce <- as.SingleCellExperiment(seurat_obj)
sce$sample <- seurat_obj$sample

# 运行scDblFinder
sce <- scDblFinder(sce, samples = "sample", verbose = TRUE,
                   BPPARAM = BiocParallel::SerialParam(progressbar = TRUE))

# 回传结果
seurat_obj$scDblFinder.score <- sce$scDblFinder.score
seurat_obj$scDblFinder.class <- sce$scDblFinder.class

# 统计
n_doublets <- sum(seurat_obj$scDblFinder.class == "doublet", na.rm = TRUE)
print(table(seurat_obj$sample, seurat_obj$scDblFinder.class))

# 过滤
seurat_obj <- subset(seurat_obj, scDblFinder.class == "singlet")
rm(sce); gc()
```

**可视化**: 双细胞得分小提琴图，保存到 `results/doublets/`

**输出**: 去除双细胞后的Seurat对象
**检查点**: `checkpoint_03_doublet_removal.RData`

---

### STEP 4: 数据归一化与特征选择

```r
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
```

**可视化**: `VariableFeaturePlot()` + `LabelPoints()` 标注top10

**输出**: 归一化后的Seurat对象
**检查点**: `checkpoint_04_normalization.RData`

---

### STEP 5: 数据缩放与PCA

```r
variable_features <- VariableFeatures(seurat_obj)
seurat_obj <- ScaleData(seurat_obj, features = variable_features)
seurat_obj <- RunPCA(seurat_obj, features = variable_features, npcs = 50)
```

**可视化**:
- PCA散点图: `DimPlot(reduction = "pca", group.by = "sample")`
- 肘部图: `ElbowPlot(ndims = 50)`

**输出**: 含PCA结果的Seurat对象
**检查点**: `checkpoint_05_scaling_pca.RData`

---

### STEP 5b: Harmony2 批次校正

```r
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "sample", reduction.save = "harmony")
```

后续UMAP和聚类使用 `reduction = "harmony"`。

---

### STEP 6: 降维与聚类

**UMAP降维**:
```r
seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, reduction = reduction_for_downstream)
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30, reduction = reduction_for_downstream)
```

**聚类方法选择**（三选一）:

#### 方法1: 传统分辨率聚类
```r
CLUSTER_RESOLUTIONS <- c(0.5, 0.8, 1.0)  # 用户自定义
for (res in CLUSTER_RESOLUTIONS) {
  seurat_obj <- FindClusters(seurat_obj, resolution = res)
}
Idents(seurat_obj) <- paste0("cluster_res", CLUSTER_RESOLUTIONS[1])
# 可选: clustree 展示层次关系
```

#### 方法2: recall 自动聚类
```r
library(recall)
seurat_obj <- FindClustersRecall(seurat_obj)
seurat_obj$seurat_clusters <- seurat_obj@meta.data$recall_clusters
Idents(seurat_obj) <- "recall_clusters"
```

#### 方法3: CHOIR 层次化自动聚类
```r
library(CHOIR)
seurat_obj <- CHOIR(seurat_obj, key = "CHOIR",
                    alpha = 0.05,
                    reduction = "harmony",
                    var_features = VariableFeatures(seurat_obj),
                    batch_labels = "sample",
                    batch_correction_method = "none")
choir_clusters <- seurat_obj@misc$CHOIR$clusters
seurat_obj$seurat_clusters <- choir_clusters
Idents(seurat_obj) <- "CHOIR_clusters"
```

**UMAP可视化**:
- 优先使用scop `CellDimPlot()`:
  ```r
  CellDimPlot(seurat_obj, group.by = "seurat_clusters",
              add_mark = TRUE, mark_type = "hull", label = TRUE)
  ```
- 备选: ggunchull + ggrepel 增强UMAP（见 `visualization_utils.R`）
- 基础: Seurat `DimPlot()`

**输出**: 含聚类结果的Seurat对象
**检查点**: `checkpoint_06_clustering.RData`

---

### STEP 7: 标记基因识别

```r
seurat_obj <- JoinLayers(seurat_obj)  # Seurat v5兼容
cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

top10 <- cluster_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10, with_ties = FALSE)

write.csv(top10, "results/cell_annotation/cluster_markers_top10.csv", row.names = FALSE)
```

**可视化**:
- 优先使用scop `GroupHeatmap()`:
  ```r
  GroupHeatmap(seurat_obj, features = top5_genes,
               group.by = "seurat_clusters", exp_method = "zscore")
  ```
- 备选: ComplexHeatmap Z-score热图 + DotPlot（见 `visualization_utils.R`）

**输出**: `cluster_markers_top10.csv` + 图表
**检查点**: `checkpoint_07_markers.RData`

**人工审核节点**:
- 导出CSV后 **STOP**
- 等待用户提供注释表（cluster_id | cell_type）
- 收到注释前不执行任何后续步骤

---

### STEP 8: 细胞类型注释

```r
annotation_map <- setNames(annotation_df$cell_type, annotation_df$cluster_id)
seurat_obj$cell_type <- annotation_map[as.character(seurat_obj$seurat_clusters)]
seurat_obj$cell_type[is.na(seurat_obj$cell_type)] <- "Unknown"
seurat_obj$cell_type <- factor(seurat_obj$cell_type)
seurat_obj$cell_type <- droplevels(seurat_obj$cell_type)
```

**可视化**:
- scop `CellDimPlot(srt, group.by = "cell_type", add_mark = TRUE, label = TRUE)`
- 按分组分面: `split.by = "group"`

**输出**: 含cell_type注释的Seurat对象
**检查点**: `checkpoint_08_annotation.RData`

---

### STEP 9: 组间差异分析

```r
for(ct in cell_types) {
  subset_obj <- subset(seurat_obj, subset = cell_type == ct)
  Idents(subset_obj) <- "group"
  deg <- FindMarkers(subset_obj, ident.1 = groups[2], ident.2 = groups[1],
                     min.pct = 0.1, logfc.threshold = 0.25)
  ...
}
```

**可视化**:
- 优先使用scop `DEtestPlot(res = deg_data, plot_type = "volcano")`
- 备选: 自定义火山图 + 多组综合火山图（见 `visualization_utils.R`）

**输出**: `deg_by_celltype.csv` + 火山图PDF
**检查点**: `checkpoint_09_de_analysis.RData`

---

### STEP 10: 细胞比例分析

```r
cell_props_sample <- seurat_obj@meta.data %>%
  group_by(sample, cell_type) %>% summarise(count = n(), .groups = "drop") %>%
  group_by(sample) %>% mutate(proportion = count / sum(count))
```

**可视化**:
- 优先使用scop `CellStatPlot(stat.by = "cell_type", group.by = "group", plot_type = "bar")`
- 支持12种图类型: bar/rose/ring/pie/trend/sankey/chord/venn/upset等
- 备选: 自定义 ggplot2 柱状图（见 `visualization_utils.R`）

**输出**: `cell_proportions.pdf`
**检查点**: `checkpoint_10_cell_proportion.RData`

---

### STEP 11: 基因集富集分析 (irGSEA)

```r
library(irGSEA)
seurat_obj <- irGSEA.score(seurat_obj,
  gene.set = c("GO_BP", "KEGG", "Hallmark"),
  method = c("GSVA", "UCell"),
  ...)
```

**输出**: 基因集分析结果 + 图表
**检查点**: `checkpoint_11_gene_set_analysis.RData`

---

### STEP 12: 最终结果保存

```r
saveRDS(seurat_obj, "results/final_singlecell_analysis.rds")

summary_data <- data.frame(
  Metric = c("Total Cells", "Total Genes", "Number of Clusters",
             "Clustering Method", "Species",
             "Number of Cell Types", "Variable Features", "Doublets Removed"),
  Value = c(...)
)
write.csv(summary_data, "results/analysis_summary.csv", row.names = FALSE)

rm(list = ls(pattern = "^(cluster_markers|deg_results|all_deg)$"))
gc()
```

**输出**: `final_singlecell_analysis.rds` + `analysis_summary.csv`
