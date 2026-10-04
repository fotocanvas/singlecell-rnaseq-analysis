# 外部工具包说明

> 本文件说明用户指定的外部工具包的用途、安装方式和基本用法。
> 这些包不在标准Seurat工作流中，但用户希望将其整合进skill。

---

## 1. recall — 自动确定单细胞聚类数量

**用途**: 避免过聚类，通过统计检验自动确定最优聚类数量。

**原理**:
1. 生成合成null变量（knockoff-inspired）
2. 对扩充后的数据进行预处理和聚类
3. 用假设检验校准：如果两个cluster间差异不显著，则合并重聚类
4. 迭代直到所有cluster间差异都显著

**安装**:
```r
devtools::install_github("lcrawlab/recall")
# 可选加速: devtools::install_github("immunogenomics/presto")
```

**基本用法**:
```r
library(recall)
# 在 RunPCA + FindNeighbors + RunUMAP 之后
seurat_obj <- FindClustersRecall(seurat_obj)
# 结果在 seurat_obj@meta.data$recall_clusters
# 同时设置为默认idents
```

**注意事项**:
- 需要先完成 NormalizeData -> FindVariableFeatures -> ScaleData -> RunPCA -> FindNeighbors -> RunUMAP
- 是 FindClusters 的直接替代品
- 已发表于 AJHG (2025)

**本地路径**: `单细胞工具算法/自动确定单细胞聚类数量.../recall/`

---

## 2. scDblFinder — 双细胞检测与去除（必须步骤）

**用途**: 检测并去除双细胞（doublets），比 DoubletFinder 更稳定且兼容Seurat v5。

**安装**:
```r
BiocManager::install("scDblFinder")
```

**推荐用法（Seurat v5 + SCE转换）**:
```r
library(scDblFinder)
library(SingleCellExperiment)

# Step 1: JoinLayers (Seurat v5 必须)
seurat_obj <- JoinLayers(seurat_obj)

# Step 2: 转换为 SingleCellExperiment
sce <- as.SingleCellExperiment(seurat_obj)
sce$sample <- seurat_obj$sample

# Step 3: 运行 scDblFinder（按样本模式）
sce <- scDblFinder(sce, samples = "sample", verbose = TRUE,
                   BPPARAM = BiocParallel::SerialParam(progressbar = TRUE))

# Step 4: 将结果回传到 Seurat
seurat_obj$scDblFinder.score <- sce$scDblFinder.score
seurat_obj$scDblFinder.class <- sce$scDblFinder.class

# Step 5: 统计与可视化
n_doublets <- sum(seurat_obj$scDblFinder.class == "doublet", na.rm = TRUE)
cat("Doublets:", n_doublets, "(", round(100 * n_doublets / ncol(seurat_obj), 1), "%)\n")
print(table(seurat_obj$sample, seurat_obj$scDblFinder.class))

# Step 6: 过滤双细胞
seurat_obj <- subset(seurat_obj, scDblFinder.class == "singlet")

# 清理
rm(sce); gc()
```

**注意事项**:
- **必须在QC过滤之后、归一化之前运行**
- 按样本分别检测（`samples = "sample"`）更稳健
- 需要先 JoinLayers() 再转 SCE，否则 Seurat v5 会报错
- 如果样本数很少（<3），可省略 samples 参数
- 双细胞率通常在 2%-10% 之间，如果异常高（>20%），检查数据质量

---

## 3. CHOIR — 层次化自动聚类

**用途**: 通过随机森林排列检验构建并修剪层次聚类树，自动确定统计显著的聚类数量。

**原理**:
1. 构建层次聚类树（buildTree）：从粗到细逐层聚类
2. 修剪树（pruneTree）：用随机森林分类器 + 排列检验测试每对兄弟cluster
3. 如果两个cluster统计上不显著不同，则合并

**安装**:
```r
# 从本地路径安装
devtools::install_local("单细胞工具算法/CHOIR-main/", force = TRUE)

# 依赖: ranger, mrtree, bluster, ggtree
```

**已发表于**: Nature Genetics

**基本用法**:
```r
library(CHOIR)

# 最简用法（CHOIR 自动处理所有步骤）
seurat_obj <- CHOIR(seurat_obj, key = "CHOIR")

# 使用已有 harmony reduction（推荐，避免重复计算）
seurat_obj <- CHOIR(
  seurat_obj,
  key = "CHOIR",
  alpha = 0.05,                    # 排列检验显著性阈值
  n_trees = 50,                    # 随机森林树数量
  n_iterations = 100,              # 排列迭代次数
  min_cluster_depth = 2000,        # 最少细胞数才继续分裂
  reduction = "harmony",           # 使用已有的 harmony 降维
  var_features = VariableFeatures(seurat_obj),  # 使用已有高变基因
  batch_labels = "sample",         # 批次标签
  batch_correction_method = "none", # 已经用Harmony2校正过
  random_seed = 42,
  verbose = TRUE
)

# 提取聚类结果
choir_clusters <- seurat_obj@misc$CHOIR$clusters
seurat_obj$CHOIR_clusters <- choir_clusters
seurat_obj$seurat_clusters <- choir_clusters
Idents(seurat_obj) <- "CHOIR_clusters"

# 可视化
plotCHOIR(seurat_obj, key = "CHOIR", label = TRUE)
```

**关键参数说明**:

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `alpha` | 0.05 | 排列检验显著性阈值，越小越保守 |
| `n_trees` | 50 | 随机森林中的树数量 |
| `n_iterations` | 100 | 排列检验迭代次数 |
| `min_cluster_depth` | 2000 | cluster中最少细胞数才进一步分裂 |
| `reduction` | NULL | 使用预计算的降维（如 "harmony"） |
| `var_features` | NULL | 使用预计算的高变基因 |
| `batch_labels` | NULL | 批次标签列名 |
| `batch_correction_method` | "none" | 批次校正方法（已校正则设"none"） |
| `normalization_method` | "none" | 归一化方法（已归一化则设"none"） |
| `feature_set` | "var" | 使用哪些特征（"var"或"all"） |
| `max_clusters` | "auto" | 最大聚类数量 |
| `n_cores` | NULL | 并行计算核心数 |

**辅助函数**:
- `buildTree()` — 只构建树不修剪
- `pruneTree()` — 只修剪已有树
- `compareClusters()` — 直接比较两个cluster是否显著不同
- `plotCHOIR()` — CHOIR聚类可视化（类似DimPlot）
- `runCHOIRumap()` — 基于CHOIR降维运行UMAP
- `CHOIRpalette(n)` — CHOIR内置调色板

**注意事项**:
- CHOIR 比 recall 慢（需要训练多个随机森林），适合复杂组织
- 对于 >10万细胞，建议设置 `n_cores` 并行
- `min_cluster_depth` 控制粒度：设小则产生更多细粒度cluster
- 如果已运行 Harmony2，务必传入 `reduction = "harmony"` 避免重复计算

---

## 4. scop — 高级可视化套件

**用途**: 提供 publication-quality 的可视化函数，覆盖 UMAP、热图、火山图、细胞比例等全部可视化需求。

**本地路径**: `单细胞工具算法/scop/`

**版本**: 0.8.9（~275个导出函数）

**核心函数**:

### 4.1 CellDimPlot — 细胞降维图（替代 DimPlot）

```r
CellDimPlot(
  srt,                      # Seurat对象
  group.by,                 # 分组列名（如 "cell_type", "seurat_clusters"）
  reduction = NULL,         # 降维方法（NULL=自动检测）
  split.by = NULL,          # 分面列名
  pt.size = NULL,           # 点大小（NULL=自动计算）
  palette = "Chinese",      # 调色板名
  palcolor = NULL,          # 自定义颜色向量（覆盖palette）
  label = FALSE,            # 是否添加标签
  label_repel = FALSE,      # 使用ggrepel放置标签
  add_mark = FALSE,         # 添加cluster边界
  mark_type = "hull",       # 边界类型: hull/ellipse/rect/circle
  add_density = FALSE,      # 添加密度等高线
  cells.highlight = NULL,   # 高亮特定细胞
  stat.by = NULL,           # 在图上嵌入统计饼图/柱图
  stat_plot_type = "pie",   # 嵌入图类型: pie/bar/ring
  hex = FALSE,              # 六边形分箱（大数据集）
  raster = NULL,            # 光栅化渲染
  theme_use = "theme_scop", # ggplot主题
  ...
)
```

### 4.2 GroupHeatmap — 分组表达热图（替代 DoHeatmap）

```r
GroupHeatmap(
  srt,                      # Seurat对象
  features,                 # 基因列表
  group.by = NULL,          # 列分组（如 "cell_type"）
  exp_method = "zscore",    # 表达值转换: zscore/raw/fc/log2fc/log1p
  heatmap_palette = "RdBu", # 热图配色
  cluster_rows = FALSE,     # 行聚类
  cluster_columns = FALSE,  # 列聚类
  flip = FALSE,             # 翻转行列
  add_dot = FALSE,          # 叠加点图
  add_violin = FALSE,       # 叠加小提琴图
  feature_split = NULL,     # 基因分群
  n_split = NULL,           # kmeans分群数
  anno_terms = FALSE,       # 注释GO/KEGG富集
  db = "GO_BP",            # 富集数据库
  species = "Homo_sapiens", # 物种
  height = NULL,            # 图高
  width = NULL,             # 图宽
  ...
)
```

### 4.3 DEtestPlot — 差异表达可视化（火山图/曼哈顿图/环形图）

```r
DEtestPlot(
  srt,                      # Seurat对象
  res = NULL,               # 预计算的DE结果（data.frame或list）
  plot_type = "volcano",    # 图类型: volcano/manhattan/ring
  DE_threshold = "avg_log2FC > 0 & p_val_adj < 0.05",  # 显著性表达式
  threshold_method = "rectangular",  # rectangular 或 hyperbolic
  palette = "RdBu",         # 配色
  cols.background = "grey80",  # 非显著点颜色
  nlabel = 5,               # 每组标注基因数
  features_label = NULL,    # 指定标注基因
  pt.size = 1,              # 点大小
  ...
)
```

### 4.4 CellStatPlot — 细胞统计图（替代比例柱状图）

```r
CellStatPlot(
  srt,                      # Seurat对象
  stat.by,                  # 统计变量（如 "cell_type"）
  group.by = NULL,          # x轴分组（如 "group"）
  plot_type = "bar",        # 图类型: bar/rose/ring/pie/trend/sankey/chord/venn/upset
  stat_type = "percent",    # percent 或 count
  position = "stack",       # stack 或 dodge
  palette = "Chinese",      # 配色
  individual = FALSE,       # 显示单个样本点
  label = FALSE,            # 显示数值标签
  ...
)
```

### 4.5 RunDEtest — 差异表达分析（增强版 FindMarkers）

```r
RunDEtest(
  object,                   # Seurat对象
  group.by = NULL,          # 分组列名
  ident.1 = NULL,           # 组1
  ident.2 = NULL,           # 组2
  markers_type = "all",     # all/paired/conserved/disturbed
  test.use = "wilcox",      # 检验方法: wilcox/bimod/roc/t/poisson/negbinom/LR/MAST/DESeq2/edgeR/limma
  only.pos = TRUE,          # 只返回正差异
  fc.threshold = 1.5,       # 倍数变化阈值
  min.pct = 0.1,            # 最小表达比例
  p.adjust.method = "bonferroni",  # p值校正方法
  ...
)
```

**使用方式**:
- 优先使用scop函数（`CellDimPlot` > `DimPlot`，`GroupHeatmap` > `DoHeatmap`）
- 当scop不可用或过重时，使用 `visualization_utils.R` 中的自定义实现
- scop函数是非破坏性的（不修改Seurat对象）

---

## 5. irGSEA — 单细胞基因集富集分析

**用途**: 在单细胞层面进行基因集富集打分（GSVA、ssGSEA、UCell等）。

**本地路径**: `单细胞工具算法/irGSEA/`

**基本用法**:
```r
# 从本地加载（假设已安装或source本地R文件）
# library(irGSEA)

# 基因集打分
seurat_obj <- irGSEA.score(
  seurat_obj,
  gene.set = c("GO_BP", "KEGG", "Hallmark"),
  method = c("GSVA", "UCell"),
  kcdf = "Gaussian",
  min.sz = 5,
  max.sz = 500
)

# 差异基因集分析
deg_results <- irGSEA.deg(
  seurat_obj,
  group.by = "group",
  method = "UCell"
)

# 可视化
irGSEA.heatmap(seurat_obj, method = "UCell")
irGSEA.bubble(seurat_obj, method = "UCell")
```

**注意事项**:
- 需要先完成细胞注释（有cell_type信息）
- 基因集可从 MSigDB、GO、KEGG 等来源获取
- 打分方法选择: UCell（最快）, GSVA（经典）, ssGSEA（敏感性高）

---

## 6. ICellbioRpy — 多格式数据转换

**用途**: 在不同单细胞数据格式之间转换（Seurat, SingleCellExperiment, h5ad, 1Cellbio）。

**本地路径**: `单细胞工具算法/ICellbioRpy-main/`

**基本用法**:
```r
library(ICellbioRpy)

# 读取1Cellbio zip结果
data <- read1Cellbio("path/to/1cellbio_results.zip")

# 转换为Seurat
seurat_obj <- as.Seurat(data)

# 转换为h5ad（供Python使用）
convert_to_h5ad(data, "output.h5ad")

# Python环境配置
configure_python_env()  # 自动
configure_python_env(python_path = "/path/to/python")  # 手动
```

**注意事项**:
- 需要配置Python环境（reticulate）
- h5ad转换需要anndata和scanpy可用

---

## 7. Harmony2 — 批次校正（替代CRAN harmony）

**用途**: 对PCA降维后的数据进行批次校正，消除样本间批次效应。Harmony2是harmony的升级版（branch "harmony2"，v2.0.1），速度显著提升。

**安装**:
```r
# 从本地路径安装（推荐，更快）
devtools::install_local("单细胞工具算法/harmony-harmony2/", force = TRUE)

# 或从GitHub安装
devtools::install_github("immunogenomics/harmony", build_vignettes = TRUE, ref = "harmony2")
```

**基本用法**:
```r
library(harmony)

# 在Seurat工作流中：PCA之后
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "sample")

# 后续使用harmony降维结果
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony")
seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony")
```

**注意事项**:
- Harmony2的API与旧版harmony完全兼容（`RunHarmony`函数名不变）
- 多个协变量校正：`RunHarmony(seurat_obj, group.by.vars = c("sample", "batch"))`
- 本地路径: `单细胞工具算法/harmony-harmony2/`
- 对于>10万细胞的大数据集，建议安装OpenBLAS以获得进一步加速
- 多线程支持：`RunHarmony(seurat_obj, group.by.vars = "sample", ncores = 4)`

**性能对比**:
| 场景 | CRAN harmony | Harmony2 |
|------|-------------|----------|
| 5万细胞 | ~60秒 | ~30秒 |
| 10万细胞 | ~150秒 | ~60秒 |
| 50万细胞 | ~15分钟 | ~5分钟 |

---

## 8. SC3s — 共识聚类加速版（Python）

**用途**: SC3（Single Cell Consensus Clustering）的 Python 加速重实现（Quah & Hemberg, BMC Bioinformatics 2022），
共识聚类可高效扩展至百万细胞。作为聚类方法选项之一（与传统分辨率 / recall / CHOIR 并列，STEP 6）。

**本地源码**: `单细胞工具算法/sc3s-master.zip`（本机已安装: sc3s 0.1.1）

**安装**:
```sh
pip install --no-deps "单细胞工具算法/sc3s-master.zip"
# 依赖: scanpy, anndata, scikit-learn, joblib, h5py, seaborn
# 注意: numba 要求 numpy<=2.3（本机 miniconda base 已固定 numpy 2.3.4）
```

**基本用法**（需先有 PCA；consensus 只依赖 adata.obsm["X_pca"]，不需要表达矩阵）:
```python
import scanpy as sc, sc3s
sc3s.tl.consensus(adata, n_clusters=[10, 15, 20, 30], d_range=[30], n_runs=5, random_state=42)
# 结果在 adata.obs['sc3s_10'] / adata.obs['sc3s_15'] ...
```

**与 Seurat 工作流的衔接（R -> Python -> R）**:
1. R 侧导出 PCA embedding: `Embeddings(obj, reduction = "pca"|"harmony")` 存为 CSV
   （83,657 细胞 × 50 PC 约 74 MB，秒级完成；无需导出表达矩阵）
2. Python 侧: 构建 AnnData（`adata.obsm["X_pca"] = emb`, `obs_names = barcodes`）→
   `sc3s.tl.consensus` → `adata.obs` 标签导出 CSV
3. R 侧读回: **必须用 `AddMetaData(obj, factor(...), col.name = ...)`，
   不要用 `obj[[cn]] <- factor(...)`**（SeuratObject 5.1 会把向量错误包装成 data.frame）
4. 一个 n_clusters 值运行 5 次 MiniBatchKMeans + NMF 共识，8 万细胞全部 4 个 k 值约 1 分钟
5. 多 k 扫描后用 clustree(meta.data, prefix = "sc3s_") 比较层级关系

**注意事项**:
- `d_range` 默认 25 个 PC，可指定（如 30，与 UMAP dims 一致）
- `n_facility` 默认为 max(n_clusters) × 3（微簇数量），一般无需调整
- labels 为整数编码，读回 Seurat 后转 factor
- DimPlot 的 `label = TRUE` 路径在 ggplot2 4.x 下可能报
  "Insufficient values in manual scale"，改用质心坐标 + ggrepel 手动标签更稳

---

## 9. COSG (COSGR) — 超快 marker 基因识别（R）

**用途**: 基于余弦相似度的 marker 基因识别（Dai et al., Brief Bioinform 2022），
比 FindAllMarkers 快几个数量级（百万细胞 < 2 分钟），marker 特异性更好。
支持 scRNA-seq、scATAC-seq、空间转录组。Seurat v3/v4/v5 全兼容。

**本地源码**: `单细胞工具算法/COSGR-main.zip`（本机已从本地安装: COSG 1.0.0，依赖 proxyC）

**安装**:
```r
# 注意: 路径含中文时 R CMD INSTALL 会报 invalid package，先复制到 ASCII 路径
R CMD INSTALL "D:/work/Singlecell/COSGR-main"
```

**基本用法（Seurat v5 用 layer 参数）**:
```r
library(COSG)
marker_cosg <- cosg(
  seurat_obj, groups = "all", assay = "RNA", layer = "data",
  mu = 1, n_genes_user = 100)
# marker_cosg$names   — 每个cluster按score排序的marker基因（data.frame, 每列一个cluster）
# marker_cosg$scores  — 对应的cosine相似度分数
# mu=10~100 可获得更特异的marker; remove_lowly_expressed=TRUE, expressed_pct=0.1 可过滤低表达基因
```

**注意事项**:
- COSG 内部自动检测 Assay 类型（v3 Assay / v5 Assay5）并选择正确的取数方式
- 若对象是 v3 风格 Assay（Layers 返回 counts/data/scale.data 单层），
  **不要先 JoinLayers**（该函数只适用于 Assay5，对 v3 Assay 会报 UseMethod 错误）
- 先 `Idents(obj) <- 聚类列` 再运行
- **适用场景**: 大数据集（>5万细胞）STEP 7 marker 识别首选；FindAllMarkers 仅在小数据集或
  需要 p 值/百分比统计时使用
- 实测: 83,657 细胞 × 15 簇约 15 秒

---

## 使用优先级

在pipeline中的使用顺序：

1. **ICellbioRpy** — STEP 1（如果数据格式非标准）
2. **scDblFinder** — STEP 3（双细胞检测，必须步骤）
3. **聚类方法（STEP 6，由用户选择）**: 传统分辨率 / recall / CHOIR / **SC3s**（大数据集共识聚类）
4. **Marker 识别（STEP 7）**: **COSG**（大数据集首选）/ FindAllMarkers（需要统计检验时）
5. **scop** — STEP 6-10（可视化，贯穿后半流程）
6. **irGSEA** — STEP 11（基因集分析）
7. **ggunchull / ggnewscale** — STEP 6, 9（UMAP和火山图美化）
