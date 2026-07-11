# 已安装R包版本信息

> **检查时间**: 2025-08-16  
> **R版本**: 4.4.1 (2024-06-14 ucrt)

在编写任何R代码之前，检查此列表以确保代码与已安装的包版本兼容。
不要重复安装已存在的包（除非用户明确要求升级）。

## 核心单细胞分析包

| 包名 | 版本 | 状态 | 说明 |
|------|------|------|------|
| Seurat | 5.3.0 | installed | 核心单细胞分析框架。使用v5语法（JoinLayers, layer参数） |
| SeuratObject | - | installed | Seurat对象系统 |
| SingleCellExperiment | 1.26.0 | installed | Bioconductor数据标准 |
| scater | 1.34.0 | installed | 单细胞质控与可视化 |
| scran | 1.34.0 | installed | 单细胞标准化和差异分析 |
| BiocManager | 1.30.26 | installed | Bioconductor包管理 |

## 数据处理和可视化

| 包名 | 版本 | 状态 | 说明 |
|------|------|------|------|
| dplyr | 1.1.4 | installed | 数据操作 |
| ggplot2 | 3.5.2 | installed | 绘图 |
| tidyverse | - | installed | 数据科学套件 |
| patchwork | 1.3.1 | installed | 多图拼接 |
| cowplot | 1.2.0 | installed | ggplot2增强 |
| ggrepel | - | installed | 标签防重叠 |
| RColorBrewer | 1.1-3 | installed | 配色方案 |
| viridis | 0.6.5 | installed | 色盲友好配色 |
| pheatmap | 1.0.13 | installed | 热图绘制 |
| ComplexHeatmap | - | installed | 复杂热图（需加载circlize） |
| clustree | 0.5.1 | installed | 聚类树可视化 |

## 矩阵和计算

| 包名 | 版本 | 状态 | 说明 |
|------|------|------|------|
| Matrix | 1.7-0 | installed | 稀疏矩阵处理 |
| SummarizedExperiment | 1.34.0 | installed | 生物数据容器 |
| GenomicRanges | 1.56.2 | installed | 基因组范围操作 |

## 高级分析

| 包名 | 版本 | 状态 | 说明 |
|------|------|------|------|
| harmony (CRAN) | 1.2.3 | installed | 旧版批次校正（建议升级到harmony2） |
| harmony2 | 2.0.1 | local | 本地安装: `单细胞工具算法/harmony-harmony2/`。速度比CRAN版快2-3倍，API兼容 |
| hdWGCNA | 0.4.06 | installed | 加权基因共表达网络分析 |
| enrichR | 3.4 | installed | 富集分析 |
| clusterProfiler | 4.12.6 | installed | 基因集富集分析 |

## 未安装/需安装包

| 包名 | 状态 | 安装方式 | 说明 |
|------|------|----------|------|
| celldex | not installed | Bioconductor | 细胞类型参考数据集 |
| SingleR | not installed | Bioconductor | 自动细胞注释 |
| infercnv | not installed | Bioconductor | 拷贝数变异推断 |
| copykat | not installed | GitHub | 拷贝数分析 |
| CaSpER | not installed | GitHub | CNV分析 |
| ROGUE | not installed | GitHub | 聚类纯度评估 |

## 用户指定的外部工具包

以下包不在package_versions_report.txt中，但用户明确希望纳入skill：

| 包名 | 安装来源 | 说明 |
|------|----------|------|
| scDblFinder | Bioconductor | 双细胞检测 |
| recall | GitHub (lcrawlab/recall) | 自动聚类数量确定 |
| irGSEA | 本地: `单细胞工具算法/irGSEA/` | 基因集富集打分 |
| scop | 本地: `单细胞工具算法/scop/` | 高级可视化参考 |
| ICellbioRpy | 本地: `单细胞工具算法/ICellbioRpy-main/` | 多格式数据转换 |
| ggunchull | CRAN/Bioconductor | UMAP轮廓线 |
| ggnewscale | CRAN | ggplot2多尺度填充 |

