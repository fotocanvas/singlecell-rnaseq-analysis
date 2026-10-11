# 单细胞分析流程总结 & 踩坑记录

项目：GSE279452（Nat Imm 2025 脓毒症 PBMC 多组学图谱）
日期：2026-10-06 ~ 10-11
最终管线：**Python 计算 + R 出图**

---

## 一、最终流程（6 步，全部可复现）

### Step 1: 逐样本 QC + Scrublet 去双细胞（Python）
- 读原始 10x mtx.gz（scipy.io.mmread）
- QC 过滤：nGene 200-6000 / nCount 500-30000 / pctMT < 20%
- Scrublet 逐样本：expected_doublet_rate=0.06, sim_ratio=2.0
- 输出：每样本 h5ad 缓存（`py_h5ad/`）
- **包**：scanpy, scrublet

### Step 2: 合并 + 归一化 + HVG + PCA + Harmony + UMAP（Python）
- `ad.concat(join="inner")` 一次性合并 88 样本
- NormalizeData(1e4) → log1p → HVG 2000（seurat flavor, batch_key=sample）→ Scale → PCA 50
- harmonypy（sample 批次校正，max_iter=20）
- neighbors(n=30) → UMAP → Leiden
- 输出：`sepsis_pbmc_annotated.h5ad`（618,747 细胞）
- **包**：scanpy, harmonypy

### Step 3: 细胞注释（k=30 SC3s + kNN 转移）
- SC3s 共识聚类（X_harmony 上 k=30，5 runs）
- 已注释细胞（~82%）直接保留标签
- 新细胞/HC：kNN（sklearn KNeighborsClassifier, k=30, distance-weighted）在 harmony 空间转移
- k=30 → 17 类 → 合并 → 12 类
- **包**：sc3s, sklearn

### Step 4: SCimilarity 自动注释（Python，可选交叉验证）
- SCimilarity 0.5.5（GitHub 安装），CPU 推理 3.8 min / 51 万细胞
- 输出精细标签 + 主类映射 + 与 marker 注释的 Sankey 对应
- **包**：scimilarity（注意模型路径不能含中文/特殊字符）

### Step 5: 伪批量 DE（Python）
- 手写稀疏聚合（基因×样本|类型 矩阵求和）
- PyDESeq2 逐类型 × 逐对比（17 类 × 3 对比 = 51 组）
- **包**：pydeseq2

### Step 6: 可视化（R ComplexHeatmap）
- Python 导出 z-score 矩阵 + 行信息 CSV
- R ComplexHeatmap 渲染：NPG 谱系锁定配色 + 对角线模式 + 行分块
- **包**：ComplexHeatmap, circlize

---

## 二、踩坑记录（按类别，附解法）

### A. 内存/性能类

| # | 坑 | 现象 | 解法 |
|---|---|---|---|
| 1 | **Seurat v5 merge 深拷贝** | 88 对象 merge 时 OOM（56万细胞×25k基因） | 改用**稀疏矩阵 cbind**（`do.call(cbind, mat_list)`），峰值从 >94GB 降到 ~30GB |
| 2 | **R 页面文件仅 4GB** | commit limit 98GB，35GB Seurat 对象一加载就撞墙 | Windows 系统属性→高级→性能→虚拟内存→设为 32GB+（或换 Python） |
| 3 | **Seurat JoinLayers 复制** | `JoinLayers()` 对 56 万细胞再复制一份 data 层 | 只在 layers 已拆分时才调用；加载前检查 `Layers()` |
| 4 | **ScaleData 全基因回归** | 默认对全部基因回归 → 50GB+ | 只对 `VariableFeatures(obj)` 回归 |
| 5 | **RDS gzip 保存 OOM** | `saveRDS(compress="gzip")` 大对象解压复制 | 大对象用 `compress=FALSE` 或换 Python h5ad |
| 6 | **Python 完全避免这些问题** | scanpy 就地操作、AnnData 无隐藏拷贝、h5ad/zarr 分块 | **结论：>50 万细胞的流程用 Python 跑计算，R 只做出图** |

### B. R 语言 API 类

| # | 坑 | 现象 | 解法 |
|---|---|---|---|
| 7 | `SaveRDS` 大小写 | R 函数是小写 `saveRDS`，写错静默失败 | 全局 sed 替换 `SaveRDS → saveRDS`（**出现 3 次**） |
| 8 | **factor 保留名字属性** | `factor(named_vector)` 后 Seurat 报 "No cell overlap" | 一律 `factor(unname(x))`（**出现 4 次**） |
| 9 | VlnPlot 无 `cells` 参数 | Seurat v5 移除了 cells 参数 | 先 `subset(cells=)` 抽样再画 |
| 10 | Assay5 槽名变化 | `obj@scale.data` 不存在了 | 用 `SeuratObject::Layers()` 检查 |
| 11 | `obj[[col]][cells]` | Seurat v5 元数据取子集语法变了 | 改 `obj@meta.data[cells, col]` |
| 12 | R 矩阵列主序循环除法 | `pos / cn_t` 按列循环——除错行 | 改 `sweep(pos, 2, cn_t, "/")` |
| 13 | `model.matrix(~0+ct)` 前缀 | 列名自动加 `ct` 前缀 → 后续匹配失败 | 手动 `colnames(mm) <- levels(ct)` |
| 14 | edgeR 参考水平 | `icu_control` 为参考时无 dummy 列 | contrast 向量只设 coef1=1，不设 coef2 |
| 15 | `mapply` 默认 SIMPLIFY=TRUE | 单元素列表退化成向量 | 加 `SIMPLIFY=FALSE`（**出现 2 次**） |
| 16 | rowsum 转置方向 | 按行 vs 按列分组搞反（**出现 3 次**） | 画图前验证：`max(pct) <= 100` |

### C. 数据/逻辑类

| # | 坑 | 现象 | 解法 |
|---|---|---|---|
| 17 | **CD8B 在髓系"表达"** | 单核/DC/LDG 10% CD8B+ | 调查=97% 共表达 CD3D/E → T:髓系同型 doublet + ambient RNA |
| 18 | scDblFinder 漏检同型 doublet | 逐样本无 cluster 信息 → 漏检 T:髓系 | 加 `clusters=` 已知类型先验（但注意逐样本重编号 1..k） |
| 19 | clusters 参数越界 | `q[1, clusters]` subscript OOB | 全局编码改逐样本重编号 `as.integer(factor(paste(smp,ct)))` |
| 20 | **k=30 COSG 候选池 ENSG 污染** | Monocytes 的 top marker 是 ENSG00000259001 | 候选池过滤 `!grepl("^ENSG")` |
| 21 | k=15 时 CD4/CD8 初始 T 混簇 | CD4_Tn 簇内 22% CD8A+only | k=30 后自然分离（c3/c15=CD4_Tn，c18=CD8_Tn） |
| 22 | meta CSV 空字符串类型 | 新检测判 singlet 但旧注释缺失 → cell_type="" | 过滤 `cell_type != ""` |
| 23 |fwrite 丢行名 | `fwrite(data.table(avg_log))` 行名变数据列 | 显式 `data.table(gene=rownames(x), x)` |

### D. 工具安装类

| # | 坑 | 现象 | 解法 |
|---|---|---|---|
| 24 | **SCimilarity 模型路径含中文** | hnswlib `RuntimeError: Cannot open file` | 模型复制到纯 ASCII 路径 |
| 25 | scAR PyPI 被同名包占用 | `pip install scar` 装的是云部署 CLI 工具 | GitHub zip 下载安装（但 12 小时计算时间过长，放弃） |
| 26 | harmonypy 新版需 CMake | 构建失败 | `pip install harmonypy==0.0.9`（纯 Python 旧版） |
| 27 | celda 安装段错误 | R 编译依赖链断裂 | 放弃，换 Python Scrublet |
| 28 | **R install.packages 段错误** | 连续使用后 R 崩溃（内存碎片） | 重启电脑 / 换 Python |
| 29 | NCBI 整文件下载限速 | 6KB/s + 频繁断流 | **16MB 分块 + Range 并行下载**（`chunked_dl.py`） |
| 30 | Python 路径含 BEL 字符 | `\\a` 转义被解释为 `\x07` | 二进制 `replace(b'\\x07', b'/')` |

### E. 绘图类

| # | 坑 | 现象 | 解法 |
|---|---|---|---|
| 31 | matplotlib 不认 `grey80` | R 颜色名 vs matplotlib | 改 `#CCCCCC` |
| 32 | R factor levels 与矩阵列顺序不一致 | ComplexHeatmap 列标签 NA | `cts <- colnames(z_m)`（不用 unique 重排） |
| 33 | row_split 长度 ≠ nrow | 0-marker 类型未 droplevels | `split_A <- droplevels(split_A)` |
| 34 | **Python 绘图不可控** | ComplexHeatmap 效果远超 matplotlib | **计算用 Python，出图用 R**（用户最终结论） |

---

## 三、与文献常用套路的差异

| 维度 | 文献常见做法 | 我们的升级 |
|---|---|---|
| 数据 | 小队列（7-37 例）或"老三样"芯片 | **619k 细胞 + 88 样本 Nat Imm 图谱** |
| 双细胞 | scDblFinder 无 cluster 信息 | **scDblFinder + cluster 先验**（多揪 5 万 doublet） |
| 注释 | 单一方法（marker 或 SingleR） | **marker + SCimilarity + kNN 转移**三法交叉 |
| 聚类 | 固定 resolution | **SC3s 共识**（k=10/15/20/30 对比选优） |
| DE | Seurat FindAllMarkers（细胞池化） | **PyDESeq2 伪批量**（样本为统计单元，统计更严谨） |
| Marker 筛选 | 无特异性过滤（marker 共享导致混乱） | **三级门槛**（pct_own + pct_diff + delta-z） |
| 计算引擎 | 全 R | **Python 计算 + R ComplexHeatmap 出图** |

---

## 四、推荐的新项目 checklist

1. **数据下载**：直接用分块并行下载（NCBI 限速问题）
2. **细胞数 > 30 万**：直接用 Python/Scanpy（不用 Seurat）
3. **双细胞**：Scrublet 逐样本（比 scDblFinder samples= 模式稳定）或 scDblFinder+cluster 先验
4. **注释**：marker-based COSG top10 → SCimilarity 交叉验证 → Sankey 对应图
5. **DE**：伪批量 + PyDESeq2（细胞级 Wilcoxon 作为对照）
6. **绘图**：Python 导出 CSV → R ComplexHeatmap 渲染
7. **磁盘**：确保页面文件 ≥ 32GB（Windows）；R 会话连续使用不超过 2 小时
8. **Python 包清单**：scanpy, scrublet, harmonypy(0.0.9), pydeseq2, decoupler, leidenalg, cosg, scimilarity, sc3s, umap-learn, sklearn, igraph
