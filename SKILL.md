---
name: singlecell-rnaseq-analysis
description: >
  Single-cell RNA sequencing (scRNA-seq) analysis pipeline for data loading,
  quality control, clustering, cell type annotation, differential expression
  analysis, and visualization using R/Seurat.
  Use when the user asks about: (1) analyzing single-cell RNA-seq data,
  (2) running Seurat pipelines, (3) cell clustering or cell type annotation,
  (4) scRNA-seq differential expression analysis, (5) generating UMAP/t-SNE,
  heatmap, dot plot, or volcano plot visualizations for single-cell data,
  (6) converting between single-cell data formats (10X, h5ad, SingleCellExperiment),
  (7) removing doublets from scRNA-seq data, (8) gene set enrichment analysis
  on single-cell data. The pipeline supports multiple input formats, automated
  checkpointing, human-in-the-loop cell annotation, species-aware QC, and
  multiple clustering strategies (manual, recall, CHOIR, SC3s).
---

# Single-cell RNA-seq Analysis Pipeline

## Overview

This skill provides a complete R/Seurat-based single-cell RNA-seq analysis
pipeline. It reads data in multiple formats, performs species-aware QC,
mandatory doublet removal with scDblFinder, normalization, dimensionality
reduction, flexible clustering (manual/recall/CHOIR/SC3s), fast marker gene
identification (COSG or FindAllMarkers),
human-in-the-loop cell annotation, differential expression
analysis, cell proportion analysis, gene set enrichment analysis, and produces
publication-quality visualizations using scop and custom ggplot2 functions.

**R environment constraint**: Code must be compatible with the user's installed
package versions. Before writing code, check `references/r-package-versions.md`
to see which packages and versions are available.

**Supported input formats**:
- 10X Genomics (barcodes.tsv.gz, features.tsv.gz, matrix.mtx.gz)
- Seurat objects (.rds, .RData)
- SingleCellExperiment objects (.rds, converted to Seurat)
- h5ad files (Python/Scanpy output, converted via ICellbioRpy or SeuratDisk)
- 1Cellbio zip results (via ICellbioRpy::read1Cellbio)
- Custom matrices (detected by file extension and structure)

## Core Workflow

The pipeline consists of 12 steps with a mandatory human-in-the-loop checkpoint
between Steps 7 and 8.

### Pre-pipeline Setup

1. **Package management**: Load required packages. Check installed versions in
   `references/r-package-versions.md`. Do not install packages that are already
   present unless the user explicitly requests a different version.
2. **Checkpoint system**: Initialize checkpoint management. See
   `scripts/checkpoint_manager.R` for reusable functions.
3. **Output directories**: Create `results/{QC,doublets,clustering,visualization,differential_expression,cell_annotation,cell_proportion,gene_set_analysis,checkpoints}/`

### Analysis Steps

**Step 0: Species Detection**
- **Before any QC**, determine the species of the dataset. This is critical for
  correct mitochondrial gene filtering.
- First check if the user has explicitly provided species information (via
  `SPECIES` configuration variable or conversation context).
- If not provided, auto-detect from gene naming conventions:
  - `^mt-` pattern matches genes -> **mouse** (e.g., mt-Nd1, mt-Co1)
  - `^MT-` pattern matches genes -> **human** (e.g., MT-ND1, MT-CO1)
  - `^Mt-` pattern matches genes -> **rat** (e.g., Mt-Nd1)
- Store the detected species in `SPECIES` and use it to set the mitochondrial
  pattern for Step 2.
- Common species and their mitochondrial patterns:
  - Human: `^MT-`
  - Mouse: `^mt-`
  - Rat: `^Mt-`

**Step 1: Data Loading**
- Auto-detect input format and use the appropriate reader
- Merge multiple samples, add sample IDs and group metadata
- Save checkpoint: `checkpoint_01_data_loading.RData`

**Step 2: QC and Cell Filtering**
- Calculate `nFeature_RNA`, `nCount_RNA`, `percent.mt`, `percent.rb`
- **Use species-appropriate mitochondrial pattern** from Step 0:
  - Human: `PercentageFeatureSet(seurat_obj, pattern = "^MT-")`
  - Mouse: `PercentageFeatureSet(seurat_obj, pattern = "^mt-")`
  - Rat: `PercentageFeatureSet(seurat_obj, pattern = "^Mt-")`
- Generate QC violin plots and scatter plots
- Filter cells by configurable thresholds (default: nFeature 200-6000, nCount 500-30000, percent.mt < 20)
- Save checkpoint: `checkpoint_02_qc_filtering.RData`

**Step 3: Doublet Detection and Removal (scDblFinder)**
- **Mandatory step** -- always run scDblFinder after QC filtering.
- Convert Seurat object to SingleCellExperiment for scDblFinder:
  ```r
  seurat_obj <- JoinLayers(seurat_obj)  # Seurat v5
  sce <- as.SingleCellExperiment(seurat_obj)
  sce$sample <- seurat_obj$sample
  ```
- Run scDblFinder in per-sample mode for robust detection:
  ```r
  sce <- scDblFinder(sce, samples = "sample",
                     BPPARAM = BiocParallel::SerialParam(progressbar = TRUE))
  ```
- Transfer results back to Seurat:
  ```r
  seurat_obj$scDblFinder.score <- sce$scDblFinder.score
  seurat_obj$scDblFinder.class <- sce$scDblFinder.class
  ```
- Visualize doublet score distributions, report per-sample doublet rates.
- Remove doublets: `subset(seurat_obj, scDblFinder.class == "singlet")`
- Save checkpoint: `checkpoint_03_doublet_removal.RData`

**Step 4: Normalization and Feature Selection**
- LogNormalize (scale.factor = 10000)
- FindVariableFeatures (method = "vst", nfeatures = 2000)
- Visualize top variable features
- Save checkpoint: `checkpoint_04_normalization.RData`

**Step 5: Scaling and PCA**
- ScaleData on variable features
- RunPCA (npcs = 50)
- Generate PCA plots and ElbowPlot
- Save checkpoint: `checkpoint_05_scaling_pca.RData`

**Step 5b: Harmony2 Batch Correction**
- **Always run Harmony2 after PCA** for batch correction across samples.
- API: `RunHarmony(seurat_obj, group.by.vars = "sample", reduction.save = "harmony")`
- Harmony2 (v2.0.1, branch "harmony2") is significantly faster than harmony v1.
- After Harmony2, use `reduction = "harmony"` for UMAP and clustering downstream.
- Do NOT run the old CRAN harmony. Prefer the local harmony2 at
  `单细胞工具算法/harmony-harmony2/`.

**Step 6: Dimensionality Reduction and Clustering**
- RunUMAP (dims = 1:30) with `reduction = "harmony"`
- Build neighbor graph (FindNeighbors) with `reduction = "harmony"`
- **Present user with 4 clustering options** (via AskUserQuestion):

  **Option 1 -- Traditional Resolution**:
  - User specifies one or more resolution values (e.g., 0.1, 0.3, 0.5, 1.0)
  - Run `FindClusters()` at each resolution
  - Generate UMAP at each resolution + clustree for comparison
  - User picks preferred resolution

  **Option 2 -- recall (Auto-clustering)**:
  - Use `recall::FindClustersRecall()` which auto-determines cluster count
    via synthetic null variables and hypothesis testing
  - Published in AJHG (2025)
  - See `references/tool-packages.md` for details

  **Option 3 -- CHOIR (Hierarchical Auto-clustering)**:
  - Use `CHOIR::CHOIR()` which builds a hierarchical tree and prunes via
    permutation-based random forest testing
  - Published in Nature Genetics
  - Internally handles variable features, reduction, neighbors, and clustering
  - Key parameters: `alpha = 0.05`, `min_cluster_depth = 2000`
  - Can use pre-computed harmony reduction: `reduction = "harmony"`
  - See `references/tool-packages.md` for full parameter reference

  **Option 4 -- SC3s (Consensus Clustering, Python)**:
  - Use `sc3s.tl.consensus(adata, n_clusters = ...)` -- accelerated SC3
    consensus clustering (MiniBatchKMeans + NMF), scales to millions of cells
  - Published in BMC Bioinformatics (2022)
  - Requires exporting PCA embeddings from Seurat to AnnData (no expression
    matrix needed), then reading cluster labels back into Seurat; see
    `references/tool-packages.md` for the R -> Python -> R workflow
  - Run multiple k values (e.g. [10, 15, 20, 30]) + clustree for comparison

- Generate publication-quality UMAP plots using scop `CellDimPlot()` or
  ggunchull + ggrepel style (see `references/visualization-reference.md`)
- Save checkpoint: `checkpoint_06_clustering.RData`

**Step 7: Marker Gene Identification**
- JoinLayers() for Seurat v5 compatibility (only if Assay5 with split layers)
- For large datasets (>50k cells), prefer **COSG** (`references/tool-packages.md`):
  ```r
  marker_cosg <- cosg(seurat_obj, groups = "all", assay = "RNA",
                      layer = "data", mu = 1, n_genes_user = 100)
  ```
  ultra-fast (million cells in <2 min), high specificity; results in
  `marker_cosg$names` / `marker_cosg$scores`; `mu = 10~100` for more specific markers
- Otherwise FindAllMarkers (only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
- Extract top 10 markers per cluster
- Generate marker heatmap and dot plot using scop `GroupHeatmap()` or
  custom scop-style implementations. See `references/visualization-reference.md`.
- Save checkpoint: `checkpoint_07_markers.RData`

**Human-in-the-loop checkpoint**: Export `cluster_markers_top10.csv` and
**STOP**. Wait for the user to review markers and provide a cell type
annotation table (cluster_id | cell_type). Do not proceed to Step 8 until
explicit user confirmation and annotation input.

**Step 8: Cell Type Annotation**
- Apply user-provided annotations to clusters via AddMetaData
- Ensure cell_type is a factor with no duplicate levels
- Generate annotated UMAP using scop `CellDimPlot()` or enhanced style
- Generate cell-type marker heatmap and dot plot
- Save checkpoint: `checkpoint_08_annotation.RData`

**Step 9: Inter-group Differential Analysis**
- For each cell type, subset and run FindMarkers between groups
- Or use scop `RunDEtest()` for extended test methods (MAST, DESeq2, etc.)
- Use configurable thresholds (default: min.pct = 0.1, logfc.threshold = 0.25)
- Combine results with cell_type and comparison labels
- Generate volcano plots using scop `DEtestPlot()` style or custom
  multi-group volcano. See `references/visualization-reference.md`.
- Save checkpoint: `checkpoint_09_de_analysis.RData`

**Step 10: Cell Proportion Analysis**
- Calculate proportions by sample and by group
- Generate plots using scop `CellStatPlot()` (bar, stacked, dodge, etc.)
  or custom ggplot2 bar charts
- Save checkpoint: `checkpoint_10_cell_proportion.RData`

**Step 11: Gene Set Enrichment Analysis (irGSEA)**
- Load gene sets (GO_BP, KEGG, Hallmark, etc.)
- Run irGSEA scoring (GSVA, ssGSEA, UCell methods)
- Compare gene set activity across cell types and groups
- Generate gene set score heatmaps and differential bar/dot plots
- Save checkpoint: `checkpoint_11_gene_set_analysis.RData`

**Step 12: Final Save and Summary**
- Save final RDS: `results/final_singlecell_analysis.rds`
- Generate analysis summary CSV
- Clean workspace and run gc()

## Key Guidelines

### Species Detection
- **Always determine species before QC**. Wrong mitochondrial pattern leads to
  percent.mt being always 0, causing poor QC filtering.
- Check for user-provided species first, then auto-detect from gene names.
- The `detect_species()` function in `scripts/full_pipeline.R` handles this.

### Package Version Awareness
- **Always check `references/r-package-versions.md`** before writing code.
- The user's installed Seurat is v5.3.0. Use Seurat v5 syntax (e.g., `JoinLayers()`,
  `GetAssayData(layer = "counts")` instead of `GetAssayData(slot = "counts")`).
- If a package is not in the version report, check if it needs installation.

### Data Format Handling
- When the input format is unclear, inspect the directory structure to determine
  whether it is 10X, h5ad, RDS, or another format.
- For h5ad or non-R formats, use `ICellbioRpy` or `SeuratDisk::Convert()` to
  create a Seurat object. See `references/tool-packages.md` for details.

### Doublet Removal
- **scDblFinder is mandatory**, not optional. Always run it after QC.
- Convert Seurat -> SCE -> scDblFinder -> back to Seurat.
- Use per-sample mode (`samples = "sample"`) for robust detection.

### Clustering Strategy
- **Always ask the user to choose the clustering method before clustering**
  and let them pick:
  1. Traditional resolution (user specifies values)
  2. recall (auto, AJHG 2025)
  3. CHOIR (hierarchical auto, Nature Genetics)
  4. SC3s (consensus, Python, BMC Bioinformatics 2022)
- Default recommendation: recall for most datasets, CHOIR for complex tissues
  with expected hierarchical structure, SC3s for very large datasets or when
  consensus-cluster stability is desired.

### Marker Gene Identification
- **COSG is the default for large datasets (>50k cells)**: cosine
  similarity-based, ultra-fast, high specificity.
- FindAllMarkers only for small datasets or when p-values / percent statistics
  are required.

### Visualization Standards
- **Prefer scop functions** when the package is available:
  - `CellDimPlot()` for UMAP/tSNE (replaces DimPlot)
  - `GroupHeatmap()` for expression heatmaps (replaces DoHeatmap)
  - `DEtestPlot()` for volcano/DE result plots
  - `CellStatPlot()` for cell proportion/statistics plots
- When scop is not available or too heavy, use custom ggplot2 implementations
  following the same style. See `references/visualization-reference.md`.
- For UMAPs: use scop `CellDimPlot(add_mark = TRUE)` or ggunchull + ggrepel.
- For heatmaps: follow scop `GroupHeatmap` style (Z-score, RdBu palette).
- For dot plots: RdBu or blue-white-red gradient, theme_bw, italic gene names.
- For volcano plots: scop `DEtestPlot(plot_type = "volcano")` style.

### Group Label Simplification
- After loading group information, always call `clean_group_labels()` (from
  `scripts/full_pipeline.R`) to strip Chinese and redundant annotations.
- Example mapping: "Severe（重症新冠）" -> "Severe"
- Preserve the original labels in a separate `group_raw` metadata column.

### Checkpoint Discipline
- Always save a checkpoint after each major step.
- On pipeline restart, detect the latest checkpoint and resume from there.
- Clean up old checkpoints (keep last 2) to manage disk space.
- Reusable checkpoint functions are in `scripts/checkpoint_manager.R`.

## Resources

### scripts/
- `checkpoint_manager.R` - Reusable checkpoint save/load/cleanup functions
- `full_pipeline.R` - Complete analysis pipeline script with all 12 steps
- `visualization_utils.R` - Reusable plotting functions (scop wrappers + custom ggplot2)

### references/
- `analysis-steps.md` - Detailed description of all steps with parameters
- `r-package-versions.md` - Installed R package versions (read before coding)
- `visualization-reference.md` - Visualization code patterns and color schemes
- `tool-packages.md` - External tool packages (recall, CHOIR, SC3s, COSG, scDblFinder, scop, irGSEA, ICellbioRpy)
