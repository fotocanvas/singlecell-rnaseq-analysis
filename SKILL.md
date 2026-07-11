---
name: singlecell-rnaseq-analysis
description: |
  Single-cell RNA sequencing (scRNA-seq) analysis pipeline for data loading, quality control, clustering, cell type annotation, differential expression analysis, and visualization using R/Seurat. Use when the user asks about: (1) analyzing single-cell RNA-seq data, (2) running Seurat pipelines, (3) cell clustering or cell type annotation, (4) scRNA-seq differential expression analysis, (5) generating UMAP/t-SNE, heatmap, dot plot, or volcano plot visualizations for single-cell data, (6) converting between single-cell data formats (10X, h5ad, SingleCellExperiment), (7) removing doublets from scRNA-seq data, (8) gene set enrichment analysis on single-cell data. The pipeline supports multiple input formats, automated checkpointing, human-in-the-loop cell annotation, species-aware QC, and multiple clustering strategies (manual, recall, CHOIR).
install_method: upload
---

# Single-cell RNA-seq Analysis Pipeline

## Overview

This skill provides a complete R/Seurat-based single-cell RNA-seq analysis
pipeline. It reads data in multiple formats, performs species-aware QC,
mandatory doublet removal with scDblFinder, normalization, dimensionality
reduction, flexible clustering (manual/recall/CHOIR), marker gene
identification, human-in-the-loop cell annotation, differential expression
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
   `references/r-package-versions.md`. **If any required package is NOT installed,
   you MUST install it before proceeding — do NOT skip the step or silently fall
   back to an alternative.** Installation rules:
   - CRAN packages: `install.packages("pkg", repos = "https://cloud.r-project.org")`
   - GitHub packages: `remotes::install_github("owner/repo")`
   - Bioconductor: `BiocManager::install("pkg")`
   - If a package is not on CRAN, search for its GitHub repository (e.g., via
     web search or rdrr.io/github) and install from there.
   - Common non-CRAN packages in this pipeline:
     - `ggunchull`: `remotes::install_github("sajuukLyu/ggunchull")`
     - `harmony2`: install from local source or GitHub
     - `Scimilarity`: Python pip package, not R
   - Always verify installation succeeded before proceeding.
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
- **Present user with 3 clustering options** (via AskUserQuestion):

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

- Generate publication-quality UMAP plots using scop `CellDimPlot()` or
  ggunchull + ggrepel style (see `references/visualization-reference.md`)
- Save checkpoint: `checkpoint_06_clustering.RData`

**Step 7: Marker Gene Identification**
- JoinLayers() for Seurat v5 compatibility
- FindAllMarkers (only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
- Extract top 10 markers per cluster
- Generate marker heatmap and dot plot using scop `GroupHeatmap()` or
  custom scop-style implementations. See `references/visualization-reference.md`.
- Save checkpoint: `checkpoint_07_markers.RData`

**Human-in-the-loop checkpoint**: Export `cluster_markers_top10.csv` and
**STOP**. Wait for the user to review markers and provide a cell type
annotation table (cluster_id | cell_type). Do not proceed to Step 8 until
explicit user confirmation and annotation input.

**Step 8: Cell Type Annotation — MANDATORY USER CHOICE**
- **CRITICAL: You MUST use AskUserQuestion to present the user with annotation method
  options BEFORE proceeding. This step CANNOT be skipped, auto-decided, or defaulted.**
- Present the following options to the user (via AskUserQuestion):

  **Option 1 -- Scimilarity (Automated, recommended for most datasets)**:
  - Python-based automated cell type annotation using the Scimilarity model v1.1
  - Requires Python environment with `scimilarity` package installed
  - Workflow: Export Seurat data → Python `CellAnnotation.annotate_dataset()` → Import annotations back to R
  - Produces detailed cell type labels (203 classes), which should be simplified to broad categories
  - Key code:
    ```python
    from scimilarity import CellAnnotation, lognorm_counts
    model = CellAnnotation(model_path=MODEL_PATH)
    adata = lognorm_counts(adata)  # requires raw counts in adata.layers["counts"]
    adata = model.annotate_dataset(adata)
    # Annotation column is "celltype_hint"
    ```

  **Option 2 -- CHOIR (Hierarchical Auto-clustering with built-in annotation)**:
  - If the user chose CHOIR for clustering (Step 6), annotation labels may already be available
  - Check if CHOIR output includes cluster annotations; if so, apply them directly
  - Otherwise, proceed with manual or other automated annotation

  **Option 3 -- recall (Auto-clustering with built-in annotation)**:
  - If the user chose recall for clustering (Step 6), check for built-in annotation output
  - Otherwise, proceed with manual or other automated annotation

  **Option 4 -- Manual Annotation**:
  - Use the marker genes from Step 7 to manually assign cell type identities
  - The user provides a mapping table (cluster_id → cell_type)
  - Apply via `AddMetaData()` or direct assignment to `seurat_obj$cell_type`

- **Do NOT proceed to downstream analysis until cell type annotation is complete.**
- After annotation, ensure `cell_type` is a factor with no duplicate levels.
- Generate annotated UMAP using scop `CellDimPlot()` or ggunchull + ggrepel style.
- Generate cell-type marker heatmap and dot plot.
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
- **Present 3 options** to the user and let them choose:
  1. Traditional resolution (user specifies values)
  2. recall (auto, AJHG 2025)
  3. CHOIR (hierarchical auto, Nature Genetics)
- Default recommendation: recall for most datasets, CHOIR for complex tissues
  with expected hierarchical structure.

### Visualization Standards
- **Prefer scop functions** when the package is available:
  - `CellDimPlot()` for UMAP/tSNE (replaces DimPlot)
  - `GroupHeatmap()` for expression heatmaps (replaces DoHeatmap)
  - `DEtestPlot()` for volcano/DE result plots
  - `CellStatPlot()` for cell proportion/statistics plots
- When scop is not available or too heavy, use custom ggplot2 implementations
  following the styles below. See `references/visualization-reference.md`.

#### UMAP with ggunchull Hulls (from UMP优化脚本)
- Use `ggunchull::stat_unchull()` to draw alpha-convex hull outlines around cell groups
- Color points by fine `cell_type`, hulls by coarse `main_type`
- Add `ggrepel::geom_text_repel()` for main_type labels at median positions
- Arrow axes via `axis.line = element_line(arrow = arrow(type = "closed"))`
- Full template:
  ```r
  library(ggunchull)
  library(ggrepel)
  # Define main_type mapping for hull grouping (e.g., Myeloid, T/NK, B/Plasma, Stromal)
  # Compute median label positions
  main_type_med <- meta_umap %>%
    group_by(main_type) %>%
    summarise(UMAP_1 = median(UMAP_1), UMAP_2 = median(UMAP_2))
  # Color palette (36 colors for diverse cell types)
  cols <- c(colorRampPalette(c("#1f78b4", "#a6cee3"))(3),
            colorRampPalette(c("#33a02c", "#b2df8a"))(3), "#df65b0",
            colorRampPalette(c("#fdbf6f", "#ff7f00"))(3),
            "#696969", "#d8bfd8", "#008b00", "#fb9a99", "#8b5a2b", "#da70d6",
            colorRampPalette(c("#66cdaa", "#5f9ea0"))(2),
            colorRampPalette(c("#cab2d6", "#6a3d9a"))(6),
            "#1c6597", "#cc6805", "#c6abd4", "#569395", "#dc65d8", "#f99190",
            "#057605", "#575757")
  ggplot(meta_umap, aes(x = UMAP_1, y = UMAP_2)) +
    stat_unchull(aes(fill = main_type, color = main_type),
                 alpha = 0.05, size = 1, lty = 2, delta = 0.25, show.legend = FALSE) +
    geom_point(aes(color = cell_type), size = 0.2, show.legend = FALSE) +
    scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = NULL) +
    scale_color_manual(values = cols) +
    geom_text_repel(aes(label = main_type, color = main_type),
                    fontface = "bold", data = main_type_med,
                    show.legend = FALSE, size = 6) +
    theme(aspect.ratio = 1,
          panel.background = element_blank(),
          panel.grid = element_blank(),
          axis.line = element_line(arrow = arrow(type = "closed")),
          axis.title = element_text(hjust = 0.05, size = 12))
  ```
- If ggunchull is not installed: `remotes::install_github("sajuukLyu/ggunchull")`

#### DotPlot with RdBu Colors (from 气泡图分群和配色)
- Select top 5 markers per cluster: `slice_max(n=5, order_by=avg_log2FC, with_ties=FALSE)` + `distinct(gene, .keep_all=TRUE)`
- **IMPORTANT**: Ensure gene uniqueness before plotting. If Seurat's `DotPlot()` fails
  with "duplicate row.names", use a custom implementation:
  ```r
  expr_data <- GetAssayData(seurat_obj, assay = "RNA", layer = "data")
  # For each cell type, compute avg expression and pct expressed per gene
  # Then plot with ggplot2 geom_point(aes(size=pct, color=avg))
  ```
- Color scheme option 1 (RdBu gradient):
  ```r
  scale_color_gradientn(colors = rev(brewer.pal(7, "RdBu")),
    guide = guide_colorbar(title = "Mean expression", barwidth = 0.8, barheight = 4))
  ```
- Color scheme option 2 (blue-white-red diverging):
  ```r
  scale_color_gradientn(colors = c("#2166ac", "#f7f7f7", "#b2182b"),
    guide = guide_colorbar(title = "Average expression"))
  ```
- Size and theme:
  ```r
  scale_size_continuous(range = c(0, 5), breaks = c(25, 50, 75, 100),
    labels = c("25", "50", "75", "100")) +
  guides(size = guide_legend(title = "Fraction of cells (%)",
    override.aes = list(shape = 21, colour = "black", fill = NA, stroke = 0.5))) +
  theme_bw() +
  theme(strip.background = element_blank(), strip.text = element_blank(),
    panel.spacing = unit(0.1, "lines"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.major = element_line(color = "grey95", linewidth = 0.2),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "italic"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title = element_blank(),
    plot.margin = margin(10, 10, 10, 10))
  ```

#### Multi-group Volcano Plot (from 多组差异分析火山图R)
- For each cell type, run `FindMarkers()` between groups (e.g., Post vs Pre)
- Combine all DE results with `cell_type` and `direction` (Up/Down/Ns) columns
- Use jittered x-axis to separate groups: `jitter(as.numeric(as.factor(group)), amount=0.4)`
- Key structure:
  ```r
  library(ggnewscale)
  set.seed(123)
  volc_data$jittered_group <- jitter(as.numeric(as.factor(volc_data$group)), amount = 0.4)
  # Top genes per group/direction
  top_genes <- volc_data %>%
    filter(direction %in% c("Up", "Down")) %>%
    group_by(group, direction) %>%
    slice_max(order_by = abs(log2FC), n = 5, with_ties = FALSE) %>%
    left_join(volc_data %>% select(group, gene, jittered_group) %>% distinct(),
              by = c("group", "gene"))
  ggplot(data = volc_data) +
    geom_jitter(aes(x = jittered_group, y = log2FC, color = direction,
                    size = abs(log2FC), alpha = abs(log2FC)), width = 0, shape = 16) +
    geom_tile(aes(x = as.numeric(as.factor(group)), y = 0, fill = group),
              height = 1.5, alpha = 0.6) +
    geom_text(data = data.frame(group = unique(volc_data$group)),
              aes(x = as.numeric(as.factor(group)), y = 0, label = group), size = 4.5) +
    scale_fill_manual(values = c('#8dd3c7','#ffffb3','#bebada','#fb8072','#80b1d3')) +
    ggnewscale::new_scale_fill() +
    geom_jitter(data = top_genes,
                aes(x = jittered_group, y = log2FC, size = abs(log2FC), fill = direction),
                width = 0, shape = 21, stroke = 1.2, color = "black", alpha = 0.8) +
    geom_text_repel(data = top_genes,
                    aes(x = jittered_group, y = log2FC, label = gene),
                    box.padding = unit(0.4, "lines"), point.padding = unit(0.2, "lines"),
                    segment.color = "black", force = 1.5, max.overlaps = Inf) +
    geom_hline(yintercept = c(-1, 1)) +
    scale_y_continuous(limits = c(-10, 10)) +
    scale_size(range = c(0.2, 5)) +
    scale_alpha(range = c(0.05, 0.6)) +
    scale_color_manual(values = c("Up" = "#f46d43", "Ns" = "#bdbdbd", "Down" = "#0080BB")) +
    scale_fill_manual(values = c("Up" = "#f46d43", "Down" = "#0080BB"), guide = "none") +
    scale_x_continuous(breaks = 1:n_groups, labels = unique(volc_data$group)) +
    theme_bw() +
    theme(axis.text = element_text(color = "#000000", size = 12),
          axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title = element_text(color = "#000000", size = 14),
          panel.grid = element_blank(),
          legend.background = element_rect(color = "#969696"))
  ```
- Save at `width = 12, height = 6, dpi = 600`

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
- `tool-packages.md` - External tool packages (recall, CHOIR, scDblFinder, scop, irGSEA, ICellbioRpy)
