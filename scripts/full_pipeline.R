# =============================================================================
# Full Single-cell RNA-seq Analysis Pipeline
# 12-step workflow with species detection, scDblFinder, flexible clustering,
# and scop visualization integration.
# =============================================================================

# =============================================================================
# HELPER: Clean group labels (AI-simplified)
# =============================================================================
clean_group_labels <- function(labels) {
  cleaned <- as.character(labels)
  cleaned <- gsub("\uff08[^\uff09]*\uff09", "", cleaned)
  cleaned <- gsub("\\([^)]*\\)", "", cleaned)
  cleaned <- trimws(cleaned)
  cleaned <- ifelse(grepl("^Healthy\\s+control", cleaned, ignore.case = TRUE), "Control", cleaned)
  cleaned <- ifelse(grepl("^Normal$", cleaned, ignore.case = TRUE), "Control", cleaned)
  cleaned <- ifelse(grepl("^WT$", cleaned, ignore.case = TRUE), "Control", cleaned)
  return(cleaned)
}

# =============================================================================
# HELPER: Species detection from gene names
# =============================================================================
detect_species <- function(gene_names) {
  n_mt_lower <- sum(grepl("^mt-", gene_names))
  n_mt_upper <- sum(grepl("^MT-", gene_names))
  n_mt_title <- sum(grepl("^Mt-", gene_names))

  if (n_mt_lower > 5) {
    return(list(species = "mouse", mt_pattern = "^mt-", rb_pattern = "^Rp[sl]",
                evidence = paste0("Found ", n_mt_lower, " genes matching ^mt-")))
  } else if (n_mt_upper > 5) {
    return(list(species = "human", mt_pattern = "^MT-", rb_pattern = "^RP[SL]",
                evidence = paste0("Found ", n_mt_upper, " genes matching ^MT-")))
  } else if (n_mt_title > 5) {
    return(list(species = "rat", mt_pattern = "^Mt-", rb_pattern = "^Rp[sl]",
                evidence = paste0("Found ", n_mt_title, " genes matching ^Mt-")))
  } else {
    return(list(species = "unknown", mt_pattern = "^MT-", rb_pattern = "^RP[SL]",
                evidence = "Could not auto-detect species. Using human pattern as default."))
  }
}

# =============================================================================
# 0. CONFIGURATION
# =============================================================================

# --- Input data ---
DATA_PATH <- "./your_data_directory"
SAMPLE_PATTERN <- NULL
EXCLUDE_SAMPLES <- c()
GROUP_FILE <- NULL

# --- Species (NULL = auto-detect from gene names) ---
SPECIES <- NULL           # Options: "human", "mouse", "rat", or NULL for auto-detect

# --- QC thresholds ---
QC_NFEATURE_MIN <- 200
QC_NFEATURE_MAX <- 6000
QC_NCOUNT_MIN <- 500
QC_NCOUNT_MAX <- 30000
QC_PERCENT_MT_MAX <- 20

# --- Analysis parameters ---
N_VARIABLE_FEATURES <- 2000
PCA_NPCS <- 50
UMAP_DIMS <- 1:30
MARKER_TOP_N <- 10
DE_MIN_PCT <- 0.1
DE_LOGFC_THRESHOLD <- 0.25

# --- Clustering method ---
# Options: "manual", "recall", "CHOIR"
CLUSTERING_METHOD <- "recall"
CLUSTER_RESOLUTIONS <- c(0.5, 0.8, 1.0)   # Only used when CLUSTERING_METHOD = "manual"

# --- CHOIR parameters (only used when CLUSTERING_METHOD = "CHOIR") ---
CHOIR_ALPHA <- 0.05
CHOIR_MIN_CLUSTER_DEPTH <- 2000
CHOIR_N_TREES <- 50
CHOIR_N_ITERATIONS <- 100

# --- Visualization ---
USE_SCOP <- TRUE          # Use scop for visualization when available

# --- Output ---
OUTPUT_DIR <- "results"

# =============================================================================
# 0.5. LOAD REQUIRED PACKAGES
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(RColorBrewer)
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(ggrepel)
})

# Optional packages
optional_packages <- c(
  "clustree", "pheatmap", "ComplexHeatmap", "circlize",
  "ggunchull", "ggnewscale", "tidyverse", "openxlsx"
)
for (pkg in optional_packages) {
  if (requireNamespace(pkg, quietly = TRUE)) {
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

# Harmony2 (prefer local over CRAN)
if (requireNamespace("harmony", quietly = TRUE)) {
  suppressPackageStartupMessages(library(harmony))
}

# scop (optional, for publication-quality visualization)
scop_available <- FALSE
if (USE_SCOP) {
  if (requireNamespace("scop", quietly = TRUE)) {
    suppressPackageStartupMessages(library(scop))
    scop_available <- TRUE
    message("scop loaded for publication-quality visualization.")
  } else {
    message("scop not installed. Using custom ggplot2 visualization functions.")
  }
}

# =============================================================================
# 0.6. SOURCE UTILITIES
# =============================================================================

script_dir <- ifelse(file.exists("scripts/checkpoint_manager.R"), "scripts", ".")
source(file.path(script_dir, "checkpoint_manager.R"))
source(file.path(script_dir, "visualization_utils.R"))

# =============================================================================
# 0.7. CREATE OUTPUT DIRECTORIES
# =============================================================================

output_dirs <- c(
  file.path(OUTPUT_DIR, "QC"),
  file.path(OUTPUT_DIR, "doublets"),
  file.path(OUTPUT_DIR, "clustering"),
  file.path(OUTPUT_DIR, "visualization"),
  file.path(OUTPUT_DIR, "differential_expression"),
  file.path(OUTPUT_DIR, "cell_annotation"),
  file.path(OUTPUT_DIR, "cell_proportion"),
  file.path(OUTPUT_DIR, "gene_set_analysis"),
  file.path(OUTPUT_DIR, "checkpoints")
)
for (d in output_dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# =============================================================================
# CHECK FOR EXISTING CHECKPOINTS
# =============================================================================

latest_checkpoint <- find_latest_checkpoint()
set.seed(42)

# =============================================================================
# STEP 1: DATA LOADING
# =============================================================================

if (should_run_step("01_data_loading", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 1: Data Loading\n")
  cat("========================================\n")

  if (!dir.exists(DATA_PATH)) {
    stop("Data directory not found: ", DATA_PATH)
  }

  # Detect format and load data
  files <- list.files(DATA_PATH, recursive = FALSE)
  sample_dirs <- list.dirs(DATA_PATH, recursive = FALSE, full.names = FALSE)

  # Filter sample directories by pattern
  if (!is.null(SAMPLE_PATTERN)) {
    sample_dirs <- sample_dirs[grepl(SAMPLE_PATTERN, sample_dirs)]
  }
  if (length(EXCLUDE_SAMPLES) > 0) {
    sample_dirs <- sample_dirs[!sample_dirs %in% EXCLUDE_SAMPLES]
  }

  # Check for flat 10X files (matrix.mtx.gz in DATA_PATH directly)
  has_flat_10x <- any(grepl("_matrix\\.mtx\\.gz$", files))

  seurat_list <- list()

  if (has_flat_10x && length(sample_dirs) == 0) {
    # Flat 10X files in the data directory (e.g., GSE*_RAW)
    mtx_files <- files[grepl("_matrix\\.mtx\\.gz$", files)]
    sample_prefixes <- gsub("_matrix\\.mtx\\.gz$", "", mtx_files)
    cat("Detected flat 10X format. Samples:", paste(sample_prefixes, collapse = ", "), "\n")

    # Load group info if available
    group_lookup <- NULL
    if (!is.null(GROUP_FILE) && file.exists(GROUP_FILE)) {
      if (grepl("\\.xlsx$", GROUP_FILE)) {
        group_info <- openxlsx::read.xlsx(GROUP_FILE)
      } else {
        group_info <- read.csv(GROUP_FILE, stringsAsFactors = FALSE)
      }
      colnames(group_info) <- c("gsm", "group")
      group_lookup <- setNames(group_info$group, group_info$gsm)
    }

    for (s in sample_prefixes) {
      cat("Reading sample:", s, "...\n")
      barcode_file <- file.path(DATA_PATH, paste0(s, "_barcodes.tsv.gz"))
      feature_file <- file.path(DATA_PATH, paste0(s, "_features.tsv.gz"))
      matrix_file  <- file.path(DATA_PATH, paste0(s, "_matrix.mtx.gz"))

      # Fallback: try _genes.tsv.gz if _features.tsv.gz doesn't exist
      if (!file.exists(feature_file)) {
        feature_file <- file.path(DATA_PATH, paste0(s, "_genes.tsv.gz"))
      }

      counts <- ReadMtx(mtx = matrix_file, cells = barcode_file,
                        features = feature_file, feature.column = 2)
      obj <- CreateSeuratObject(counts = counts, project = s,
                                min.cells = 3, min.features = 200)
      obj$sample <- s
      # Match group
      gsm_id <- gsub("^([A-Z0-9]+)_.*$", "\\1", s)
      if (!is.null(group_lookup) && gsm_id %in% names(group_lookup)) {
        obj$group <- group_lookup[[gsm_id]]
      } else {
        obj$group <- gsub("^[A-Z0-9]+_", "", s)
      }
      seurat_list[[s]] <- obj
      cat("  Cells:", ncol(obj), "Genes:", nrow(obj), "\n")
    }
  } else {
    # Directory-based 10X format
    cat("Found samples:", paste(sample_dirs, collapse = ", "), "\n")

    for (sample in sample_dirs) {
      sample_path <- file.path(DATA_PATH, sample)
      cat("Reading sample:", sample, "...\n")

      counts <- Read10X(data.dir = sample_path)
      obj <- CreateSeuratObject(counts = counts, project = "SingleCell",
                                min.cells = 3, min.features = 200)
      obj$sample <- sample

      # Infer group from sample name or group file
      if (!is.null(GROUP_FILE) && file.exists(GROUP_FILE)) {
        if (grepl("\\.xlsx$", GROUP_FILE)) {
          group_df <- openxlsx::read.xlsx(GROUP_FILE)
        } else {
          group_df <- read.csv(GROUP_FILE, stringsAsFactors = FALSE)
        }
        group_match <- group_df[group_df[,1] == sample, 2]
        obj$group <- ifelse(length(group_match) > 0, group_match, "unknown")
      } else {
        obj$group <- sample
      }

      seurat_list[[sample]] <- obj
    }
  }

  # Merge all samples
  cat("\nMerging samples...\n")
  seurat_obj <- merge(seurat_list[[1]], y = seurat_list[-1],
                      add.cell.ids = names(seurat_list), project = "SingleCell")
  cat("Merged:", nrow(seurat_obj), "genes x", ncol(seurat_obj), "cells\n")

  # Simplify group labels
  seurat_obj[["group_raw"]] <- seurat_obj[["group"]]
  seurat_obj[["group"]] <- clean_group_labels(seurat_obj[["group"]])
  cat("Group distribution:\n")
  print(table(seurat_obj$group))

  rm(seurat_list, obj); gc()
  save_checkpoint("01_data_loading", seurat_obj)
  verify_checkpoint("01_data_loading")
}

# =============================================================================
# STEP 0: SPECIES DETECTION (runs right after data loading)
# =============================================================================

if (is.null(SPECIES) || SPECIES == "auto") {
  cat("\n========================================\n")
  cat("  STEP 0: Species Detection\n")
  cat("========================================\n")

  species_info <- detect_species(rownames(seurat_obj))
  SPECIES <- species_info$species
  MT_PATTERN <- species_info$mt_pattern
  RB_PATTERN <- species_info$rb_pattern
  cat("  Detected species:", SPECIES, "\n")
  cat("  Evidence:", species_info$evidence, "\n")
  cat("  Mitochondrial pattern:", MT_PATTERN, "\n")

  if (SPECIES == "unknown") {
    cat("  WARNING: Could not detect species. Using human pattern (^MT-).\n")
    cat("  Please set SPECIES in configuration if this is incorrect.\n")
  }
} else {
  cat("\nUsing user-specified species:", SPECIES, "\n")
  mt_patterns <- list(human = "^MT-", mouse = "^mt-", rat = "^Mt-")
  rb_patterns <- list(human = "^RP[SL]", mouse = "^Rp[sl]", rat = "^Rp[sl]")
  MT_PATTERN <- mt_patterns[[tolower(SPECIES)]]
  RB_PATTERN <- rb_patterns[[tolower(SPECIES)]]
  if (is.null(MT_PATTERN)) {
    stop("Unsupported species: ", SPECIES,
         ". Please use 'human', 'mouse', 'rat', or NULL for auto-detect.")
  }
}

# =============================================================================
# STEP 2: QC AND CELL FILTERING
# =============================================================================

if (should_run_step("02_qc_filtering", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 2: QC and Cell Filtering\n")
  cat("========================================\n")

  # Calculate QC metrics with species-appropriate patterns
  cat("  Using mitochondrial pattern:", MT_PATTERN, "(species:", SPECIES, ")\n")
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = MT_PATTERN)
  seurat_obj[["percent.rb"]] <- PercentageFeatureSet(seurat_obj, pattern = RB_PATTERN)

  cat("QC metrics summary (before filtering):\n")
  print(summary(seurat_obj@meta.data[, c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb")]))

  # Pre-filter QC plots
  qc_vln_pre <- VlnPlot(seurat_obj,
                        features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
                        ncol = 4, group.by = "sample", pt.size = 0.01) +
    plot_annotation(title = "QC Before Filtering")
  ggsave(file.path(OUTPUT_DIR, "QC", "qc_violin_pre_filter.pdf"),
         qc_vln_pre, width = 20, height = 5)

  qc_scatter1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA",
                                feature2 = "percent.mt", group.by = "sample")
  qc_scatter2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA",
                                feature2 = "nFeature_RNA", group.by = "sample")
  ggsave(file.path(OUTPUT_DIR, "QC", "qc_scatter_mt_pre.pdf"), qc_scatter1, width = 10, height = 6)
  ggsave(file.path(OUTPUT_DIR, "QC", "qc_scatter_features_pre.pdf"), qc_scatter2, width = 10, height = 6)

  # Cell filtering
  cat("Filtering cells...\n")
  cat("  Before:", ncol(seurat_obj), "cells\n")
  seurat_obj <- subset(seurat_obj, subset =
    nFeature_RNA > QC_NFEATURE_MIN & nFeature_RNA < QC_NFEATURE_MAX &
    nCount_RNA > QC_NCOUNT_MIN & nCount_RNA < QC_NCOUNT_MAX &
    percent.mt < QC_PERCENT_MT_MAX)
  cat("  After:", ncol(seurat_obj), "cells\n")
  print(table(seurat_obj$sample))

  # Post-filter QC plots
  qc_vln_post <- VlnPlot(seurat_obj,
                         features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb"),
                         ncol = 4, group.by = "sample", pt.size = 0.01) +
    plot_annotation(title = "QC After Filtering")
  ggsave(file.path(OUTPUT_DIR, "QC", "qc_violin_post_filter.pdf"),
         qc_vln_post, width = 20, height = 5)

  save_checkpoint("02_qc_filtering", seurat_obj)
  verify_checkpoint("02_qc_filtering")
  cleanup_old_checkpoints("02_qc_filtering")
}

# =============================================================================
# STEP 3: DOUBLET DETECTION AND REMOVAL (scDblFinder)
# =============================================================================

if (should_run_step("03_doublet_removal", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 3: Doublet Detection (scDblFinder)\n")
  cat("========================================\n")

  # Join layers before SCE conversion (Seurat v5)
  if ("layers" %in% slotNames(seurat_obj@assays$RNA) &&
      length(seurat_obj@assays$RNA@layers) > 1) {
    seurat_obj <- JoinLayers(seurat_obj)
  }

  # Convert to SingleCellExperiment for scDblFinder
  cat("Converting to SingleCellExperiment...\n")
  sce <- as.SingleCellExperiment(seurat_obj)
  sce$sample <- seurat_obj$sample

  cat("Running scDblFinder (per-sample mode)...\n")
  sce <- scDblFinder(sce, samples = "sample", verbose = TRUE,
                     BPPARAM = BiocParallel::SerialParam(progressbar = TRUE))

  # Transfer results back to Seurat
  seurat_obj$scDblFinder.score <- sce$scDblFinder.score
  seurat_obj$scDblFinder.class <- sce$scDblFinder.class

  n_doublets <- sum(seurat_obj$scDblFinder.class == "doublet", na.rm = TRUE)
  n_singlets <- sum(seurat_obj$scDblFinder.class == "singlet", na.rm = TRUE)
  cat("  Doublets detected:", n_doublets,
      "(", round(100 * n_doublets / ncol(seurat_obj), 1), "%)\n")
  cat("  Singlets:", n_singlets, "\n")

  # Per-sample doublet rates
  cat("  Per-sample doublet rates:\n")
  print(table(seurat_obj$sample, seurat_obj$scDblFinder.class))

  # Visualize doublet scores
  dbl_plot <- VlnPlot(seurat_obj, features = "scDblFinder.score",
                      group.by = "sample", pt.size = 0.01) +
    ggtitle("scDblFinder Doublet Scores by Sample")
  ggsave(file.path(OUTPUT_DIR, "doublets", "doublet_scores.pdf"), dbl_plot, width = 10, height = 5)

  # UMAP colored by doublet class (if UMAP exists from previous run)
  if ("umap" %in% Reductions(seurat_obj)) {
    dbl_umap <- DimPlot(seurat_obj, group.by = "scDblFinder.class") +
      ggtitle("Doublet Classification on UMAP")
    ggsave(file.path(OUTPUT_DIR, "doublets", "doublet_umap.pdf"), dbl_umap, width = 10, height = 8)
  }

  # Remove doublets
  cat("Removing doublets...\n")
  cat("  Before:", ncol(seurat_obj), "cells\n")
  seurat_obj <- subset(seurat_obj, scDblFinder.class == "singlet")
  cat("  After:", ncol(seurat_obj), "cells\n")

  rm(sce); gc()
  save_checkpoint("03_doublet_removal", seurat_obj)
  verify_checkpoint("03_doublet_removal")
  cleanup_old_checkpoints("03_doublet_removal")
}

# =============================================================================
# STEP 4: NORMALIZATION AND FEATURE SELECTION
# =============================================================================

if (should_run_step("04_normalization", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 4: Normalization and Feature Selection\n")
  cat("========================================\n")

  seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize",
                              scale.factor = 10000)
  seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst",
                                     nfeatures = N_VARIABLE_FEATURES)

  top10 <- head(VariableFeatures(seurat_obj), 10)
  plot_var <- VariableFeaturePlot(seurat_obj)
  plot_var <- LabelPoints(plot = plot_var, points = top10, repel = TRUE)
  ggsave(file.path(OUTPUT_DIR, "visualization", "variable_features.pdf"),
         plot_var, width = 12, height = 6)

  save_checkpoint("04_normalization", seurat_obj)
  verify_checkpoint("04_normalization")
  cleanup_old_checkpoints("04_normalization")
}

# =============================================================================
# STEP 5: SCALING AND PCA
# =============================================================================

if (should_run_step("05_scaling_pca", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 5: Scaling and PCA\n")
  cat("========================================\n")

  variable_features <- VariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj, features = variable_features)
  seurat_obj <- RunPCA(seurat_obj, features = variable_features, npcs = PCA_NPCS)

  pca_plot <- DimPlot(seurat_obj, reduction = "pca", group.by = "sample") +
    ggtitle("PCA by Sample")
  ggsave(file.path(OUTPUT_DIR, "visualization", "pca_by_sample.pdf"),
         pca_plot, width = 10, height = 8)

  elbow_plot <- ElbowPlot(seurat_obj, ndims = PCA_NPCS) +
    ggtitle("PCA Elbow Plot")
  ggsave(file.path(OUTPUT_DIR, "visualization", "pca_elbow.pdf"),
         elbow_plot, width = 10, height = 6)

  save_checkpoint("05_scaling_pca", seurat_obj)
  verify_checkpoint("05_scaling_pca")
  cleanup_old_checkpoints("05_scaling_pca")
}

# =============================================================================
# STEP 5b: HARMONY2 BATCH CORRECTION
# =============================================================================

harmony_available <- requireNamespace("harmony", quietly = TRUE)
harmony_already_done <- "harmony" %in% Seurat::Reductions(seurat_obj)

if (harmony_available && !harmony_already_done) {
  cat("\n========================================\n")
  cat("  STEP 5b: Harmony2 Batch Correction\n")
  cat("========================================\n")

  seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "sample",
                           reduction.save = "harmony")
  cat("Harmony2 complete.\n")

  harm_plot <- DimPlot(seurat_obj, reduction = "harmony", group.by = "sample") +
    ggtitle("Harmony by Sample")
  ggsave(file.path(OUTPUT_DIR, "visualization", "harmony_by_sample.pdf"),
         harm_plot, width = 10, height = 8)
} else if (harmony_already_done) {
  cat("\nHarmony2 already computed (found in object). Skipping.\n")
} else {
  cat("\nHarmony not available. Using PCA for downstream analysis.\n")
}

# Determine which reduction to use downstream
reduction_for_downstream <- ifelse(
  "harmony" %in% Seurat::Reductions(seurat_obj), "harmony", "pca"
)
cat("Using reduction:", reduction_for_downstream, "\n")

# =============================================================================
# STEP 6: DIMENSIONALITY REDUCTION AND CLUSTERING
# =============================================================================

if (should_run_step("06_clustering", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 6: Clustering (Method:", CLUSTERING_METHOD, ")\n")
  cat("========================================\n")

  # UMAP and neighbor graph
  seurat_obj <- RunUMAP(seurat_obj, dims = UMAP_DIMS, reduction = reduction_for_downstream)
  seurat_obj <- FindNeighbors(seurat_obj, dims = UMAP_DIMS, reduction = reduction_for_downstream)

  # ---- Branch by clustering method ----
  if (CLUSTERING_METHOD == "manual") {
    cat("  Method: Traditional resolution-based clustering\n")
    cat("  Resolutions:", paste(CLUSTER_RESOLUTIONS, collapse = ", "), "\n")

    for (res in CLUSTER_RESOLUTIONS) {
      seurat_obj <- FindClusters(seurat_obj, resolution = res)
      col_name <- paste0("RNA_snn_res.", res)
      if (col_name %in% colnames(seurat_obj@meta.data)) {
        seurat_obj@meta.data[[paste0("cluster_res", res)]] <-
          seurat_obj@meta.data[[col_name]]
      }
    }

    # Set default identity to first resolution
    default_res <- CLUSTER_RESOLUTIONS[1]
    Idents(seurat_obj) <- paste0("cluster_res", default_res)
    seurat_obj$seurat_clusters <- Idents(seurat_obj)
    cat("  Default resolution:", default_res,
        "-> Clusters:", length(unique(Idents(seurat_obj))), "\n")

    # Clustree for resolution comparison
    if (requireNamespace("clustree", quietly = TRUE) && length(CLUSTER_RESOLUTIONS) > 1) {
      clustree_data <- seurat_obj@meta.data[, grep("^cluster_res", colnames(seurat_obj@meta.data))]
      colnames(clustree_data) <- gsub("cluster_res", "res", colnames(clustree_data))
      pdf(file.path(OUTPUT_DIR, "clustering", "clustree.pdf"), width = 12, height = 8)
      print(clustree::clustree(clustree_data, prefix = "res"))
      dev.off()
    }

    # UMAP at each resolution
    for (res in CLUSTER_RESOLUTIONS) {
      p <- DimPlot(seurat_obj, reduction = "umap",
                   group.by = paste0("cluster_res", res), label = TRUE) +
        ggtitle(paste("UMAP (res =", res, ")"))
      ggsave(file.path(OUTPUT_DIR, "clustering",
                       paste0("umap_clusters_res", res, ".pdf")),
             p, width = 10, height = 8)
    }

  } else if (CLUSTERING_METHOD == "recall") {
    cat("  Method: recall (auto-clustering)\n")
    if (!requireNamespace("recall", quietly = TRUE)) {
      stop("Package 'recall' is not installed. Install from GitHub: lcrawlab/recall")
    }

    seurat_obj <- recall::FindClustersRecall(seurat_obj)
    seurat_obj$seurat_clusters <- seurat_obj@meta.data$recall_clusters
    Idents(seurat_obj) <- "recall_clusters"
    cat("  recall clusters:", length(unique(seurat_obj$seurat_clusters)), "\n")

  } else if (CLUSTERING_METHOD == "CHOIR") {
    cat("  Method: CHOIR (hierarchical auto-clustering)\n")
    if (!requireNamespace("CHOIR", quietly = TRUE)) {
      stop("Package 'CHOIR' is not installed. Install from local path: 单细胞工具算法/CHOIR-main/")
    }

    cat("  Running CHOIR (this may take several minutes for large datasets)...\n")

    # CHOIR can use pre-computed harmony reduction
    choir_params <- list(
      object = seurat_obj,
      key = "CHOIR",
      alpha = CHOIR_ALPHA,
      n_trees = CHOIR_N_TREES,
      n_iterations = CHOIR_N_ITERATIONS,
      min_cluster_depth = CHOIR_MIN_CLUSTER_DEPTH,
      reduction = "harmony",
      var_features = VariableFeatures(seurat_obj),
      batch_labels = "sample",
      batch_correction_method = "none",  # Already corrected with Harmony2
      verbose = TRUE,
      random_seed = 42
    )

    seurat_obj <- do.call(CHOIR::CHOIR, choir_params)

    # Extract flat clusters from CHOIR
    choir_clusters <- seurat_obj@misc$CHOIR$clusters
    if (is.null(choir_clusters)) {
      # Try alternative storage location
      choir_clusters <- seurat_obj@tools$CHOIR$clusters
    }
    if (!is.null(choir_clusters)) {
      seurat_obj$CHOIR_clusters <- choir_clusters
      seurat_obj$seurat_clusters <- choir_clusters
      Idents(seurat_obj) <- "CHOIR_clusters"
      cat("  CHOIR clusters:", length(unique(choir_clusters)), "\n")
    } else {
      stop("Could not extract clusters from CHOIR results. Check CHOIR output.")
    }

    # CHOIR UMAP visualization
    if (requireNamespace("CHOIR", quietly = TRUE) &&
        exists("plotCHOIR", where = asNamespace("CHOIR"))) {
      tryCatch({
        p <- CHOIR::plotCHOIR(seurat_obj, key = "CHOIR", label = TRUE)
        ggsave(file.path(OUTPUT_DIR, "clustering", "choir_clusters.pdf"),
               p, width = 10, height = 8)
      }, error = function(e) {
        cat("  Note: CHOIR plot failed:", e$message, "\n")
      })
    }

  } else {
    stop("Unknown CLUSTERING_METHOD: ", CLUSTERING_METHOD,
         ". Use 'manual', 'recall', or 'CHOIR'.")
  }

  # ---- Common UMAP plots (all methods) ----

  # Use scop CellDimPlot if available, otherwise custom
  if (scop_available) {
    tryCatch({
      scop_umap <- CellDimPlot(seurat_obj, group.by = "seurat_clusters",
                                reduction = "umap", label = TRUE,
                                add_mark = TRUE, mark_type = "hull")
      ggsave(file.path(OUTPUT_DIR, "clustering", "umap_clusters_scop.pdf"),
             scop_umap, width = 10, height = 8)
    }, error = function(e) {
      cat("  Note: scop CellDimPlot failed, using standard DimPlot:", e$message, "\n")
    })
  }

  # Standard DimPlot fallback
  umap_clusters <- DimPlot(seurat_obj, reduction = "umap",
                           group.by = "seurat_clusters", label = TRUE) +
    ggtitle("UMAP Clustering")
  ggsave(file.path(OUTPUT_DIR, "clustering", "umap_clusters.pdf"),
         umap_clusters, width = 10, height = 8)

  # Enhanced UMAP with ggunchull (if available)
  if (requireNamespace("ggunchull", quietly = TRUE)) {
    tryCatch({
      p_enhanced <- plot_umap_enhanced(seurat_obj, group_by = "seurat_clusters",
                                        label_by = "seurat_clusters",
                                        save_path = file.path(OUTPUT_DIR, "clustering",
                                                              "umap_enhanced.pdf"))
    }, error = function(e) {
      cat("  Note: Enhanced UMAP failed:", e$message, "\n")
    })
  }

  umap_sample <- DimPlot(seurat_obj, reduction = "umap", group.by = "sample") +
    ggtitle("UMAP by Sample")
  ggsave(file.path(OUTPUT_DIR, "clustering", "umap_sample.pdf"),
         umap_sample, width = 10, height = 8)

  umap_group <- DimPlot(seurat_obj, reduction = "umap", group.by = "group") +
    ggtitle("UMAP by Group")
  ggsave(file.path(OUTPUT_DIR, "clustering", "umap_group.pdf"),
         umap_group, width = 10, height = 8)

  umap_split <- DimPlot(seurat_obj, reduction = "umap", group.by = "group",
                        split.by = "group") +
    ggtitle("UMAP Split by Group")
  ggsave(file.path(OUTPUT_DIR, "clustering", "umap_split_group.pdf"),
         umap_split, width = 15, height = 5)

  save_checkpoint("06_clustering", seurat_obj)
  verify_checkpoint("06_clustering")
  cleanup_old_checkpoints("06_clustering")
}

# =============================================================================
# STEP 7: MARKER GENE IDENTIFICATION
# =============================================================================

if (should_run_step("07_markers", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 7: Marker Gene Identification\n")
  cat("========================================\n")

  Idents(seurat_obj) <- "seurat_clusters"

  # Seurat v5 compatibility
  if ("layers" %in% slotNames(seurat_obj@assays$RNA)) {
    seurat_obj <- JoinLayers(seurat_obj)
  }

  cluster_markers <- FindAllMarkers(seurat_obj, only.pos = TRUE,
                                  min.pct = 0.25, logfc.threshold = 0.25)

  # Extract top N markers per cluster
  top_markers <- cluster_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = MARKER_TOP_N, with_ties = FALSE) %>%
    ungroup()

  write.csv(top_markers,
            file.path(OUTPUT_DIR, "cell_annotation", "cluster_markers_top10.csv"),
            row.names = FALSE)
  write.csv(cluster_markers,
            file.path(OUTPUT_DIR, "cell_annotation", "cluster_markers_all.csv"),
            row.names = FALSE)
  cat("Exported marker genes\n")

  # ---- Visualization ----
  genes_to_plot <- unique(top_markers$gene)

  # scop GroupHeatmap for marker heatmap
  if (scop_available) {
    tryCatch({
      top5 <- cluster_markers %>%
        group_by(cluster) %>%
        slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
        ungroup()
      hm <- GroupHeatmap(seurat_obj, features = unique(top5$gene),
                         group.by = "seurat_clusters",
                         exp_method = "zscore",
                         heatmap_palette = "RdBu")
      pdf(file.path(OUTPUT_DIR, "visualization", "marker_heatmap_scop.pdf"),
          width = 16, height = 10)
      draw(hm$plot)
      dev.off()
    }, error = function(e) {
      cat("  Note: scop GroupHeatmap failed:", e$message, "\n")
    })
  }

  # Custom dot plot
  if (nrow(top_markers) > 0) {
    plot_marker_dotplot(seurat_obj, features = genes_to_plot,
                        group_by = "seurat_clusters",
                        save_path = file.path(OUTPUT_DIR, "visualization", "marker_dotplot.pdf"))
  }

  # Custom heatmap fallback
  top5_markers <- cluster_markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
    ungroup()
  plot_marker_heatmap(seurat_obj, features = unique(top5_markers$gene),
                      group_by = "seurat_clusters",
                      save_path = file.path(OUTPUT_DIR, "visualization", "marker_heatmap.pdf"))

  save_checkpoint("07_markers", seurat_obj, additional_data = cluster_markers)
  verify_checkpoint("07_markers")
  cleanup_old_checkpoints("07_markers")

  # =========================================================================
  # HUMAN-IN-THE-LOOP CHECKPOINT
  # =========================================================================
  cat("\n")
  cat("========================================================================\n")
  cat("  HUMAN-IN-THE-LOOP CHECKPOINT\n")
  cat("========================================================================\n")
  cat("Please review the marker genes exported to:\n")
  cat("  ", file.path(OUTPUT_DIR, "cell_annotation", "cluster_markers_top10.csv"), "\n")
  cat("\nProvide a cell type annotation table with columns:\n")
  cat("  cluster_id | cell_type\n")
  cat("\nSave it as: ", file.path(OUTPUT_DIR, "cell_annotation", "user_annotations.csv"), "\n")
  cat("\nThen set CONTINUE_AFTER_ANNOTATION <- TRUE and re-run this script.\n")
  cat("========================================================================\n")

  CONTINUE_AFTER_ANNOTATION <- FALSE  # Set to TRUE after providing annotations

  if (!CONTINUE_AFTER_ANNOTATION) {
    stop("Pipeline paused for human annotation. Set CONTINUE_AFTER_ANNOTATION <- TRUE to continue.")
  }
}

# =============================================================================
# STEP 8: CELL TYPE ANNOTATION
# =============================================================================

if (should_run_step("08_annotation", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 8: Cell Type Annotation\n")
  cat("========================================\n")

  annotation_file <- file.path(OUTPUT_DIR, "cell_annotation", "user_annotations.csv")
  if (!file.exists(annotation_file)) {
    stop("Annotation file not found: ", annotation_file,
         "\nPlease provide cluster annotations before running this step.")
  }

  annotation_df <- read.csv(annotation_file, stringsAsFactors = FALSE)
  if (!all(c("cluster_id", "cell_type") %in% colnames(annotation_df))) {
    stop("Annotation file must have columns: cluster_id, cell_type")
  }

  # Apply annotations
  annotation_map <- setNames(annotation_df$cell_type, as.character(annotation_df$cluster_id))
  seurat_obj$cell_type <- annotation_map[as.character(seurat_obj$seurat_clusters)]
  seurat_obj$cell_type[is.na(seurat_obj$cell_type)] <- "Unknown"
  seurat_obj$cell_type <- factor(seurat_obj$cell_type)
  seurat_obj$cell_type <- droplevels(seurat_obj$cell_type)

  cat("Cell types:", paste(levels(seurat_obj$cell_type), collapse = ", "), "\n")

  # ---- Visualization ----
  if (scop_available) {
    tryCatch({
      p <- CellDimPlot(seurat_obj, group.by = "cell_type",
                       reduction = "umap", label = TRUE,
                       add_mark = TRUE, mark_type = "hull")
      ggsave(file.path(OUTPUT_DIR, "cell_annotation", "umap_celltype_scop.pdf"),
             p, width = 12, height = 8)
    }, error = function(e) cat("  Note: scop plot failed:", e$message, "\n"))
  }

  umap_celltype <- DimPlot(seurat_obj, reduction = "umap",
                           group.by = "cell_type", label = TRUE) +
    ggtitle("Cell Type Annotation")
  ggsave(file.path(OUTPUT_DIR, "cell_annotation", "umap_celltype.pdf"),
         umap_celltype, width = 10, height = 8)

  umap_split <- DimPlot(seurat_obj, reduction = "umap",
                        group.by = "cell_type", split.by = "group") +
    ggtitle("Cell Types by Group")
  ggsave(file.path(OUTPUT_DIR, "cell_annotation", "umap_celltype_split.pdf"),
         umap_split, width = 15, height = 6)

  save_checkpoint("08_annotation", seurat_obj)
  verify_checkpoint("08_annotation")
  cleanup_old_checkpoints("08_annotation")
}

# =============================================================================
# STEP 9: INTER-GROUP DIFFERENTIAL ANALYSIS
# =============================================================================

if (should_run_step("09_de_analysis", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 9: Inter-group Differential Analysis\n")
  cat("========================================\n")

  cell_types <- unique(seurat_obj$cell_type)
  groups <- unique(seurat_obj$group)

  if (length(groups) < 2) {
    cat("WARNING: Only one group detected. Skipping differential analysis.\n")
  } else {
    deg_results <- list()

    for (ct in cell_types) {
      cat("Processing cell type:", ct, "\n")
      subset_obj <- subset(seurat_obj, subset = cell_type == ct)

      if (ncol(subset_obj) < 10) {
        cat("  Skipped: insufficient cells (", ncol(subset_obj), ")\n")
        next
      }

      Idents(subset_obj) <- "group"
      available_groups <- unique(subset_obj$group)

      if (length(available_groups) < 2) {
        cat("  Skipped: only one group present\n")
        next
      }

      tryCatch({
        deg <- FindMarkers(subset_obj, ident.1 = available_groups[2],
                           ident.2 = available_groups[1],
                           min.pct = DE_MIN_PCT,
                           logfc.threshold = DE_LOGFC_THRESHOLD)
        if (nrow(deg) > 0) {
          deg$gene <- rownames(deg)
          deg$cell_type <- ct
          deg$comparison <- paste(available_groups[2], "vs", available_groups[1], sep = "_")
          deg_results[[ct]] <- deg
          cat("  Found", nrow(deg), "DEGs\n")
        }
      }, error = function(e) {
        cat("  Error:", e$message, "\n")
      })
    }

    if (length(deg_results) > 0) {
      all_deg <- do.call(rbind, deg_results)
      write.csv(all_deg,
                file.path(OUTPUT_DIR, "differential_expression", "deg_by_celltype.csv"),
                row.names = FALSE)

      # ---- Visualization ----
      # scop DEtestPlot if available
      if (scop_available) {
        tryCatch({
          for (ct in names(deg_results)) {
            p <- DEtestPlot(seurat_obj, res = deg_results[[ct]],
                            plot_type = "volcano",
                            DE_threshold = paste0(
                              "avg_log2FC > ", DE_LOGFC_THRESHOLD,
                              " & p_val_adj < 0.05"))
            ggsave(file.path(OUTPUT_DIR, "differential_expression",
                             paste0("volcano_scop_", ct, ".pdf")),
                   p, width = 10, height = 8)
          }
        }, error = function(e) {
          cat("  Note: scop DEtestPlot failed:", e$message, "\n")
        })
      }

      # Custom volcano plots
      pdf(file.path(OUTPUT_DIR, "differential_expression", "volcano_by_celltype.pdf"),
          width = 12, height = 8)
      for (ct in names(deg_results)) {
        p <- plot_volcano(deg_results[[ct]], title = paste("Volcano:", ct))
        print(p)
      }
      dev.off()

      # Multi-group combined volcano plot
      if (requireNamespace("ggnewscale", quietly = TRUE)) {
        plot_multi_volcano(all_deg,
                           save_path = file.path(OUTPUT_DIR, "differential_expression",
                                                 "volcano_multi.pdf"))
      }
    }
  }

  save_checkpoint("09_de_analysis", seurat_obj,
                  additional_data = if(exists("deg_results")) deg_results else NULL)
  verify_checkpoint("09_de_analysis")
  cleanup_old_checkpoints("09_de_analysis")
}

# =============================================================================
# STEP 10: CELL PROPORTION ANALYSIS
# =============================================================================

if (should_run_step("10_cell_proportion", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 10: Cell Proportion Analysis\n")
  cat("========================================\n")

  # scop CellStatPlot if available
  if (scop_available) {
    tryCatch({
      p <- CellStatPlot(seurat_obj, stat.by = "cell_type", group.by = "group",
                        plot_type = "bar", stat_type = "percent", position = "dodge")
      ggsave(file.path(OUTPUT_DIR, "cell_proportion", "proportions_scop.pdf"),
             p, width = 12, height = 8)

      p2 <- CellStatPlot(seurat_obj, stat.by = "cell_type", group.by = "group",
                         plot_type = "bar", stat_type = "percent", position = "stack")
      ggsave(file.path(OUTPUT_DIR, "cell_proportion", "composition_scop.pdf"),
             p2, width = 12, height = 8)
    }, error = function(e) {
      cat("  Note: scop CellStatPlot failed:", e$message, "\n")
    })
  }

  # Custom proportion plots (always generate as fallback)
  plot_cell_proportion(seurat_obj,
                       save_path = file.path(OUTPUT_DIR, "cell_proportion",
                                             "cell_proportions.pdf"))

  save_checkpoint("10_cell_proportion", seurat_obj)
  verify_checkpoint("10_cell_proportion")
  cleanup_old_checkpoints("10_cell_proportion")
}

# =============================================================================
# STEP 11: GENE SET ENRICHMENT ANALYSIS (irGSEA)
# =============================================================================

if (should_run_step("11_gene_set_analysis", latest_checkpoint)) {
  cat("\n========================================\n")
  cat("  STEP 11: Gene Set Enrichment Analysis\n")
  cat("========================================\n")

  if (requireNamespace("irGSEA", quietly = TRUE) ||
      file.exists("单细胞工具算法/irGSEA")) {

    if (!requireNamespace("irGSEA", quietly = TRUE) && file.exists("单细胞工具算法/irGSEA/R")) {
      for (rfile in list.files("单细胞工具算法/irGSEA/R", pattern = "\\.R$", full.names = TRUE)) {
        source(rfile)
      }
    }

    if (exists("irGSEA.score", mode = "function")) {
      cat("Running irGSEA scoring...\n")
      seurat_obj <- irGSEA.score(seurat_obj,
        gene.set = c("GO_BP", "KEGG", "Hallmark"),
        method = c("GSVA", "UCell"),
        kcdf = "Gaussian", min.sz = 5, max.sz = 500)
      cat("irGSEA scoring completed.\n")
    } else {
      cat("irGSEA functions not available. Skipping.\n")
    }
  } else {
    cat("irGSEA not available. Skipping gene set analysis.\n")
  }

  save_checkpoint("11_gene_set_analysis", seurat_obj)
  verify_checkpoint("11_gene_set_analysis")
  cleanup_old_checkpoints("11_gene_set_analysis")
}

# =============================================================================
# STEP 12: FINAL SAVE AND SUMMARY
# =============================================================================

cat("\n========================================\n")
cat("  STEP 12: Final Save and Summary\n")
cat("========================================\n")

saveRDS(seurat_obj, file.path(OUTPUT_DIR, "final_singlecell_analysis.rds"))

# Build summary
summary_rows <- c(
  "Total Cells" = ncol(seurat_obj),
  "Total Genes" = nrow(seurat_obj),
  "Number of Clusters" = length(unique(seurat_obj$seurat_clusters)),
  "Clustering Method" = CLUSTERING_METHOD,
  "Species" = SPECIES,
  "Variable Features" = length(VariableFeatures(seurat_obj))
)

# Add optional fields
if (exists("n_doublets")) {
  summary_rows <- c(summary_rows, "Doublets Removed" = n_doublets)
}
if ("cell_type" %in% colnames(seurat_obj@meta.data)) {
  summary_rows <- c(summary_rows,
                    "Number of Cell Types" = length(unique(seurat_obj$cell_type)))
}

summary_data <- data.frame(
  Metric = names(summary_rows),
  Value = as.character(summary_rows),
  stringsAsFactors = FALSE
)
write.csv(summary_data, file.path(OUTPUT_DIR, "analysis_summary.csv"), row.names = FALSE)
print(summary_data)

cat("\n========================================\n")
cat("  Analysis Complete!\n")
cat("  Final object:", file.path(OUTPUT_DIR, "final_singlecell_analysis.rds"), "\n")
cat("  Summary:", file.path(OUTPUT_DIR, "analysis_summary.csv"), "\n")
cat("========================================\n")

# Cleanup
rm(list = ls(pattern = "^(cluster_markers|deg_results|all_deg|top_markers|sce)$"))
gc()
