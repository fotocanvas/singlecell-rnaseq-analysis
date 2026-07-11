# Checkpoint Manager for Single-cell RNA-seq Analysis Pipeline
# Reusable checkpoint functions for save/load/resume/cleanup

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
CHECKPOINT_DIR <- "results/checkpoints"
STEP_ORDER <- c(
  "01_data_loading",
  "02_qc_filtering",
  "03_doublet_removal",
  "04_normalization",
  "05_scaling_pca",
  "06_clustering",
  "07_markers",
  "08_annotation",
  "09_de_analysis",
  "10_cell_proportion",
  "11_gene_set_analysis"
)

# ---------------------------------------------------------------------------
# Save checkpoint
# ---------------------------------------------------------------------------
save_checkpoint <- function(step_name, seurat_obj, additional_data = NULL) {
  if (!dir.exists(CHECKPOINT_DIR)) {
    dir.create(CHECKPOINT_DIR, recursive = TRUE, showWarnings = FALSE)
  }
  checkpoint_file <- file.path(CHECKPOINT_DIR, paste0("checkpoint_", step_name, ".RData"))

  if (step_name %in% c("01_data_loading", "02_qc_filtering", "03_doublet_removal",
                        "04_normalization", "05_scaling_pca", "06_clustering")) {
    save(seurat_obj, file = checkpoint_file)
  } else if (step_name == "07_markers") {
    if (!is.null(additional_data)) {
      cluster_markers <- additional_data
      save(seurat_obj, cluster_markers, file = checkpoint_file)
    } else {
      save(seurat_obj, file = checkpoint_file)
    }
  } else if (step_name == "09_de_analysis") {
    if (!is.null(additional_data)) {
      deg_results <- additional_data
      save(seurat_obj, deg_results, file = checkpoint_file)
    } else {
      save(seurat_obj, file = checkpoint_file)
    }
  } else {
    save(seurat_obj, file = checkpoint_file)
  }

  message("[CHECKPOINT] Saved: ", checkpoint_file)
}

# ---------------------------------------------------------------------------
# Load checkpoint
# ---------------------------------------------------------------------------
load_checkpoint <- function(step_name) {
  checkpoint_file <- file.path(CHECKPOINT_DIR, paste0("checkpoint_", step_name, ".RData"))
  if (file.exists(checkpoint_file)) {
    message("[CHECKPOINT] Loading: ", checkpoint_file)
    load(checkpoint_file, envir = .GlobalEnv)
    return(TRUE)
  }
  return(FALSE)
}

# ---------------------------------------------------------------------------
# Find latest checkpoint
# ---------------------------------------------------------------------------
find_latest_checkpoint <- function() {
  for (checkpoint in rev(STEP_ORDER)) {
    if (load_checkpoint(checkpoint)) {
      message("[CHECKPOINT] Resuming from: ", checkpoint)
      return(checkpoint)
    }
  }
  message("[CHECKPOINT] No existing checkpoint found. Starting from scratch.")
  return(NULL)
}

# ---------------------------------------------------------------------------
# Cleanup old checkpoints (keep last 2 before current)
# ---------------------------------------------------------------------------
cleanup_old_checkpoints <- function(current_step) {
  current_index <- which(STEP_ORDER == current_step)
  if (length(current_index) == 0 || current_index < 3) {
    return(invisible(NULL))
  }

  steps_to_delete <- STEP_ORDER[1:(current_index - 2)]
  for (step in steps_to_delete) {
    checkpoint_file <- file.path(CHECKPOINT_DIR, paste0("checkpoint_", step, ".RData"))
    if (file.exists(checkpoint_file)) {
      file.remove(checkpoint_file)
      message("[CHECKPOINT] Removed old: ", checkpoint_file)
    }
  }
}

# ---------------------------------------------------------------------------
# Verify checkpoint saved
# ---------------------------------------------------------------------------
verify_checkpoint <- function(step_name) {
  checkpoint_file <- file.path(CHECKPOINT_DIR, paste0("checkpoint_", step_name, ".RData"))
  if (file.exists(checkpoint_file)) {
    message("[CHECKPOINT] Verified: ", checkpoint_file)
    return(TRUE)
  }
  stop("[CHECKPOINT] Failed to save: ", checkpoint_file)
}

# ---------------------------------------------------------------------------
# Check if step should run
# ---------------------------------------------------------------------------
should_run_step <- function(step_name, latest_checkpoint) {
  if (is.null(latest_checkpoint)) {
    return(TRUE)
  }
  step_idx <- which(STEP_ORDER == step_name)
  latest_idx <- which(STEP_ORDER == latest_checkpoint)
  return(step_idx > latest_idx)
}
