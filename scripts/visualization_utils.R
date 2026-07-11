# Visualization Utilities for Single-cell RNA-seq Analysis
# Reusable plotting functions: scop wrappers + custom ggplot2 implementations

# =============================================================================
# SCOP AVAILABILITY CHECK
# =============================================================================
is_scop_available <- function() {
  requireNamespace("scop", quietly = TRUE)
}

# =============================================================================
# 1. Enhanced UMAP with ggunchull contours and ggrepel labels
# =============================================================================
plot_umap_enhanced <- function(seurat_obj, group_by = "cell_type",
                                label_by = "cell_type",
                                cols = NULL,
                                pt_size = 0.2,
                                label_size = 6,
                                delta = 0.25,
                                save_path = NULL,
                                width = 10, height = 10) {
  if (!requireNamespace("ggunchull", quietly = TRUE)) {
    message("Package 'ggunchull' not available. Falling back to standard DimPlot.")
    p <- Seurat::DimPlot(seurat_obj, group.by = group_by, label = TRUE) +
      ggtitle(paste("UMAP by", group_by))
    if (!is.null(save_path)) ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
    return(p)
  }
  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    stop("Package 'ggrepel' is required for enhanced UMAP plots.")
  }

  meta <- cbind(seurat_obj@meta.data, seurat_obj@reductions$umap@cell.embeddings)

  if (is.null(cols)) {
    n_groups <- length(unique(meta[[group_by]]))
    cols <- rainbow(n_groups)
    names(cols) <- unique(meta[[group_by]])
  }

  label_med <- meta %>%
    dplyr::group_by(!!dplyr::sym(label_by)) %>%
    dplyr::summarise(UMAP_1 = median(UMAP_1) - 1, UMAP_2 = median(UMAP_2) - 1)

  p <- ggplot(meta, aes(x = UMAP_1, y = UMAP_2)) +
    ggunchull::stat_unchull(aes(fill = !!dplyr::sym(label_by),
                                color = !!dplyr::sym(label_by)),
                            alpha = 0.05, size = 1, lty = 2,
                            delta = delta, show.legend = FALSE) +
    geom_point(aes(color = !!dplyr::sym(group_by)),
               size = pt_size, show.legend = FALSE) +
    scale_x_continuous(breaks = NULL) +
    scale_y_continuous(breaks = NULL) +
    scale_color_manual(values = cols) +
    scale_fill_manual(values = cols) +
    ggrepel::geom_text_repel(
      aes(label = !!dplyr::sym(label_by), color = !!dplyr::sym(label_by)),
      fontface = "bold", data = label_med,
      show.legend = FALSE, size = label_size
    ) +
    theme(aspect.ratio = 1,
          panel.background = element_blank(),
          panel.grid = element_blank(),
          axis.line = element_line(arrow = arrow(type = "closed")),
          axis.title = element_text(hjust = 0.05, size = 12))

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 2. scop CellDimPlot wrapper (UMAP/tSNE)
# =============================================================================
plot_scop_dimplot <- function(seurat_obj, group_by = "seurat_clusters",
                               reduction = NULL,
                               add_mark = TRUE, mark_type = "hull",
                               label = TRUE,
                               palette = "Chinese",
                               save_path = NULL,
                               width = 10, height = 8) {
  if (!is_scop_available()) {
    message("scop not available. Use plot_umap_enhanced() or DimPlot() instead.")
    return(NULL)
  }

  p <- scop::CellDimPlot(
    srt = seurat_obj,
    group.by = group_by,
    reduction = reduction,
    label = label,
    add_mark = add_mark,
    mark_type = mark_type,
    palette = palette,
    theme_use = "theme_scop"
  )

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 3. Marker gene dot plot with scop-style aesthetics
# =============================================================================
plot_marker_dotplot <- function(seurat_obj, features, group_by = "seurat_clusters",
                                 color_palette = "RdBu",
                                 save_path = NULL,
                                 width = 20, height = 10) {
  if (color_palette == "RdBu") {
    color_scale <- scale_color_gradientn(
      colors = rev(RColorBrewer::brewer.pal(7, "RdBu")),
      guide = guide_colorbar(title = "Mean expression",
                             barwidth = 0.8, barheight = 4)
    )
  } else if (color_palette == "blue-white-red") {
    color_scale <- scale_color_gradientn(
      colors = c("#2166ac", "#f7f7f7", "#b2182b"),
      guide = guide_colorbar(title = "Mean expression")
    )
  } else {
    color_scale <- scale_color_gradientn(
      colors = color_palette,
      guide = guide_colorbar(title = "Mean expression")
    )
  }

  p <- Seurat::DotPlot(seurat_obj, features = features, group.by = group_by) +
    color_scale +
    scale_size_continuous(
      range = c(0, 5),
      breaks = c(25, 50, 75, 100),
      labels = c("25", "50", "75", "100")
    ) +
    guides(size = guide_legend(
      title = "Fraction of cells (%)",
      override.aes = list(shape = 21, colour = "black",
                          fill = NA, stroke = 0.5)
    )) +
    theme_bw() +
    theme(
      strip.background = element_blank(),
      strip.text = element_blank(),
      panel.spacing = unit(0.1, "lines"),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
      panel.grid.major = element_line(color = "grey95", linewidth = 0.2),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                 face = "italic"),
      axis.text.y = element_text(size = 12, color = "black"),
      axis.title = element_blank(),
      plot.margin = margin(10, 10, 10, 10)
    )

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 4. scop GroupHeatmap wrapper
# =============================================================================
plot_scop_heatmap <- function(seurat_obj, features,
                               group_by = "cell_type",
                               exp_method = "zscore",
                               heatmap_palette = "RdBu",
                               save_path = NULL,
                               width = 16, height = 10) {
  if (!is_scop_available()) {
    message("scop not available. Use plot_marker_heatmap() instead.")
    return(NULL)
  }

  result <- scop::GroupHeatmap(
    srt = seurat_obj,
    features = features,
    group.by = group_by,
    exp_method = exp_method,
    heatmap_palette = heatmap_palette
  )

  if (!is.null(save_path)) {
    pdf(save_path, width = width, height = height)
    draw(result$plot, heatmap_legend_side = "right",
         annotation_legend_side = "right")
    dev.off()
  }
  return(result)
}

# =============================================================================
# 5. Marker gene heatmap with ComplexHeatmap (scop-style fallback)
# =============================================================================
plot_marker_heatmap <- function(seurat_obj, features, group_by = "cell_type",
                                 cell_type_colors = NULL,
                                 save_path = NULL,
                                 width = 16, height = 10) {
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop("Package 'ComplexHeatmap' is required for heatmaps.")
  }
  if (!requireNamespace("circlize", quietly = TRUE)) {
    stop("Package 'circlize' is required for heatmaps.")
  }

  Idents(seurat_obj) <- group_by
  avg_exp <- Seurat::AverageExpression(seurat_obj, features = features,
                                        group.by = group_by)
  avg_exp_matrix <- as.matrix(avg_exp$RNA)
  avg_exp_scaled <- t(scale(t(avg_exp_matrix)))

  cell_types <- colnames(avg_exp_scaled)
  if (is.null(cell_type_colors)) {
    cell_type_colors <- rainbow(length(cell_types))
    names(cell_type_colors) <- cell_types
  }

  col_annotation <- ComplexHeatmap::HeatmapAnnotation(
    Celltype = cell_types,
    col = list(Celltype = cell_type_colors),
    annotation_name_gp = grid::gpar(fontsize = 10)
  )

  ht <- ComplexHeatmap::Heatmap(
    avg_exp_scaled,
    name = "Z-score",
    col = circlize::colorRamp2(c(-2, 0, 2),
                                c("#0080BB", "white", "#f46d43")),
    row_names_gp = grid::gpar(fontsize = 12),
    row_names_side = "left",
    show_row_dend = TRUE,
    row_dend_width = grid::unit(2, "cm"),
    row_gap = grid::unit(2, "mm"),
    column_names_gp = grid::gpar(fontsize = 12),
    column_names_rot = 45,
    show_column_dend = FALSE,
    column_gap = grid::unit(1, "mm"),
    top_annotation = col_annotation,
    cluster_rows = TRUE,
    cluster_columns = FALSE,
    show_heatmap_legend = TRUE,
    heatmap_legend_param = list(
      title = "Z-score",
      title_gp = grid::gpar(fontsize = 14),
      labels_gp = grid::gpar(fontsize = 12),
      legend_height = grid::unit(5, "cm")
    ),
    rect_gp = grid::gpar(col = "white", lwd = 0.8),
    width = grid::unit(14, "cm"),
    height = grid::unit(12, "cm")
  )

  if (!is.null(save_path)) {
    pdf(save_path, width = width, height = height)
    draw(ht, heatmap_legend_side = "right",
         annotation_legend_side = "right")
    dev.off()
  }
  return(ht)
}

# =============================================================================
# 6. scop DEtestPlot wrapper (volcano)
# =============================================================================
plot_scop_volcano <- function(seurat_obj, deg_data,
                               plot_type = "volcano",
                               logfc_threshold = 0.5,
                               padj_threshold = 0.05,
                               n_label = 5,
                               save_path = NULL,
                               width = 10, height = 8) {
  if (!is_scop_available()) {
    message("scop not available. Use plot_volcano() instead.")
    return(NULL)
  }

  de_expr <- paste0("avg_log2FC > ", logfc_threshold,
                    " & p_val_adj < ", padj_threshold)

  p <- scop::DEtestPlot(
    srt = seurat_obj,
    res = deg_data,
    plot_type = plot_type,
    DE_threshold = de_expr,
    nlabel = n_label,
    pt.size = 1,
    theme_use = "theme_scop"
  )

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 7. Single volcano plot (scop DEtestPlot style fallback)
# =============================================================================
plot_volcano <- function(deg_data, title = "Volcano Plot",
                          logfc_threshold = 0.5, padj_threshold = 0.05,
                          n_label = 5,
                          save_path = NULL,
                          width = 12, height = 8) {
  deg_data$significance <- dplyr::case_when(
    deg_data$avg_log2FC > logfc_threshold &
      deg_data$p_val_adj < padj_threshold ~ "Up",
    deg_data$avg_log2FC < -logfc_threshold &
      deg_data$p_val_adj < padj_threshold ~ "Down",
    TRUE ~ "NS"
  )

  top_genes <- deg_data %>%
    dplyr::filter(significance %in% c("Up", "Down")) %>%
    dplyr::group_by(significance) %>%
    dplyr::slice_min(order_by = p_val_adj, n = n_label) %>%
    dplyr::ungroup()

  p <- ggplot(deg_data, aes(x = avg_log2FC, y = -log10(p_val_adj))) +
    geom_point(aes(color = significance), alpha = 0.6, size = 1) +
    scale_color_manual(values = c("Up" = "#f46d43", "Down" = "#0080BB",
                                  "NS" = "#bdbdbd")) +
    ggrepel::geom_text_repel(data = top_genes, aes(label = gene),
                             size = 3, max.overlaps = 10) +
    geom_vline(xintercept = c(-logfc_threshold, logfc_threshold),
               linetype = "dashed", alpha = 0.5) +
    geom_hline(yintercept = -log10(padj_threshold),
               linetype = "dashed", alpha = 0.5) +
    labs(title = title, x = "Log2 Fold Change",
         y = "-Log10 Adjusted P-value") +
    theme_bw() +
    theme(panel.grid = element_blank())

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 8. Multi-group combined volcano plot
# =============================================================================
plot_multi_volcano <- function(all_deg,
                                logfc_threshold = 0.5, padj_threshold = 0.05,
                                n_label = 5,
                                save_path = NULL,
                                width = 15, height = 8) {
  if (!requireNamespace("ggnewscale", quietly = TRUE)) {
    stop("Package 'ggnewscale' is required for multi-group volcano plots.")
  }

  all_deg <- all_deg %>%
    dplyr::mutate(direction = dplyr::case_when(
      avg_log2FC > logfc_threshold & p_val_adj < padj_threshold ~ "Up",
      avg_log2FC < -logfc_threshold & p_val_adj < padj_threshold ~ "Down",
      TRUE ~ "Ns"
    ))

  cell_type_levels <- sort(unique(all_deg$cell_type))
  all_deg$cell_type <- factor(all_deg$cell_type, levels = cell_type_levels)

  set.seed(123)
  all_deg <- all_deg %>%
    dplyr::mutate(jittered_group = jitter(as.numeric(cell_type), amount = 0.4))

  top_genes <- all_deg %>%
    dplyr::filter(direction %in% c("Up", "Down")) %>%
    dplyr::group_by(cell_type, direction) %>%
    dplyr::slice_max(order_by = abs(avg_log2FC), n = n_label,
                     with_ties = FALSE) %>%
    dplyr::ungroup() %>%
    stats::na.omit()

  top_genes <- top_genes %>%
    dplyr::mutate(cell_type = factor(cell_type, levels = cell_type_levels)) %>%
    dplyr::left_join(
      all_deg %>% dplyr::select(cell_type, gene, jittered_group),
      by = c("cell_type", "gene")
    )

  cell_type_colors <- rainbow(length(cell_type_levels))
  names(cell_type_colors) <- cell_type_levels

  p <- ggplot(data = all_deg) +
    geom_jitter(
      data = all_deg %>% dplyr::filter(direction == "Ns"),
      aes(x = jittered_group, y = avg_log2FC,
          color = direction, size = abs(avg_log2FC),
          alpha = abs(avg_log2FC)),
      width = 0, shape = 16
    ) +
    geom_jitter(
      data = all_deg %>% dplyr::filter(direction != "Ns"),
      aes(x = jittered_group, y = avg_log2FC,
          color = direction, size = abs(avg_log2FC),
          alpha = abs(avg_log2FC)),
      width = 0, shape = 16
    ) +
    geom_tile(
      aes(x = as.numeric(cell_type), y = 0, fill = cell_type),
      height = 1.5, alpha = 0.6
    ) +
    geom_text(
      data = all_deg %>% dplyr::select(cell_type) %>% dplyr::distinct(),
      aes(x = as.numeric(cell_type), y = 0, label = cell_type),
      size = 3.5
    ) +
    scale_fill_manual(values = cell_type_colors, name = "Cell Type") +
    ggnewscale::new_scale_fill() +
    geom_jitter(
      data = top_genes,
      aes(x = jittered_group, y = avg_log2FC,
          size = abs(avg_log2FC), fill = direction),
      width = 0, shape = 21, stroke = 1.2, color = "black", alpha = 0.8
    ) +
    ggrepel::geom_text_repel(
      data = top_genes,
      aes(x = jittered_group, y = avg_log2FC, label = gene),
      box.padding = grid::unit(0.4, "lines"),
      point.padding = grid::unit(0.2, "lines"),
      segment.color = "black", force = 1.5, max.overlaps = Inf
    ) +
    geom_hline(yintercept = c(-logfc_threshold, logfc_threshold)) +
    scale_size(range = c(0.2, 5)) +
    scale_alpha(range = c(0.05, 0.6)) +
    scale_color_manual(values = c("Up" = "#f46d43", "Ns" = "#bdbdbd",
                                  "Down" = "#0080BB")) +
    scale_fill_manual(values = c("Up" = "#f46d43", "Down" = "#0080BB"),
                      guide = "none") +
    scale_x_continuous(breaks = 1:length(cell_type_levels),
                       labels = cell_type_levels) +
    labs(x = "Cell Type", y = "log2 Fold Change",
         title = "Differential Gene Expression by Cell Type") +
    theme_bw() +
    theme(
      axis.text = element_text(color = "#000000", size = 10),
      axis.title = element_text(color = "#000000", size = 12),
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank(),
      legend.background = element_rect(color = "#969696")
    )

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 9. scop CellStatPlot wrapper (proportions)
# =============================================================================
plot_scop_proportion <- function(seurat_obj,
                                  stat_by = "cell_type",
                                  group_by = "group",
                                  plot_type = "bar",
                                  stat_type = "percent",
                                  position = "dodge",
                                  save_path = NULL,
                                  width = 12, height = 8) {
  if (!is_scop_available()) {
    message("scop not available. Use plot_cell_proportion() instead.")
    return(NULL)
  }

  p <- scop::CellStatPlot(
    srt = seurat_obj,
    stat.by = stat_by,
    group.by = group_by,
    plot_type = plot_type,
    stat_type = stat_type,
    position = position,
    theme_use = "theme_scop"
  )

  if (!is.null(save_path)) {
    ggsave(save_path, plot = p, width = width, height = height, dpi = 300)
  }
  return(p)
}

# =============================================================================
# 10. Cell proportion plots (custom ggplot2 fallback)
# =============================================================================
plot_cell_proportion <- function(seurat_obj,
                                  save_path = NULL,
                                  width = 20, height = 12) {
  cell_props_sample <- seurat_obj@meta.data %>%
    dplyr::group_by(sample, cell_type) %>%
    dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(sample) %>%
    dplyr::mutate(proportion = count / sum(count))

  cell_props_group <- seurat_obj@meta.data %>%
    dplyr::group_by(group, cell_type) %>%
    dplyr::summarise(count = dplyr::n(), .groups = "drop") %>%
    dplyr::group_by(group) %>%
    dplyr::mutate(proportion = count / sum(count))

  p1 <- ggplot(cell_props_sample,
               aes(x = cell_type, y = proportion, fill = sample)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Cell Type Proportions by Sample")

  p2 <- ggplot(cell_props_group,
               aes(x = cell_type, y = proportion, fill = group)) +
    geom_bar(stat = "identity", position = "dodge") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = "Cell Type Proportions by Group")

  p3 <- ggplot(cell_props_sample,
               aes(x = sample, y = proportion, fill = cell_type)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_minimal() +
    labs(title = "Sample Composition")

  p4 <- ggplot(cell_props_group,
               aes(x = group, y = proportion, fill = cell_type)) +
    geom_bar(stat = "identity", position = "stack") +
    theme_minimal() +
    labs(title = "Group Composition")

  combined <- (p1 | p2) / (p3 | p4)

  if (!is.null(save_path)) {
    ggsave(save_path, plot = combined, width = width, height = height, dpi = 300)
  }
  return(combined)
}
