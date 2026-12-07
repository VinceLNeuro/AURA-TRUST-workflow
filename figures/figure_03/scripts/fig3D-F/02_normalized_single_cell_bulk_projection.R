base_dir <- file.path("figures", "figure_03")
source(file.path(base_dir, "R", "utils.R"))
source(file.path(base_dir, "R", "io.R"))
source(file.path(base_dir, "R", "metadata_matching.R"))
source(file.path(base_dir, "R", "analysis_helpers.R"))
source(file.path(base_dir, "config", "paths.R"))

ensure_output_dirs(paths)

combined_inputs <- load_response_prediction_inputs(paths, required = FALSE)
if (is.null(combined_inputs$states) || is.null(combined_inputs$metadata)) {
  stop("Combined single-cell/bulk inputs not found. Run 00_inventory_inputs.R first.", call. = FALSE)
}

combined_match <- match_metadata(combined_inputs$states, combined_inputs$metadata, "combined_response_prediction")
states <- state_columns(combined_match$data)
raw_mat <- as.matrix(combined_match$data[, states, drop = FALSE])
sample_labels <- paste(
  combined_match$metadata$modality,
  combined_match$metadata$cohort,
  combined_match$data$sample_id,
  sep = "::"
)
rownames(raw_mat) <- sample_labels
raw_mat[is.na(raw_mat)] <- 0
raw_mat <- pmax(raw_mat, 0)


#### Closure: converts each sample’s CD4 and CD8 state values into proportions within their own lineage ####
normalize_compartment <- function(mat) {
  out <- mat
  cd4 <- grepl("^CD4_", colnames(out), ignore.case = TRUE)
  cd8 <- grepl("^CD8_", colnames(out), ignore.case = TRUE)
  for (idx in list(cd4, cd8)) {
    if (sum(idx) == 0) next
    denom <- rowSums(out[, idx, drop = FALSE], na.rm = TRUE)
    denom[denom == 0 | is.na(denom)] <- 1
    out[, idx] <- sweep(out[, idx, drop = FALSE], 1, denom, "/")
  }
  out
}

#### AURA ####
residualize_modality <- function(mat, modality) {
  out <- mat
  modality <- factor(modality)
  for (j in seq_len(ncol(mat))) { # For each T-cell state
    x <- mat[, j]
    if (stats::sd(x, na.rm = TRUE) == 0) {
      out[, j] <- 0
      next
    }
    ## linear regression–based correction for modality ##
    fit <- stats::lm(x ~ modality)
    # remove modality mean and add back the overall mean
    out[, j] <- stats::residuals(fit) + mean(x, na.rm = TRUE)
  }
  out
}


#### APPLICATION ####
# closure
comp_mat <- normalize_compartment(raw_mat)
# aura
batch_mat <- residualize_modality(comp_mat, combined_match$metadata$modality)
keep <- apply(batch_mat, 2, stats::sd, na.rm = TRUE) > 0
batch_mat <- batch_mat[, keep, drop = FALSE]

rownames(batch_mat) <- sample_labels
scaled_mat <- scale(batch_mat)
rownames(scaled_mat) <- sample_labels

normalized_df <- data.frame(
  sample_id = combined_match$data$sample_id,
  cohort = combined_match$metadata$cohort,
  modality = combined_match$metadata$modality,
  response = combined_match$metadata$response,
  batch_mat,
  check.names = FALSE
)
write_csv_safe(normalized_df, file.path(paths$processed_dir, "fig3F_normalized_single_cell_bulk_state_matrix_with_metadata.csv"))


#### PCA AND UMAP ####
pca <- stats::prcomp(scaled_mat, center = FALSE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)

set.seed(1)
umap_coords <- if (requireNamespace("uwot", quietly = TRUE)) {
  uwot::umap(
    scaled_mat,
    n_neighbors = min(15, nrow(scaled_mat) - 1),
    min_dist = 0.15,
    metric = "euclidean",
    n_components = 2,
    ret_model = FALSE,
    verbose = FALSE
  )
} else {
  umap::umap(scaled_mat)$layout
}

coord_df <- data.frame(
  sample_id = combined_match$data$sample_id,
  cohort = combined_match$metadata$cohort,
  modality = combined_match$metadata$modality,
  response = combined_match$metadata$response,
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC1_variance_percent = 100 * var_explained[1],
  PC2_variance_percent = 100 * var_explained[2],
  UMAP1 = umap_coords[, 1],
  UMAP2 = umap_coords[, 2],
  stringsAsFactors = FALSE
)
write_csv_safe(coord_df, file.path(paths$tables_dir, "fig3F_normalized_single_cell_bulk_projection_coordinates.csv"))


#### PLOT ####
alpha_col <- function(col, alpha = 0.62) grDevices::adjustcolor(col, alpha.f = alpha)
modality_cols <- c("bulk" = "#047857", "single_cell" = "#DC2626")
point_cols <- alpha_col(modality_cols[coord_df$modality], 0.62)
point_cols[is.na(point_cols)] <- alpha_col("#4B5563", 0.62)

bulk_shapes <- c(16, 17, 15, 18, 8, 3, 4)
sc_shapes <- c(1, 2, 0, 5, 6, 7, 9)
cohorts <- sort(unique(coord_df$cohort))
shape_map <- setNames(rep(16, length(cohorts)), cohorts)
bulk_cohorts <- cohorts[vapply(cohorts, function(cohort) unique(coord_df$modality[coord_df$cohort == cohort])[1] == "bulk", logical(1))]
sc_cohorts <- setdiff(cohorts, bulk_cohorts)
shape_map[bulk_cohorts] <- rep(bulk_shapes, length.out = length(bulk_cohorts))
shape_map[sc_cohorts] <- rep(sc_shapes, length.out = length(sc_cohorts))
point_pch <- unname(shape_map[coord_df$cohort])

draw_projection <- function(kind = c("pca", "umap")) {
  kind <- match.arg(kind)
  if (kind == "pca") {
    x <- coord_df$PC1
    y <- coord_df$PC2
    xlab <- paste0("PC1 (", sprintf("%.1f", 100 * var_explained[1]), "% variance explained)")
    ylab <- paste0("PC2 (", sprintf("%.1f", 100 * var_explained[2]), "% variance explained)")
    main <- "Batch-normalized PCA: single-cell and bulk"
  } else {
    x <- coord_df$UMAP1
    y <- coord_df$UMAP2
    xlab <- "UMAP1"
    ylab <- "UMAP2"
    main <- "Batch-normalized UMAP: single-cell and bulk"
  }
  plot(x, y, col = point_cols, pch = point_pch, xlab = xlab, ylab = ylab, main = main)
  legend("topright", legend = c("bulk", "single-cell"),
         col = alpha_col(c(modality_cols["bulk"], modality_cols["single_cell"]), 0.62),
         pch = 19, bty = "n", title = "Modality")
  legend("bottomright", legend = names(shape_map), pch = unname(shape_map),
         col = alpha_col("#374151", 0.75), bty = "n", title = "Cohort shape", cex = 0.8)
}

draw_response_projection <- function(kind = c("pca", "umap")) {
  kind <- match.arg(kind)
  if (kind == "pca") {
    x <- coord_df$PC1
    y <- coord_df$PC2
    xlab <- paste0("PC1 (", sprintf("%.1f", 100 * var_explained[1]), "% variance explained)")
    ylab <- paste0("PC2 (", sprintf("%.1f", 100 * var_explained[2]), "% variance explained)")
    main <- "Batch-normalized PCA colored by response"
  } else {
    x <- coord_df$UMAP1
    y <- coord_df$UMAP2
    xlab <- "UMAP1"
    ylab <- "UMAP2"
    main <- "Batch-normalized UMAP colored by response"
  }
  response_binary <- binary_response(coord_df$response)
  response_cols <- ifelse(response_binary == 1, "#2563EB", "#D97706")
  response_cols[is.na(response_binary)] <- "#9CA3AF"
  response_cols <- alpha_col(response_cols, 0.62)
  plot(x, y, col = response_cols, pch = point_pch, xlab = xlab, ylab = ylab, main = main)
  legend("topright", legend = c("Responder", "Non-responder"),
         col = alpha_col(c("#2563EB", "#D97706"), 0.62),
         pch = 19, bty = "n", title = "Response")
  legend("bottomright", legend = names(shape_map), pch = unname(shape_map),
         col = alpha_col("#374151", 0.75), bty = "n", title = "Cohort shape", cex = 0.8)
}

draw_heatmap <- function() {
  row_order <- stats::hclust(stats::dist(scaled_mat), method = "average")$order
  col_order <- stats::hclust(stats::dist(t(scaled_mat)), method = "average")$order
  plot_mat <- scaled_mat[row_order, col_order, drop = FALSE]
  row_labels <- rownames(plot_mat)
  row_cols <- point_cols[row_order]
  row_pch <- point_pch[row_order]

  zlim <- stats::quantile(abs(plot_mat), 0.98, na.rm = TRUE)
  if (!is.finite(zlim) || zlim == 0) zlim <- max(abs(plot_mat), na.rm = TRUE)
  if (!is.finite(zlim) || zlim == 0) zlim <- 1
  clipped <- pmax(pmin(plot_mat, zlim), -zlim)
  pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)

  layout(matrix(c(1, 2, 3, 3), nrow = 2, byrow = TRUE), widths = c(4.8, 2.7), heights = c(9, 1.4))

  op <- par(mar = c(8, 4, 3, 1))
  image(
    seq_len(ncol(clipped)),
    seq_len(nrow(clipped)),
    t(clipped[nrow(clipped):1, , drop = FALSE]),
    col = pal,
    breaks = seq(-zlim, zlim, length.out = length(pal) + 1),
    axes = FALSE,
    xlab = "",
    ylab = "",
    main = "Batch-normalized CD4/CD8 composition"
  )
  axis(1, at = seq_len(ncol(clipped)), labels = colnames(clipped), las = 2, cex.axis = 0.65)
  par(op)

  op <- par(mar = c(8, 0, 3, 1))
  plot(NA, xlim = c(0, 1), ylim = c(1, nrow(clipped)), axes = FALSE, xlab = "", ylab = "")
  display_y <- nrow(clipped):1
  points(rep(0.05, nrow(clipped)), display_y, pch = row_pch, col = row_cols, cex = 0.42)
  text(rep(0.10, nrow(clipped)), display_y, labels = row_labels, adj = 0, col = row_cols, cex = 0.18)
  par(op)

  op <- par(mar = c(0.5, 4, 0.5, 1))
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
  legend("left", legend = c("bulk", "single-cell"),
         col = alpha_col(c(modality_cols["bulk"], modality_cols["single_cell"]), 0.62),
         pch = 19, bty = "n", title = "Modality", horiz = TRUE, cex = 0.8)
  legend("right", legend = names(shape_map), pch = unname(shape_map),
         col = alpha_col("#374151", 0.75), bty = "n", title = "Cohort shape", horiz = TRUE, cex = 0.65)
  par(op)
}

pdf(file.path(paths$fig5_dir, "normalized_single_cell_bulk_pca.pdf"), width = 7.5, height = 6.3)
draw_projection("pca")
dev.off()
# png(file.path(paths$fig5_dir, "normalized_single_cell_bulk_pca.png"), width = 1700, height = 1450, res = 220)
# draw_projection("pca")
# dev.off()

pdf(file.path(paths$fig5_dir, "normalized_single_cell_bulk_umap.pdf"), width = 7.5, height = 6.3)
draw_projection("umap")
dev.off()
# png(file.path(paths$fig5_dir, "normalized_single_cell_bulk_umap.png"), width = 1700, height = 1450, res = 220)
# draw_projection("umap")
# dev.off()

pdf(file.path(paths$fig5_dir, "sfig3E_normalized_single_cell_bulk_pca_by_response.pdf"), width = 7.5, height = 6.3)
draw_response_projection("pca")
dev.off()
png(file.path(paths$fig5_dir, "sfig3E_normalized_single_cell_bulk_pca_by_response.png"), width = 1700, height = 1450, res = 220)
draw_response_projection("pca")
dev.off()

pdf(file.path(paths$fig5_dir, "fig3F_normalized_single_cell_bulk_umap_by_response.pdf"), width = 7.5, height = 6.3)
draw_response_projection("umap")
dev.off()
png(file.path(paths$fig5_dir, "fig3F_normalized_single_cell_bulk_umap_by_response.png"), width = 1700, height = 1450, res = 220)
draw_response_projection("umap")
dev.off()

# pdf(file.path(paths$fig5_dir, "normalized_single_cell_bulk_state_heatmap_annotated.pdf"), width = 14, height = 16)
# draw_heatmap()
# dev.off()
# png(file.path(paths$fig5_dir, "normalized_single_cell_bulk_state_heatmap_annotated.png"), width = 3000, height = 3600, res = 260)
# draw_heatmap()
# dev.off()

message_step(
  "Normalized Figure 5 outputs written. Normalization: within-CD4/CD8 composition plus feature-wise modality residualization. PC1=",
  sprintf("%.1f", 100 * var_explained[1]),
  "%, PC2=",
  sprintf("%.1f", 100 * var_explained[2]),
  "%."
)
