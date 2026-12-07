base_dir <- file.path("figures", "figure_03")
source(file.path(base_dir, "R", "utils.R"))
source(file.path(base_dir, "R", "io.R"))
source(file.path(base_dir, "R", "metadata_matching.R"))
source(file.path(base_dir, "R", "analysis_helpers.R"))
source(file.path(base_dir, "config", "paths.R"))

ensure_output_dirs(paths)

# Load two combined state and meta matrices for plotting
combined_inputs <- load_response_prediction_inputs(paths, required = FALSE)
if (is.null(combined_inputs$states) || is.null(combined_inputs$metadata)) {
  stop("Combined single-cell/bulk inputs not found. Run 00_inventory_inputs.R first.", call. = FALSE)
}
combined_match <- match_metadata(combined_inputs$states, combined_inputs$metadata, "combined_response_prediction")

# Extract cd4/8 states names -> extract the proportion matrix
states <- state_columns(combined_match$data)
raw_mat <- as.matrix(combined_match$data[, states, drop = FALSE])
raw_mat[is.na(raw_mat)] <- 0

# Perform PCA and UMAP
pca <- stats::prcomp(raw_mat, center = TRUE, scale. = TRUE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)

set.seed(1)
umap_coords <- if (requireNamespace("uwot", quietly = TRUE)) {
  uwot::umap(
    scale(raw_mat),
    n_neighbors = min(15, nrow(raw_mat) - 1),
    min_dist = 0.15,
    metric = "euclidean",
    n_components = 2,
    ret_model = FALSE,
    verbose = FALSE
  )
} else {
  umap::umap(scale(raw_mat))$layout
}

#### STORE AND SAVE PC AND UMAP ####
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
write_csv_safe(coord_df, file.path(paths$tables_dir, "fig3D_pre_normalization_single_cell_bulk_projection_coordinates.csv"))



#### SETUP & PLOT ####
alpha_col <- function(col, alpha = 0.62) grDevices::adjustcolor(col, alpha.f = alpha)
bulk_shapes <- c(16, 17, 15, 18, 8, 3, 4)
sc_shapes <- c(1, 2, 0, 5, 6, 7, 9)
cohorts <- sort(unique(coord_df$cohort))
shape_map <- setNames(rep(16, length(cohorts)), cohorts)
bulk_cohorts <- cohorts[vapply(cohorts, function(cohort) unique(coord_df$modality[coord_df$cohort == cohort])[1] == "bulk", logical(1))]
sc_cohorts <- setdiff(cohorts, bulk_cohorts)
shape_map[bulk_cohorts] <- rep(bulk_shapes, length.out = length(bulk_cohorts))
shape_map[sc_cohorts] <- rep(sc_shapes, length.out = length(sc_cohorts))
point_pch <- unname(shape_map[coord_df$cohort])

draw_response_projection <- function(kind = c("pca", "umap")) {
  kind <- match.arg(kind)
  if (kind == "pca") {
    x <- coord_df$PC1
    y <- coord_df$PC2
    xlab <- paste0("PC1 (", sprintf("%.1f", 100 * var_explained[1]), "% variance explained)")
    ylab <- paste0("PC2 (", sprintf("%.1f", 100 * var_explained[2]), "% variance explained)")
    main <- "Pre-normalization PCA colored by response"
  } else {
    x <- coord_df$UMAP1
    y <- coord_df$UMAP2
    xlab <- "UMAP1"
    ylab <- "UMAP2"
    main <- "Pre-normalization UMAP colored by response"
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

pdf(file.path(paths$fig5_dir, "sfig3D_pre_normalization_single_cell_bulk_pca_by_response.pdf"), width = 7.5, height = 6.3)
draw_response_projection("pca")
dev.off()
png(file.path(paths$fig5_dir, "sfig3D_pre_normalization_single_cell_bulk_pca_by_response.png"), width = 1700, height = 1450, res = 220)
draw_response_projection("pca")
dev.off()

pdf(file.path(paths$fig5_dir, "fig3D_pre_normalization_single_cell_bulk_umap_by_response.pdf"), width = 7.5, height = 6.3)
draw_response_projection("umap")
dev.off()
png(file.path(paths$fig5_dir, "fig3D_pre_normalization_single_cell_bulk_umap_by_response.png"), width = 1700, height = 1450, res = 220)
draw_response_projection("umap")
dev.off()

message_step(
  "Pre-normalization response-colored PCA/UMAP written. PC1=",
  sprintf("%.1f", 100 * var_explained[1]),
  "%, PC2=",
  sprintf("%.1f", 100 * var_explained[2]),
  "%."
)
