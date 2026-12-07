cohort_similarity <- function(workflow_root) {
  
  # 1. CRC directories, relative to AURA-TRUST-workflow.
  fig3_output <- file.path(workflow_root, "figures", "figure_03", "output")
  
  projection_dir <- file.path(fig3_output, "projection", "processed")
  previous_bulk_dir <- file.path(fig3_output, "bulk", "harmonized_previous_bulk")
  public_bulk_dir <- file.path(fig3_output, "bulk", "harmonized")
  single_cell_dir <- file.path(
    workflow_root, "figures", "prepare_cd8_cohorts", "harmonized_single_cell_mapping"
  )
  
  # Read one CSV and standardize its column names as in the original script.
  read_input <- function(directory, filename) {
    data <- read.csv(file.path(directory, filename), check.names = FALSE)
    names(data) <- gsub("[^a-z0-9]+", "_", tolower(names(data)))
    data
  }
  
  # 2. Use the Figure 3 inventory to identify samples and the 14 CD8 states.
  metadata <- read_input(projection_dir, "response_prediction_metadata.csv")
  state_table <- read_input(projection_dir, "response_prediction_state_matrix.csv")
  states <- grep("^cd8_", names(state_table), value = TRUE)
  stopifnot(length(states) == 14)
  
  
  previous <- c("17_169", "Aust", "Gide", "Riaz")
  single_cell <- c("Liu", "Yost", "17169-sc", "VIG", "Sade", "Huuhtanen")
  public <- c("IMvigor210", "GSE135222", "GSE176307", "GSE202069")
  
  # 3. Build one sample-by-CD8-state matrix per cohort.
  profiles <- list()
  for (cohort in c(previous, single_cell, public)) {
    if (cohort %in% previous) {
      data <- read_input(previous_bulk_dir,
                         paste0(cohort, "_deconv_harmonized_percent.csv"))
      
      # Select the historical bulk samples in the same order as the inventory.
      ids <- metadata$sample_id[metadata$cohort == cohort]
      index <- match(ids, paste(cohort, data$sid, sep = "::"))
      stopifnot(length(ids) > 0, !anyNA(index))
      data <- data[index, , drop = FALSE]
      
    } else if (cohort %in% single_cell) {
      # The cohort is called "17169-sc"; its filename starts with "17169_sc".
      stem <- gsub("-", "_", cohort)
      data <- read_input(single_cell_dir,
                         paste0(stem, "_CD8_baseline_proportions.csv"))
      
    } else {
      data <- read_input(public_bulk_dir,
                         paste0(cohort, "_CD8_state_proportions.csv"))
      
      if (cohort == "IMvigor210") {
        clinical <- read_input(public_bulk_dir, "IMvigor210_metadata.csv")
        data <- data[data$sample_id %in% clinical$sample_id, , drop = FALSE]
      }
    }
    
    stopifnot(nrow(data) > 0, all(states %in% names(data)))
    profile <- as.matrix(data[, states, drop = FALSE])
    profile[!is.finite(profile) | profile < 0] <- 0
    profiles[[cohort]] <- profile
  }
  

  cohorts <- sort(names(profiles))
  sample_groups <- rep(cohorts, vapply(profiles[cohorts], nrow, integer(1)))
  sample_cor <- suppressWarnings(cor(t(do.call(rbind, profiles[cohorts])), method = "spearman"))
  rho <- outer(cohorts, cohorts, Vectorize(function(i, j) {
    if (i == j) return(1)
    values <- sample_cor[sample_groups == i, sample_groups == j, drop = FALSE]
    median(values[is.finite(values)])
  }))
  dimnames(rho) <- list(cohorts, cohorts)
  list(rho = rho, single_cell = single_cell)
}

#### RUN ####

out_dir <- file.path("figures", "figure_03", "output", "projection")

# Compute and save the 14-by-14 matrix underlying the heatmap.
similarity <- cohort_similarity(".")
stopifnot(identical(dim(similarity$rho), c(14L, 14L)))

write.csv(
  similarity$rho,
  file.path(out_dir, "tables", "fig3E_cohort_cd8_composition_similarity.csv"),
  row.names = TRUE
)


#### PLOT ####

heatmap_panel <- function(data) {
  rho <- data$rho
  reference_order <- c("GSE176307", "IMvigor210", "Gide", "17_169", "Aust", "Riaz",
                       "Sade", "Huuhtanen", "VIG", "17169-sc", "Liu", "Yost",
                       "GSE135222", "GSE202069")
  display <- setNames(c("GSE176307", "Mariathasan et al.", "Gide", "Davar et al. (bulk)",
                        "Lee et al. (bulk)", "Riaz", "Sade-Feldman et al.", "Huuhtanen",
                        "Cillo et al.", "Davar et al. (single-cell)", "Liu", "Yost",
                        "GSE135222", "GSE202069"), reference_order)
  cluster_rho <- rho
  cluster_rho[!is.finite(cluster_rho)] <- 0
  tree <- as.dendrogram(hclust(as.dist(1 - cluster_rho), method = "average"))
  tree <- reorder(tree, match(rownames(rho), reference_order), agglo.FUN = min)
  cohorts <- labels(tree)
  values <- rho[cohorts, cohorts]
  n <- length(cohorts)
  palette <- colorRampPalette(c("#3B70B2", "#F7F7F7", "#C74343"))(101)
  groups <- list(
    "Treatment regimen" = c("Anti-PD-1" = "#4E79A7", "Anti-PD-L1" = "#59A14F",
                            "TLR9 agonist + anti-PD-1" = "#F28E2B", "Anti-PD-1 + chemotherapy" = "#E15759",
                            "Anti-PD-1 +/- anti-CTLA-4" = "#B07AA1", "Anti-PD-1 + anti-LAG-3" = "#76B7B2",
                            "Anti-PD-1 +/- anti-LAG-3" = "#EDC948", "Anti-PD-1/PD-L1" = "#9C755F",
                            "Partially reported anti-PD-1" = "#79706E"),
    "Cancer type" = c(Melanoma = "#6A3D9A", NSCLC = "#1F78B4",
                      "Basal cell carcinoma" = "#E6AB02", "Urothelial carcinoma" = "#A6761D",
                      "Hepatocellular carcinoma" = "#33A02C"),
    "Resolution" = c("Bulk RNA-seq" = "#00865A", "Single-cell RNA-seq" = "#D62728")
  )
  treatment <- setNames(names(groups[[1]])[c(8, 2, 5, 3, 1, 1, 5, 6, 7, 3, 4, 1, 8, 9)],
                        reference_order)
  cancer <- setNames(names(groups[[2]])[c(4, 4, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 2, 5)],
                     reference_order)
  resolution <- ifelse(cohorts %in% data$single_cell, "Single-cell RNA-seq", "Bulk RNA-seq")
  strips <- list(treatment[cohorts], cancer[cohorts], resolution)
  
  
  # 1. Keep the same cohort order on both axes.
  # pheatmap applies the tree order to the columns itself, so give it
  # columns in the original clustering input order to avoid reordering twice.
  column_tree <- as.hclust(tree)
  stopifnot(identical(as.character(cohorts),
                      as.character(column_tree$labels[column_tree$order])))
  
  plot_values <- values[cohorts, column_tree$labels, drop = FALSE]
  
  # 2. Build the three annotation strips, with one row per cohort.
  # The existing strips are already in displayed cohort order.
  annotations <- as.data.frame(strips, stringsAsFactors = FALSE)
  names(annotations) <- names(groups)
  rownames(annotations) <- cohorts
  
  # 3. Print each correlation to two decimal places. Leave missing tiles blank.
  tile_labels <- matrix("", nrow = nrow(plot_values), ncol = ncol(plot_values))
  valid <- is.finite(plot_values)
  tile_labels[valid] <- sprintf("%.2f", plot_values[valid])
  plot_values[!valid] <- NA_real_
  
  # 4. Draw and save panel E.
  pheatmap::pheatmap(
    plot_values,
    main = "E. Cohort composition similarity",
    scale = "none",
    cluster_rows = FALSE,
    cluster_cols = column_tree,
    labels_row = unname(display[rownames(plot_values)]),
    labels_col = unname(display[colnames(plot_values)]),
    annotation_col = annotations,
    annotation_colors = groups,
    color = palette,
    breaks = seq(-1, 1, length.out = length(palette) + 1),
    legend_breaks = seq(-1, 1, 0.5),
    display_numbers = tile_labels,
    fontsize_number = 7,
    border_color = "white",
    na_col = "black",
    filename = "figures/figure_03/output/Fig3E.png",
    width = 10,
    height = 8
  )
}

heatmap_panel(similarity)


