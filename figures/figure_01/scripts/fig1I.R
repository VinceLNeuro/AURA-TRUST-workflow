# CD8 atlas-state composition in Liu and Yost patients
#
# Purpose: Plot one CD8 state profile per patient, the median patient profile
# in each cohort, and the composition of the pooled reference atlas.

library(grid)

# 1. Input paths and figure settings -----------------------------------------

output_dir <- file.path("figures", "figure_01", "output")

liu_file <- file.path(output_dir, "Liu_CD8_KNN_Mapped.rds")
yost_file <- file.path(output_dir, "Yost_CD8_Mapped_Final.rds")
atlas_file <- file.path("figures", "data", "reference", "CD8.rds")

## out
figure_file <- file.path(output_dir, "fig1I_CD8_state_proportions.png")
patient_table_file <- file.path(
  output_dir, "liu_yost_cd8_state_proportions_all_patients_long.csv"
)
atlas_table_file <- file.path(output_dir, "cd8_atlas_state_proportions.csv")


# Preserve the x-axis order
states <- c(
  "CD8_c0_t-Teff",       "CD8_c1_Tex",
  "CD8_c2_Teff",         "CD8_c3_Tn",
  "CD8_c4_Tstr",         "CD8_c5_Tisg",
  "CD8_c6_Tcm",          "CD8_c7_p-Tex",
  "CD8_c8_Teff_KLRG1",   "CD8_c9_Tsen",
  "CD8_c10_Teff_CD244",  "CD8_c11_Teff_SEMA4A",
  "CD8_c12_Trm",         "CD8_c13_Tn_TCF7",
  "Unassigned"
)
colours <- c(Liu = "#003D73", Yost = "#39D7D0", Atlas = "#D92122")
width_px <- 2072
height_px <- 1359
resolution_dpi <- 300


# 2. Read and validate the cell metadata -------------------------------------

# Read one Seurat RDS at path and return its cell-level metadata data frame.
#   columns lists the fields the caller needs. 
#   Stop for an absent file, an empty metadata table, or missing fields.
read_cell_metadata <- function(path, columns) {
  if (!file.exists(path)) {
    stop("Missing input: ", path, ". Run from the AURA-TRUST-workflow root.")
  }
  metadata <- attr(readRDS(path), "meta.data", exact = TRUE)
  if (!is.data.frame(metadata) || nrow(metadata) == 0) {
    stop("Expected a nonempty Seurat metadata table in ", path)
  }
  missing_columns <- setdiff(columns, names(metadata))
  if (length(missing_columns)) {
    stop("Missing metadata in ", path, ": ", paste(missing_columns, collapse = ", "))
  }
  metadata[, columns, drop = FALSE]
}

# Convert cell labels to a factor with a fixed set of atlas states. 
#   Unexpected cell labels trigger an error before table() can silently omit cells. 
#   Returns a factor
state_factor <- function(labels, state_levels, path) {
  labels <- as.character(labels)
  labels[is.na(labels) | labels == ""] <- "Unassigned"
  unexpected <- setdiff(labels, state_levels)
  if (length(unexpected)) {
    stop("Unexpected atlas state in ", path, ": ", paste(unexpected, collapse = ", "))
  }
  factor(labels, levels = state_levels)
}

# 3. Compute one percentage profile for each patient -------------------------

# Compute CD8 state composition for each patient in one mapped cohort.
#   path is the mapped RDS, state_levels gives the row order, and cohort is "Liu" or "Yost".
#   Returns a list:  a state-by-patient percentage matrix and a long-format table.
#   Cells without patient IDs are excluded. Unknown state labels trigger an error.
patient_percentages <- function(path, state_levels, cohort) {
  # load meta with validation
  metadata <- read_cell_metadata(path, c("patient", "majority_vote_pca"))
  patient <- as.character(metadata$patient)
  has_patient <- !is.na(patient) & nzchar(patient)
  
  if (!any(has_patient)) stop("No patient identifiers in ", path)
  if (any(!has_patient)) {
    message("Excluded ", sum(!has_patient), " cells without patient IDs in ", path)
  }
  
  # factorize majority vote
  state <- state_factor(metadata$majority_vote_pca[has_patient], state_levels, path)
  
  # state by patient table
  #   fixed state levels retain a row even when a patient has zero cells in a state
  counts <- table(state = state, patient = patient[has_patient])
  patient_totals <- colSums(counts)
  # Divide each column by that patient's total CD8 cells, including Unassigned.
  pct <- sweep(counts, 2, patient_totals, "/") * 100
  
  # One row per patient-state pair; n_cells is the freq.
  long <- as.data.frame(counts, responseName = "n_cells", stringsAsFactors = FALSE)
  long$cohort <- cohort
  # Match each denominator by patient ID
  long$n_total_cd8_cells <- as.integer(patient_totals[long$patient])
  long$proportion <- long$n_cells / long$n_total_cd8_cells
  long$profile_id <- paste(cohort, long$patient, sep = "::")
  
  long <- long[, c("cohort", "patient", "state", "n_cells",
                   "n_total_cd8_cells", "proportion", "profile_id")]
  
  list(pct = pct, long = long)
}

### Apply to two dataset
liu <- patient_percentages(liu_file, states, "Liu")
yost <- patient_percentages(yost_file, states, "Yost")
liu_pct <- liu$pct
yost_pct <- yost$pct

patient_pct <- cbind(liu_pct, yost_pct)
patient_cohort <- rep(c("Liu", "Yost"), c(ncol(liu_pct), ncol(yost_pct)))

# Take the median across patients separately for each state. This gives each
# patient equal weight, regardless of the number of sequenced cells.
liu_median <- apply(liu_pct, 1, median)
yost_median <- apply(yost_pct, 1, median)


# 4. Compute the reference curve across all atlas cells ----------------------

atlas_metadata <- read_cell_metadata(atlas_file, "cell.type")
atlas_labels <- as.character(atlas_metadata$cell.type)

# The reference uses this alternate spelling for the same exhaustion state.
atlas_labels[which(atlas_labels == "CD8_c1_t-Tex")] <- "CD8_c1_Tex"
atlas_counts <- table(state_factor(atlas_labels, states, atlas_file))
atlas_pct <- 100 * as.numeric(atlas_counts) / sum(atlas_counts)


### Save the patient profiles used for the thin lines and cohort medians.
patient_table <- rbind(liu$long, yost$long)
write.csv(patient_table, patient_table_file, row.names = FALSE)

### Save the pooled reference profile used for the red atlas line.
atlas_table <- data.frame(
  state = names(atlas_counts),
  n_cells = as.integer(atlas_counts),
  proportion = as.numeric(atlas_counts) / sum(atlas_counts)
)
write.csv(atlas_table, atlas_table_file, row.names = FALSE)

message("Saved ", patient_table_file)
message("Saved ", atlas_table_file)


# 5. Draw and export the panel -----------------------------------------------

# Plot patient profiles, cohort medians, and the atlas reference
x <- seq_along(states)
state_labels <- replace(states, states == "Unassigned", "NA")
patient_colours <- adjustcolor(colours[patient_cohort], alpha.f = 0.23)

png(figure_file, width = width_px, height = height_px,
    res = resolution_dpi, bg = "white")

# Leave space below the plot for the state names.
par(mar = c(8, 4, 1, 1))

# Each column of patient_pct becomes one faint patient line.
matplot(
  x, patient_pct,
  type = "o", lty = 1, lwd = 0.7, pch = 16, cex = 0.3,
  col = patient_colours,
  xaxt = "n", xlab = "", ylab = "CD8 cells (%)",
  ylim = c(0, max(85, patient_pct, atlas_pct)),
  bty = "l"
)
axis(1, at = x, labels = state_labels, las = 2, cex.axis = 0.65)

# Overlay the two cohort medians and the pooled atlas profile.
lines(x, liu_median,  type = "o", col = colours["Liu"],   lwd = 2, pch = 16)
lines(x, yost_median, type = "o", col = colours["Yost"],  lwd = 2, pch = 16)
lines(x, atlas_pct,   type = "o", col = colours["Atlas"], lwd = 2, pch = 18)

legend(
  "topright",
  legend = c(
    sprintf("Liu (n = %d patients)", ncol(liu_pct)),
    sprintf("Yost (n = %d patients)", ncol(yost_pct)),
    sprintf("Atlas (n = %s cells)", format(sum(atlas_counts), big.mark = ","))
  ),
  col = colours[c("Liu", "Yost", "Atlas")],
  lty = 1, lwd = 2, pch = c(16, 16, 18), bty = "n", cex = 0.8
)

dev.off()
message("Saved ", figure_file)

