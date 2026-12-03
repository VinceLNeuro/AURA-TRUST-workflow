#!/usr/bin/env Rscript
# Inputs: Liu CD4/CD8 locked cell-label RDS files and CD4/CD8 simulation result RDS files.

# 1. Input and output paths ---------------------------------------------------

figures_dir <- "figures"
figure_dir <- file.path(figures_dir, "figure_02")
mapping_dir <- file.path(
  figures_dir, "prepare_cd8_cohorts", "harmonized_single_cell_mapping"
)
simulation_dir <- file.path(figure_dir, "scripts", "fig2_pseudobulk_simulation")

mapping_files <- c(
  CD4 = file.path(mapping_dir, "Liu_CD4_locked_cell_labels.rds"),
  CD8 = file.path(mapping_dir, "Liu_CD8_locked_cell_labels.rds")
)
simulation_files <- c(
  CD4 = file.path(simulation_dir, "CD4", "sigNATURE_simulation_results.rds"),
  CD8 = file.path(simulation_dir, "CD8", "sigNATURE_simulation_results.rds")
)
output_dir <- file.path(figure_dir, "output")
figure_file <- file.path(output_dir, "Fig2D.png")

# trust score
k <- 10
pseudocount <- 0.5
expected_states <- 23
lineage_colours <- c(CD8 = "#287DB6", CD4 = "#D95F02")

# Preserve the original panel's 12 CD4 and 11 CD8 states. These three states
# are non-confident states
excluded_states <- c("CD8_c9_Tsen", "CD8_c10_Teff_CD244", "CD8_c11_Teff_SEMA4A")

input_files <- c(mapping_files, simulation_files)
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files)) {
  stop("Missing Figure 2D inputs. Run from the workflow root.\n",
       paste(missing_files, collapse = "\n"), call. = FALSE)
}


# 2. Standardize state labels ------------------------------------------------

# Convert a character vector of atlas labels to lowercase matching keys so
# differences in punctuation do not break joins. Missing labels stay NA.
# Returns one key per input label. Writes no files.
state_key <- function(labels) {
  gsub("^_|_$", "", gsub("[^a-z0-9]+", "_", tolower(labels)))
}

excluded_keys <- state_key(excluded_states)


# 3. Compute TRUST (CLR trans) and deconvolution accuracy by lineage -----------

lineage_results <- list()
for (lineage in names(mapping_files)) {
  # X-axis. Convert each cell's matching and other vote counts to a
  # two-part centered log-ratio. Adding 0.5 keeps a 10/10 vote finite.
  mapping <- readRDS(mapping_files[[lineage]])
  stopifnot(all(c("patient", "state", "same_state_neighbors_k10") %in% names(mapping)))
  matching_votes <- mapping$same_state_neighbors_k10
  
  # ***CLR transformation***
  cell_trust <- 0.5 * log((matching_votes + pseudocount) /
                            (k - matching_votes + pseudocount))
  
  # Average TRUST within patient and state
  patient_trust <- aggregate(
    cell_trust, 
    list(key = state_key(mapping$state), 
         patient = mapping$patient),
    mean, na.rm = TRUE
  )
  names(patient_trust)[names(patient_trust) == "x"] <- "trust"
  
  # Then across patients with usable scores --> ***state_trust***
  # (A patient contributes equally to a state regardless of their cell count)
  patient_trust <- patient_trust[is.finite(patient_trust$trust), ]
  state_trust <- aggregate(trust ~ key, data = patient_trust, FUN = mean)
  
  
  # Y-axis. For each state, square the Pearson correlation between observed
  # and predicted proportions across the corresponding simulated mixtures.
  simulation <- readRDS(simulation_files[[lineage]])
  observed <- as.matrix(simulation$sim_percent)
  predicted <- as.matrix(simulation$pred_percent)
  # Check that mixture dimensions and state columns are aligned as saved.
  stopifnot(
    identical(dim(observed), dim(predicted)), nrow(observed) > 2,
    !is.null(colnames(observed)), identical(colnames(observed), colnames(predicted)),
    all(is.finite(observed)), all(is.finite(predicted))
  )
  recovery <- data.frame(state = colnames(observed), r2 = NA_real_)
  ## obtain R2
  for (i in seq_len(nrow(recovery))) {
    state_test <- cor.test(observed[, i], predicted[, i], method = "pearson")
    recovery$r2[i] <- unname(state_test$estimate)^2
  }
  recovery$key <- state_key(recovery$state)
  
  # Match the Liu TRUST scores to simulation results and keep the original
  # panel's state selection.
  matched <- merge(state_trust, recovery, by = "key")
  matched <- matched[!(matched$key %in% excluded_keys), ]
  matched$lineage <- rep(lineage, nrow(matched))
  
  # Clean the labels
  short_labels <- sub("^CD[48]_c[0-9]+_", "", matched$state)
  matched$label <- paste(rep(lineage, nrow(matched)), gsub("_", " ", short_labels))
  lineage_results[[lineage]] <- matched
  rm(mapping, simulation, observed, predicted)
}

plot_data <- do.call(rbind, lineage_results)
if (nrow(plot_data) != expected_states || anyDuplicated(plot_data$key)) {
  stop("Expected 23 unique matched atlas states. Check the simulation state names ",
       "and the Liu mappings.", call. = FALSE)
}


# 4. Draw and save Figure 2D --------------------------------------------------

# This is the pooled, one-sided Pearson test used in the panel D redraw.
pooled_test <- cor.test(plot_data$trust, plot_data$r2,
                        method = "pearson", alternative = "greater")
annotation <- sprintf("Unadjusted pooled Pearson r = %.2f, P = %.3f",
                      pooled_test$estimate, pooled_test$p.value)
message(annotation)

# Plot a pooled linear fit and its pointwise 95% confidence band.
fit <- lm(r2 ~ trust, data = plot_data)
trend <- seq(min(plot_data$trust), max(plot_data$trust), length.out = 100)
fit_band <- predict(fit, newdata = data.frame(trust = trend), interval = "confidence")
point_colours <- lineage_colours[plot_data$lineage]

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
png(figure_file, width = 2188, height = 1563, res = 300, bg = "white")
tryCatch({
  par(mar = c(4, 4.6, 2, 1.4))
  plot(plot_data$trust, plot_data$r2, type = "n", bty = "l",
       xlab = "TRUST score", ylab = expression("Deconvolution accuracy (" * R^2 * ")"),
       xlim = extendrange(plot_data$trust, f = 0.08),
       ylim = extendrange(c(plot_data$r2, fit_band), f = 0.05))
  
  polygon(c(trend, rev(trend)), c(fit_band[, "lwr"], rev(fit_band[, "upr"])),
          col = "#ECECEC", border = NA)
  
  lines(trend, fit_band[, "fit"], lwd = 2)
  
  points(plot_data$trust, plot_data$r2, pch = 16, cex = 1.2, col = point_colours)
  text(plot_data$trust, plot_data$r2, plot_data$label,
       pos = 3, offset = 0.5, cex = 0.65, col = point_colours, xpd = NA)
  
  legend("bottomright", legend = names(lineage_colours), col = lineage_colours,
         pch = 16, title = "Lineage", horiz = TRUE, bty = "n", cex = 0.85)
  
  mtext(annotation, side = 1, line = 2.25, adj = 1, cex = 0.7)
  mtext("D", side = 3, line = 0.2, adj = 0, font = 2, cex = 1.3)
}, finally = dev.off())
message("Saved ", figure_file)
