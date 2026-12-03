#!/usr/bin/env Rscript
# Prepare the six-cohort state matrix and matched sample metadata for Fig. 3D/F.
# Inputs: four bulk deconvolution CSVs and two pooled single-cell proportion CSVs.
# Outputs: processed cohort tables, the combined matrix/metadata, an input inventory,
# and sample-ID matching diagnostics under figures/figure_03/output/projection/.
# Run from AURA-TRUST-workflow: Rscript figures/figure_03/scripts/00_inventory_inputs.R
# Based on VS/analysis/signature_bulk_extension/scripts/00_inventory_inputs.R.

# 1. Load the Figure 3 configuration and input preparation functions ---------
figure_dir <- file.path("figures", "figure_03")
source(file.path(figure_dir, "config", "paths.R"))
source(file.path(figure_dir, "R", "utils.R"))
source(file.path(figure_dir, "R", "io.R"))
source(file.path(figure_dir, "R", "cohort_inputs.R"))
source(file.path(figure_dir, "R", "metadata_matching.R"))

# 2. Record exactly which files are being used ------------------------------
ensure_output_dirs(paths)
input_files <- c(paths$source_bulk, unlist(paths$source_sc, use.names = FALSE))
inventory <- data.frame(file = input_files, present = file.exists(input_files))
write_csv_safe(inventory, file.path(paths$tables_dir, "input_inventory.csv"))
if (!all(inventory$present)) {
  stop("Missing projection inputs:\n", paste(input_files[!inventory$present], collapse = "\n"),
       call. = FALSE)
}

# 3. Prepare both modalities using the archived cohort transformations -------
bulk <- build_bulk_inputs_from_deconv(paths)
sc <- build_single_cell_inputs_from_atlas(paths)

# The original combiner accepts a single modality. Check that the intended six
# cohorts are present before writing the combined D/F inputs.
if (!setequal(unique(bulk$metadata$cohort), bulk_cohorts) ||
    !setequal(unique(sc$metadata$cohort), c("Liu", "Yost"))) {
  stop("Expected 17_169, Aust, Gide, Riaz in bulk and Liu, Yost in single-cell inputs.")
}

combined <- combine_response_prediction_inputs(paths, bulk, sc)

# 4. Check that each state profile has one corresponding metadata record -----
matched <- match_metadata(combined$matrix, combined$metadata, "Figure_3DF")
write_csv_safe(matched$diagnostics,
               file.path(paths$tables_dir, "metadata_match_diagnostics.csv"))
stopifnot(!anyDuplicated(combined$matrix$sample_id),
          !anyDuplicated(combined$metadata$sample_id),
          identical(combined$matrix$sample_id, combined$metadata$sample_id))
message("Prepared ", nrow(combined$matrix), " samples and ",
        ncol(combined$matrix) - 1L, " state columns in ", paths$processed_dir)
print(with(combined$metadata, table(cohort, modality)))
