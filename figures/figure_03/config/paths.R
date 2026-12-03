# Figure 3D/F paths for the CRC AURA-TRUST-workflow repository.
# Source this file from the workflow root to define the input/output list `paths`.
# The six study inputs are prepared tables.

# 1. Directories ------------------------------------------------------------
figure_dir <- file.path("figures", "figure_03")
input_dir <- file.path(figure_dir, "data", "projection_inputs")
output_dir <- file.path(figure_dir, "output", "projection")
processed_dir <- file.path(output_dir, "processed")
tables_dir <- file.path(output_dir, "tables")

# 2. Study inputs and products ----------------------------------------------
# Follow the archived alphabetical file order to preserve sample order for UMAP.
bulk_cohorts <- c("17_169", "Aust", "Gide", "Riaz")
paths <- list(
  source_bulk = file.path(input_dir, "deconv_results_07_06_2026",
                          paste0(bulk_cohorts, "_deconv.csv")),
  source_sc = list(
    cd4 = file.path(input_dir, "Liu_Yost_pooled_CD4_atlas_proportions_table.csv"),
    cd8 = file.path(input_dir, "Liu_Yost_pooled_atlas_proportions_table.csv")
  ),
  processed_dir = processed_dir,
  tables_dir = tables_dir,
  # The archived D/F projection scripts use the historical key fig5_dir.
  fig5_dir = output_dir,
  processed = list(
    bulk_state_matrix = file.path(processed_dir, "bulk_deconvolution_state_matrix.csv"),
    metadata = file.path(processed_dir, "metadata_response_regimen_cancer.csv"),
    cohort_manifest = file.path(processed_dir, "cohort_deconv_manifest.csv"),
    sc_state_matrix = file.path(processed_dir, "single_cell_atlas_state_matrix.csv"),
    sc_metadata = file.path(processed_dir, "single_cell_metadata_response.csv"),
    response_state_matrix = file.path(processed_dir, "response_prediction_state_matrix.csv"),
    response_metadata = file.path(processed_dir, "response_prediction_metadata.csv")
  )
)
