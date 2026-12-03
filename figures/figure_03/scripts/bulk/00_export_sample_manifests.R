# Extract just the five clinical fields from the four archived publication tables.
# Inputs: four historical *_deconv.csv files. Outputs: four *_samples.csv files for script 02.
# Run once if using the archived sample selection. No archived state estimates are imported.
# Run from /ix/hpark/tvl/AURA-TRUST-workflow with
# Rscript figures/figure_03/scripts/bulk/00_export_sample_manifests.R

# 1. Directories. For a local export, set archive_dir to the OneDrive archive
# and manifest_dir to the folder whose four CSVs will be staged on CRC.
archive_dir <- "figures/figure_03/data/projection_inputs/deconv_results_07_06_2026"
manifest_dir <- "figures/figure_03/data/bulk_sample_manifests"
dir.create(manifest_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Keep original row order and IDs (including any leading zeros).
fields <- c("SID", "PID", "Treatment", "Response", "Study")
for (cohort in c("17_169", "Aust", "Gide", "Riaz")) {
  path <- file.path(archive_dir, paste0(cohort, "_deconv.csv"))
  header <- names(read.csv(path, nrows = 0, check.names = FALSE))
  stopifnot(all(fields %in% header), !anyDuplicated(header))
  classes <- ifelse(header %in% fields, "character", "NULL")
  manifest <- read.csv(path, colClasses = classes, check.names = FALSE)[, fields]
  stopifnot(nrow(manifest) > 0, !anyNA(manifest$SID), all(nzchar(manifest$SID)), !anyDuplicated(manifest$SID))
  write.csv(manifest, file.path(manifest_dir, paste0(cohort, "_samples.csv")), row.names = FALSE)
}
