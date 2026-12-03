# Prepare the fourth public cohort from easierData/ExperimentHub.
# Outputs: IMvigor210 TPM and metadata CSVs. Requires package/data access on first use.
# Adapted from VS/analysis/public_ici_extension/09_harmonize_imvigor210.R.
# Run from the workflow root with Rscript figures/figure_03/scripts/bulk/04_prepare_IMvigor210.R

suppressPackageStartupMessages({
  library(easierData)
  library(SummarizedExperiment)
})
# 1. Configure the dataset cache and result directory.
cache <- "figures/figure_03/output/bulk/ExperimentHub"
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
ExperimentHub::setExperimentHubOption("CACHE", cache)

base <- "figures/figure_03/output/bulk/harmonized"
dir.create(base, recursive = TRUE, showWarnings = FALSE)
# 2. Extract the TPM assay and aligned clinical annotations.
x <- get_Mariathasan2018_PDL1_treatment()
tpm <- assay(x, "tpm")
meta <- as.data.frame(colData(x))
stopifnot(identical(colnames(tpm), rownames(meta)))

expr <- data.frame(gene_symbol = rownames(tpm), tpm, check.names = FALSE)
write.csv(expr, file.path(base, "IMvigor210_gene_tpm.csv"), row.names = FALSE)

meta$sample_id <- rownames(meta)
meta$cohort <- "IMvigor210"
meta$cancer_type <- "metastatic urothelial cancer"
meta$modality <- "bulk_RNAseq"
meta$treatment <- "atezolizumab (anti-PD-L1)"
meta$timepoint <- "pretreatment"
meta$response_endpoint <- "best overall response (binary R/NR supplied by easierData)"
meta$response <- as.character(meta$BOR)
meta$response_binary <- ifelse(meta$response == "R", 1L, ifelse(meta$response == "NR", 0L, NA_integer_))
write.csv(meta, file.path(base, "IMvigor210_metadata.csv"), row.names = FALSE)

manifest_path <- file.path(base, "public_ici_bulk_manifest.csv")
manifest <- read.csv(manifest_path, check.names = FALSE)
manifest <- manifest[manifest$cohort != "IMvigor210", , drop = FALSE]
manifest <- rbind(manifest, data.frame(
  cohort = "IMvigor210", cancer_type = "metastatic urothelial cancer", modality = "bulk RNA-seq",
  expression_samples = ncol(tpm), response_eligible_samples = sum(!is.na(meta$response_binary)),
  endpoint = "best overall response (binary R/NR)", status = "harmonized_primary_response_extension",
  stringsAsFactors = FALSE
))
write.csv(manifest, manifest_path, row.names = FALSE)
