# Estimate CD4 and CD8 state percentages for four cohorts from bulk expression.
# Adapted from VS/analysis/public_ici_extension/05b_deconvolve_previous_bulk_harmonized.R.
# Inputs: four expression CSVs, two balanced marker RDS files, optional publication manifests.
# Outputs: per-cohort/lineage percentages and fits, four combined CSVs, and a QC table.
# Run from /ix/hpark/tvl/AURA-TRUST-workflow with
# Rscript figures/figure_03/scripts/bulk/02_deconvolve_four_cohorts.R

library(cellGeometry)

# 1. Paths and sample selection. Run publication mode for the manuscript sample set.
bulk_dir <- "figures/data/bulk_val"
marker_dir <- "figures/figure_03/output/bulk/harmonized"
manifest_dir <- "figures/figure_03/data/bulk_sample_manifests"
sample_set <- "publication"  # Or "all_expression_samples" for a new unannotated fit.
stopifnot(sample_set %in% c("publication", "all_expression_samples"))
out_dir <- if (sample_set == "publication") "figures/figure_03/output/bulk/harmonized_previous_bulk" else "figures/figure_03/output/bulk/all_expression_samples"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cohorts <- c(
  `17_169` = "gene_counts_17-169.csv", Aust = "Lee/count.table_Aust.csv",
  Gide = "Gide/count.table_Gide.csv", Riaz = "Riaz/count.table_Riaz.csv"
)

settings_text <- paste(
  "logged_bulk=FALSE", "count_space=TRUE", "weight_method=equal",
  "adjust_comp=TRUE", "use_filter=TRUE", "arith_mean=FALSE",
  "convert_bulk=FALSE", "check_comp=FALSE", sep = ";"
)

# 2. Read a cohort's nonnegative expression matrix in the requested sample order.
# With NULL sample IDs, use every column after the gene identifier. Returns a
# numeric genes-by-samples matrix. Duplicate genes or sample IDs are ambiguous.
read_expression <- function(path, target_samples) {
  d <- read.csv(path, check.names = FALSE)
  genes <- as.character(d[[1]])
  if (anyNA(genes) || any(!nzchar(genes))) stop("Missing gene names in ", path)
  if (anyDuplicated(genes)) stop("Duplicated gene names in ", path)

  if (is.null(target_samples)) target_samples <- names(d)[-1L]
  if (anyNA(target_samples) || any(!nzchar(target_samples)) || anyDuplicated(target_samples) || anyDuplicated(names(d)[-1L])) stop("Invalid sample IDs in ", path)
  missing_samples <- setdiff(target_samples, names(d))
  if (length(missing_samples)) {
    stop("Missing target samples in ", path, ": ", paste(missing_samples, collapse = ", "))
  }

  x <- as.matrix(d[, target_samples, drop = FALSE])
  storage.mode(x) <- "double"
  rownames(x) <- genes
  if (anyNA(x) || any(!is.finite(x))) stop("Non-finite expression values in ", path)
  if (any(x < 0)) stop("Negative expression values in ", path)
  x
}

# 3. Fit each lineage and export percentage estimates, fit objects, and coverage.
qc <- list()
for (cohort in names(cohorts)) {
  message("Loading ", cohort)
  clinical <- NULL
  target_samples <- NULL
  if (sample_set == "publication") {
    clinical <- read.csv(file.path(manifest_dir, paste0(cohort, "_samples.csv")),
                         check.names = FALSE, colClasses = "character")
    stopifnot(all(c("SID", "PID", "Treatment", "Response", "Study") %in% names(clinical)),
              nrow(clinical) > 0)
    target_samples <- clinical$SID
  }
  expression_file <- file.path(bulk_dir, cohorts[[cohort]])
  expr <- read_expression(expression_file, target_samples)
  target_samples <- colnames(expr)
  lineage_outputs <- list()
  for (lineage in c("CD8", "CD4")) {
    message("Deconvolving ", cohort, " / ", lineage)
    prop_path <- file.path(out_dir, paste0(cohort, "_", lineage, "_state_proportions.csv"))
    fit_path <- file.path(out_dir, paste0(cohort, "_", lineage, "_deconvolution.rds"))

    mk <- readRDS(file.path(marker_dir, paste0(lineage, "_balanced_cellMarkers.rds")))
    original_genes <- mk$geneset
    common <- intersect(original_genes, rownames(expr))
    coverage <- length(common) / length(original_genes)
    if (coverage < 0.8) {
      stop(sprintf("Insufficient signature-gene overlap for %s / %s: %.1f%%", cohort, lineage, 100 * coverage))
    }
    mk$geneset <- common

    fit <- deconvolute(
      mk = mk,
      test = expr,
      logged_bulk = FALSE,
      count_space = TRUE,
      weight_method = "equal",
      adjust_comp = TRUE,
      use_filter = TRUE,
      arith_mean = FALSE,
      convert_bulk = FALSE,
      check_comp = FALSE,
      verbose = FALSE
    )

    prop <- as.data.frame(fit$subclass$percent, check.names = FALSE)
    if (anyDuplicated(rownames(prop)) || !setequal(rownames(prop), target_samples)) stop("Returned sample IDs differ for ", cohort, " / ", lineage)
    if (!identical(rownames(prop), target_samples)) {
      prop <- prop[target_samples, , drop = FALSE]
    }
    row_totals <- rowSums(prop)
    if (any(!is.finite(row_totals)) || max(abs(row_totals - 100)) > 1e-6) {
      stop("Invalid proportion totals for ", cohort, " / ", lineage)
    }

    prop_out <- data.frame(sample_id = rownames(prop), prop, check.names = FALSE)
    write.csv(prop_out, prop_path, row.names = FALSE)
    saveRDS(fit, fit_path, compress = "xz")
    lineage_outputs[[lineage]] <- prop

    qc[[paste(cohort, lineage, sep = "_")]] <- data.frame(
      cohort = cohort,
      lineage = lineage,
      n_samples = ncol(expr),
      expression_genes = nrow(expr),
      signature_genes_total = length(original_genes),
      signature_genes_used = length(common),
      signature_gene_coverage = coverage,
      min_proportion_sum = min(row_totals),
      max_proportion_sum = max(row_totals),
      source_expression = normalizePath(expression_file, winslash = "/", mustWork = TRUE),
      source_sample_manifest = if (is.null(clinical)) NA_character_ else file.path(manifest_dir, paste0(cohort, "_samples.csv")),
      deconvolution_settings = settings_text,
      stringsAsFactors = FALSE
    )

    rm(mk, fit, prop, prop_out); invisible(gc())
  }

  if (is.null(clinical)) clinical <- data.frame(SID = target_samples)
  merged <- cbind(
    clinical,
    lineage_outputs$CD4[target_samples, , drop = FALSE],
    lineage_outputs$CD8[target_samples, , drop = FALSE]
  )
  write.csv(
    merged,
    file.path(out_dir, paste0(cohort, "_deconv_harmonized_percent.csv")),
    row.names = FALSE
  )
  rm(expr, clinical, lineage_outputs, merged); invisible(gc())
}

qc_table <- do.call(rbind, qc)
rownames(qc_table) <- NULL
write.csv(qc_table, file.path(out_dir, "previous_bulk_deconvolution_qc.csv"), row.names = FALSE)
message("Completed harmonized deconvolution of previous bulk cohorts")
