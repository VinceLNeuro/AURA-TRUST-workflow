# Fit both lineage models to public bulk cohorts.
# Inputs: prepared gene expression CSVs and balanced marker RDS files.
# Outputs: *_state_proportions.csv, *_deconvolution.rds and a QC CSV.
# Adapted from VS/analysis/public_ici_extension/05_deconvolve_public_bulk.R.

suppressPackageStartupMessages(library(cellGeometry))

# 1. Prepared public expression matrices and balanced marker models.
base <- "figures/figure_03/output/bulk/harmonized"
datasets <- c(
  GSE135222 = "GSE135222_gene_expression.csv",
  GSE176307 = "GSE176307_gene_tpm.csv",
  GSE202069 = "GSE202069_gene_tpm.csv",
  IMvigor210 = "IMvigor210_gene_tpm.csv"
)

# Read one gene-symbol-by-sample CSV. Return a numeric expression matrix with
# gene symbols as row names. Input must already be prepared with scripts 03/04.
read_expression <- function(path) {
  d <- read.csv(path, check.names = FALSE)
  genes <- as.character(d[[1]])
  x <- as.matrix(d[, -1, drop = FALSE])
  storage.mode(x) <- "double"

  if (anyNA(genes)) stop("Missing gene symbol in ", path)

  n_blank <- sum(genes == "")
  if (n_blank > 0) {
    if (basename(path) != "IMvigor210_gene_tpm.csv") {
      stop("Empty gene symbol in ", path)
    }
    message("IMvigor210: retaining ", n_blank, " unnamed row(s) as in the original input")
  }

  if (any(!is.finite(x)) || any(x < 0)) {
    stop("Non-finite or negative expression in ", path)
  }

  # if (anyNA(genes) || any(!nzchar(genes)) || any(!is.finite(x)) || any(x < 0)) stop("Invalid expression input: ", path)
  rownames(x) <- genes
  x
}

# 2. Deconvolve both lineages for each cohort. Percentages sum within lineage.
qc <- list()
for (cohort in names(datasets)) {
  message("Loading ", cohort)
  expr <- read_expression(file.path(base, datasets[[cohort]]))
  for (lineage in c("CD8", "CD4")) {
    message("Deconvolving ", cohort, " / ", lineage)
    prop_path <- file.path(base, paste0(cohort, "_", lineage, "_state_proportions.csv"))
    fit_path <- file.path(base, paste0(cohort, "_", lineage, "_deconvolution.rds"))
    if (file.exists(prop_path) && file.exists(fit_path)) {
      message("Using existing deconvolution cache")
      next
    }
    mk <- readRDS(file.path(base, paste0(lineage, "_balanced_cellMarkers.rds")))
    original_genes <- mk$geneset
    common <- intersect(original_genes, rownames(expr))
    if (length(common) < 0.8 * length(original_genes)) {
      stop("Insufficient signature-gene overlap for ", cohort, " / ", lineage)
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
    prop <- data.frame(sample_id = rownames(prop), prop, check.names = FALSE)
    write.csv(prop, prop_path, row.names = FALSE)
    saveRDS(fit, fit_path, compress = "xz")

    qc[[paste(cohort, lineage, sep = "_")]] <- data.frame(
      cohort = cohort,
      lineage = lineage,
      n_samples = ncol(expr),
      signature_genes_total = length(original_genes),
      signature_genes_used = length(common),
      signature_gene_coverage = length(common) / length(original_genes),
      deconvolution_settings = "logged_bulk=FALSE;count_space=TRUE;weight_method=equal;adjust_comp=TRUE;use_filter=TRUE;arith_mean=FALSE;convert_bulk=FALSE",
      stringsAsFactors = FALSE
    )
    rm(mk, fit, prop); invisible(gc())
  }
  rm(expr); invisible(gc())
}

qc_path <- file.path(base, "public_bulk_deconvolution_qc.csv")
new_qc <- if (length(qc)) do.call(rbind, qc) else data.frame()
if (file.exists(qc_path)) {
  old_qc <- read.csv(qc_path, check.names = FALSE)
  if (nrow(new_qc)) old_qc <- old_qc[!paste(old_qc$cohort, old_qc$lineage) %in% paste(new_qc$cohort, new_qc$lineage), , drop = FALSE]
  new_qc <- rbind(old_qc, new_qc)
}
write.csv(new_qc, qc_path, row.names = FALSE)
