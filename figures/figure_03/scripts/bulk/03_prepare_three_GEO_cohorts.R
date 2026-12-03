# Prepare the three staged GEO expression matrices and sample annotations.
# Inputs: seven gzipped files in public_ici. Outputs: standardized expression, metadata and manifest CSVs.
# Adapted from VS/analysis/public_ici_extension/01_harmonize_public_bulk_inputs.R.
# Run from the workflow root with Rscript figures/figure_03/scripts/bulk/03_prepare_three_GEO_cohorts.R

# 1. Input and output directories
raw_dir <- "figures/data/bulk_val/public_ici"
out_dir <- "figures/figure_03/output/bulk/harmonized"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read a gzipped GEO series matrix header. Returns one metadata row per sample.
# Requires GEO sample titles and accessions. Writes nothing.
parse_series_metadata <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  sample_lines <- lines[grepl("^!Sample_", lines)]
  # Split one tab-separated GEO header line and strip its outer field quotes.
  split_line <- function(x) {
    values <- strsplit(x, "\t", fixed = TRUE)[[1]]
    gsub('^"|"$', "", values)
  }
  parsed <- lapply(sample_lines, split_line)
  keys <- vapply(parsed, `[`, character(1), 1)
  values <- lapply(parsed, function(x) x[-1])
  n <- max(lengths(values))
  title_i <- which(keys == "!Sample_title")[1]
  accession_i <- which(keys == "!Sample_geo_accession")[1]
  out <- data.frame(
    sample_index = seq_len(n),
    sample_title = values[[title_i]],
    geo_accession = values[[accession_i]],
    stringsAsFactors = FALSE
  )
  char_i <- which(keys == "!Sample_characteristics_ch1")
  for (i in char_i) {
    v <- values[[i]]
    field <- trimws(sub(":.*$", "", v[1]))
    val <- trimws(sub("^[^:]+:\\s*", "", v))
    safe_field <- make.names(tolower(field), unique = TRUE)
    if (safe_field %in% names(out)) safe_field <- make.unique(c(names(out), safe_field))[length(names(out)) + 1]
    out[[safe_field]] <- val
  }
  out
}

# Write a gene-by-sample matrix to path with row names as the gene_symbol column.
write_expression_csv <- function(mat, path) {
  out <- data.frame(gene_symbol = rownames(mat), mat, check.names = FALSE)
  write.csv(out, path, row.names = FALSE)
}

# Map row-aligned Ensembl IDs to a first matching gene symbol, omit unmapped
# IDs and sum rows sharing a symbol. Returns a matrix and requires annotation packages.
map_ensembl_to_symbol <- function(ids, mat) {
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("AnnotationDbi and org.Hs.eg.db are required for Ensembl mapping.", call. = FALSE)
  }
  clean <- sub("\\..*$", "", ids)
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db, keys = clean, keytype = "ENSEMBL",
    column = "SYMBOL", multiVals = "first"
  )
  keep <- !is.na(symbols) & nzchar(symbols)
  mapped <- rowsum(mat[keep, , drop = FALSE], group = unname(symbols[keep]), reorder = FALSE)
  mapped
}

# 2. GSE135222: advanced NSCLC, anti-PD-1/PD-L1, n = 27.
ns_meta <- parse_series_metadata(file.path(raw_dir, "GSE135222_series_matrix.txt.gz"))
ns_meta$sample_id <- sub("^NSCLC\\s*", "NSCLC", ns_meta$sample_title)
ns_meta$cohort <- "GSE135222"
ns_meta$cancer_type <- "NSCLC"
ns_meta$modality <- "bulk_RNAseq"
ns_meta$treatment <- "anti-PD-1/PD-L1"
ns_meta$timepoint <- "pretreatment"
ns_meta$pfs_days <- suppressWarnings(as.numeric(ns_meta$pfs.time))
ns_meta$response_endpoint <- "90-day PFS clinical benefit (not RECIST response)"
ns_meta$response <- ifelse(ns_meta$pfs_days >= 90, "R", "NR")
ns_meta$response_binary <- ifelse(ns_meta$response == "R", 1L, 0L)

ns_expr_df <- read.delim(gzfile(file.path(raw_dir, "GSE135222_expression.tsv.gz")),
                         check.names = FALSE, stringsAsFactors = FALSE)
ns_ids <- ns_expr_df[[1]]
ns_mat <- as.matrix(ns_expr_df[, -1, drop = FALSE])
storage.mode(ns_mat) <- "double"
ns_mat <- map_ensembl_to_symbol(ns_ids, ns_mat)
expected_ns <- sub("^NSCLC\\s*", "NSCLC", ns_meta$sample_title)
missing_ns <- setdiff(expected_ns, colnames(ns_mat))
if (length(missing_ns)) stop("GSE135222 expression/metadata mismatch: ", paste(missing_ns, collapse = ", "))
ns_mat <- ns_mat[, expected_ns, drop = FALSE]
write_expression_csv(ns_mat, file.path(out_dir, "GSE135222_gene_expression.csv"))
write.csv(ns_meta, file.path(out_dir, "GSE135222_metadata.csv"), row.names = FALSE)

# 3. GSE176307: metastatic urothelial cancer. Expression is public, but the GEO
# record does not provide patient-level response labels; preserve as pending.
uc_key <- read.csv(gzfile(file.path(raw_dir, "GSE176307_sample_key.csv.gz")),
                   stringsAsFactors = FALSE, check.names = FALSE)
names(uc_key)[1:2] <- c("sample_id", "expression_id")
uc_meta <- parse_series_metadata(file.path(raw_dir, "GSE176307_series_matrix.txt.gz"))
uc_meta$sample_id <- sub("^Patient sample\\s+", "", uc_meta$sample_title)
uc_meta <- merge(uc_meta, uc_key, by = "sample_id", all.x = TRUE, sort = FALSE)
uc_meta$cohort <- "GSE176307"
uc_meta$cancer_type <- "metastatic urothelial cancer"
uc_meta$modality <- "bulk_RNAseq"
uc_meta$treatment <- "anti-PD-1/PD-L1 ICI"
uc_meta$timepoint <- "pretreatment/archival; verify per sample"
uc_meta$response_endpoint <- "objective response; individual labels not deposited in GEO"
uc_meta$response <- NA_character_
uc_meta$response_binary <- NA_integer_
write.csv(uc_meta, file.path(out_dir, "GSE176307_metadata_pending_response.csv"), row.names = FALSE)

# Retain the public symbol-by-sample TPM matrix under stable local naming.
uc_expr <- read.delim(gzfile(file.path(raw_dir, "GSE176307_tpm.tsv.gz")),
                      check.names = FALSE, stringsAsFactors = FALSE)
names(uc_expr)[1] <- "gene_symbol"
write.csv(uc_expr, file.path(out_dir, "GSE176307_gene_tpm.csv"), row.names = FALSE)

# 4. GSE202069: HCC series. Keep all sample annotations and identify the response
# field conservatively; only samples with an explicit anti-PD-1 response label
# will be eligible for response analyses.
hcc_meta <- parse_series_metadata(file.path(raw_dir, "GSE202069_series_matrix.txt.gz"))
hcc_meta$sample_id <- hcc_meta$sample_title
hcc_meta$cohort <- "GSE202069"
hcc_meta$cancer_type <- "hepatocellular carcinoma"
hcc_meta$modality <- "bulk_RNAseq"
hcc_meta$treatment <- "anti-PD-1 for response-annotated subset"
hcc_meta$timepoint <- "resected tumor/adjacent tissue; clinical timing requires verification"

response_candidates <- grep("response|efficacy|benefit", names(hcc_meta), value = TRUE, ignore.case = TRUE)
hcc_meta$response_raw <- NA_character_
if (length(response_candidates)) {
  for (field in response_candidates) {
    fill <- is.na(hcc_meta$response_raw) | !nzchar(hcc_meta$response_raw)
    hcc_meta$response_raw[fill] <- as.character(hcc_meta[[field]][fill])
  }
}
hcc_norm <- toupper(trimws(hcc_meta$response_raw))
hcc_meta$response <- ifelse(
  hcc_norm %in% c("CR", "PR", "R", "RESPONDER", "RESPONSE"), "R",
  ifelse(hcc_norm %in% c("SD", "PD", "NR", "NONRESPONDER", "NON-RESPONDER"), "NR", NA)
)
hcc_meta$response_binary <- ifelse(hcc_meta$response == "R", 1L,
                                   ifelse(hcc_meta$response == "NR", 0L, NA_integer_))
hcc_meta$response_endpoint <- "anti-PD-1 clinical response as deposited in GEO metadata"
write.csv(hcc_meta, file.path(out_dir, "GSE202069_metadata.csv"), row.names = FALSE)

hcc_expr <- read.delim(gzfile(file.path(raw_dir, "GSE202069_tpm.txt.gz")),
                       check.names = FALSE, stringsAsFactors = FALSE)
names(hcc_expr)[1] <- "gene_symbol"
write.csv(hcc_expr, file.path(out_dir, "GSE202069_gene_tpm.csv"), row.names = FALSE)

manifest <- data.frame(
  cohort = c("GSE135222", "GSE176307", "GSE202069"),
  cancer_type = c("NSCLC", "metastatic urothelial cancer", "hepatocellular carcinoma"),
  modality = "bulk RNA-seq",
  expression_samples = c(ncol(ns_mat), ncol(uc_expr) - 1L, ncol(hcc_expr) - 1L),
  response_eligible_samples = c(
    sum(!is.na(ns_meta$response)), sum(!is.na(uc_meta$response)), sum(!is.na(hcc_meta$response))
  ),
  endpoint = c(
    "90-day PFS clinical benefit (not RECIST)",
    "pending individual objective-response labels",
    "anti-PD-1 response field from GEO metadata"
  ),
  status = c("harmonized_endpoint_sensitivity_only", "pending_response_metadata",
             ifelse(sum(!is.na(hcc_meta$response)) > 0, "harmonized", "pending_response_metadata")),
  stringsAsFactors = FALSE
)
write.csv(manifest, file.path(out_dir, "public_ici_bulk_manifest.csv"), row.names = FALSE)
print(manifest)
