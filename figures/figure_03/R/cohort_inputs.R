# Prepare cohort state profiles and metadata.
# Source via the Figure 3 scripts from the AURA-TRUST-workflow root.
# Adapted from VS/analysis/signature_bulk_extension/R/cohort_inputs.R.
# Inputs, return values and file outputs are described at each function.

metadata_columns <- c("sid", "pid", "sample_id", "patient_id", "treatment", "response", "study", "cohort")

# Parse one bulk deconvolution file into a sample-by-state table and sample annotations.
# Uses cohort-prefixed sample IDs; missing numeric state columns cause an error.
read_deconv_file <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (!ext %in% c("csv", "tsv", "txt")) {
    stop("Unsupported cohort input for base R loader: ", path, ". Convert Excel inputs to CSV or add readxl.", call. = FALSE)
  }
  df <- read_table_auto(path, required = TRUE)
  names(df) <- clean_colnames(names(df))

  if (!("sid" %in% names(df)) && !("sample_id" %in% names(df))) {
    df$sample_id <- df[[1]]
  } else if ("sid" %in% names(df)) {
    df$sample_id <- df$sid
  }

  if (!("study" %in% names(df))) {
    df$study <- sub("_deconv\\.[^.]+$", "", basename(path), ignore.case = TRUE)
  }
  if (!("cohort" %in% names(df))) {
    df$cohort <- df$study
  }
  if (!("pid" %in% names(df))) {
    df$pid <- df$sample_id
  }
  if (!("treatment" %in% names(df))) {
    df$treatment <- NA_character_
  }
  if (!("response" %in% names(df))) {
    df$response <- NA_character_
  }

  state_cols <- setdiff(names(df), unique(c(metadata_columns, "modality")))
  numeric_state <- vapply(df[state_cols], function(x) {
    suppressWarnings(all(is.na(x) | !is.na(as.numeric(as.character(x)))))
  }, logical(1))
  state_cols <- state_cols[numeric_state]
  if (length(state_cols) == 0) {
    stop("No numeric cell-type/state proportion columns found in ", path, call. = FALSE)
  }
  df[state_cols] <- lapply(df[state_cols], function(x) as.numeric(as.character(x)))

  unique_id <- paste(df$study, df$sample_id, sep = "::")
  state_matrix <- data.frame(sample_id = unique_id, df[state_cols], check.names = FALSE)
  metadata <- data.frame(
    sample_id = unique_id,
    sid = as.character(df$sample_id),
    patient_id = as.character(df$pid),
    response = as.character(df$response),
    cancer_type = as.character(df$study),
    cohort = as.character(df$study),
    regimen = as.character(df$treatment),
    treatment = as.character(df$treatment),
    modality = "bulk",
    source_file = basename(path),
    stringsAsFactors = FALSE
  )

  list(state_matrix = state_matrix, metadata = metadata, state_cols = state_cols)
}

# Use the four configured deconvolution files; retain states shared across files.
# Returns the bulk matrix, metadata and manifest, and writes all three to paths$processed.
build_bulk_inputs_from_deconv <- function(paths) {
  files <- paths$source_bulk
  manifest <- data.frame(
    source_file = basename(files),
    source_path = files,
    present = file.exists(files),
    stringsAsFactors = FALSE
  )

  if (length(files) == 0) {
    write_csv_safe(manifest, paths$processed$cohort_manifest)
    return(list(bulk = NULL, metadata = NULL, manifest = manifest))
  }

  parsed <- lapply(files, read_deconv_file)
  common_states <- Reduce(intersect, lapply(parsed, `[[`, "state_cols"))
  if (length(common_states) == 0) {
    stop("No common numeric state columns across deconvolution cohort files.", call. = FALSE)
  }

  bulk <- do.call(rbind, lapply(parsed, function(x) x$state_matrix[, c("sample_id", common_states), drop = FALSE]))
  metadata <- do.call(rbind, lapply(parsed, `[[`, "metadata"))

  manifest$n_samples <- vapply(parsed, function(x) nrow(x$state_matrix), integer(1))
  manifest$n_state_columns <- vapply(parsed, function(x) length(x$state_cols), integer(1))
  manifest$n_common_state_columns <- length(common_states)

  write_csv_safe(bulk, paths$processed$bulk_state_matrix)
  write_csv_safe(metadata, paths$processed$metadata)
  write_csv_safe(manifest, paths$processed$cohort_manifest)

  list(bulk = bulk, metadata = metadata, manifest = manifest)
}

# Read pooled CD4 or CD8 state proportions with cohort, sample and response fields.
# Missing inputs return NULL. Missing required columns or state features raise an error.
read_sc_atlas_table <- function(path, compartment) {
  if (!file.exists(path)) return(NULL)
  df <- read_table_auto(path, required = TRUE)
  names(df) <- clean_colnames(names(df))
  names(df) <- sub("^atlasprop_", "", names(df))
  names(df) <- sub("^response_bin$", "response_binary", names(df))

  required <- c("cohort", "sampleid", "response_status")
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop("Missing columns in ", basename(path), ": ", paste(missing, collapse = ", "), call. = FALSE)
  }

  state_prefix <- paste0("^", tolower(compartment), "_")
  state_cols <- names(df)[grepl(state_prefix, names(df), ignore.case = TRUE)]
  state_cols <- state_cols[!grepl("(^|_)na$", state_cols, ignore.case = TRUE)]
  if (length(state_cols) == 0) {
    stop("No ", compartment, " atlas-state columns found in ", basename(path), call. = FALSE)
  }

  df[state_cols] <- lapply(df[state_cols], function(x) as.numeric(as.character(x)))
  keep <- unique(c("cohort", "sampleid", "response_status", "response_binary", state_cols))
  df[, keep[keep %in% names(df)], drop = FALSE]
}

# Join the CD4 and CD8 tables on cohort, sample and response as in the archive.
# Return and write the single-cell matrix and metadata. Absent state measurements are filled with zero.
build_single_cell_inputs_from_atlas <- function(paths) {
  cd8 <- read_sc_atlas_table(paths$source_sc$cd8, "cd8")
  cd4 <- read_sc_atlas_table(paths$source_sc$cd4, "cd4")
  if (is.null(cd8) && is.null(cd4)) {
    return(list(sc = NULL, metadata = NULL))
  }

  if (!is.null(cd8) && !is.null(cd4)) {
    meta_cols <- c("cohort", "sampleid", "response_status", "response_binary")
    cd8_states <- setdiff(names(cd8), meta_cols)
    cd4_states <- setdiff(names(cd4), meta_cols)
    merged <- merge(
      cd8[, c(meta_cols[meta_cols %in% names(cd8)], cd8_states), drop = FALSE],
      cd4[, c(meta_cols[meta_cols %in% names(cd4)], cd4_states), drop = FALSE],
      by = c("cohort", "sampleid", "response_status"),
      all = TRUE,
      suffixes = c("_cd8meta", "_cd4meta")
    )
    if ("response_binary_cd8meta" %in% names(merged) && !("response_binary" %in% names(merged))) {
      merged$response_binary <- merged$response_binary_cd8meta
    }
    if ("response_binary_cd4meta" %in% names(merged)) {
      merged$response_binary[is.na(merged$response_binary)] <- merged$response_binary_cd4meta[is.na(merged$response_binary)]
    }
    merged$response_binary_cd8meta <- NULL
    merged$response_binary_cd4meta <- NULL
  } else {
    merged <- cd8 %||% cd4
  }

  state_cols <- setdiff(names(merged), c("cohort", "sampleid", "response_status", "response_binary"))
  state_cols <- state_cols[!grepl("(^|_)na$", state_cols, ignore.case = TRUE)]
  merged[state_cols] <- lapply(merged[state_cols], function(x) {
    x <- as.numeric(as.character(x))
    x[is.na(x)] <- 0
    x
  })

  sample_id <- paste(merged$cohort, merged$sampleid, sep = "::")
  sc <- data.frame(sample_id = sample_id, merged[, state_cols, drop = FALSE], check.names = FALSE)
  metadata <- data.frame(
    sample_id = sample_id,
    sid = as.character(merged$sampleid),
    patient_id = as.character(merged$sampleid),
    response = as.character(merged$response_status),
    response_binary = merged$response_binary %||% NA,
    cancer_type = as.character(merged$cohort),
    cohort = as.character(merged$cohort),
    regimen = "single_cell_atlas",
    treatment = "single_cell_atlas",
    modality = "single_cell",
    source_file = "Liu_Yost_pooled_atlas_proportions_table.csv;Liu_Yost_pooled_CD4_atlas_proportions_table.csv",
    stringsAsFactors = FALSE
  )

  write_csv_safe(sc, paths$processed$sc_state_matrix)
  write_csv_safe(metadata, paths$processed$sc_metadata)
  list(sc = sc, metadata = metadata)
}

# Stack bulk and single-cell rows on the union of state columns, filling absent columns with zero.
# Return and write the combined state matrix and metadata; upstream checks enforce the six-cohort scope.
combine_response_prediction_inputs <- function(paths, bulk_build, sc_build) {
  matrices <- list()
  metas <- list()
  if (!is.null(bulk_build$bulk)) {
    matrices$bulk <- bulk_build$bulk
    metas$bulk <- bulk_build$metadata
  }
  if (!is.null(sc_build$sc)) {
    matrices$single_cell <- sc_build$sc
    metas$single_cell <- sc_build$metadata
  }
  if (length(matrices) == 0) return(list(matrix = NULL, metadata = NULL))

  all_states <- Reduce(union, lapply(matrices, function(x) setdiff(names(x), "sample_id")))
  combined <- do.call(rbind, lapply(names(matrices), function(nm) {
    x <- matrices[[nm]]
    missing <- setdiff(all_states, names(x))
    for (col in missing) x[[col]] <- 0
    x[, c("sample_id", all_states), drop = FALSE]
  }))
  all_meta_cols <- Reduce(union, lapply(metas, names))
  metadata <- do.call(rbind, lapply(metas, function(x) {
    missing <- setdiff(all_meta_cols, names(x))
    for (col in missing) x[[col]] <- NA
    x[, all_meta_cols, drop = FALSE]
  }))

  write_csv_safe(combined, paths$processed$response_state_matrix)
  write_csv_safe(metadata, paths$processed$response_metadata)
  list(matrix = combined, metadata = metadata)
}
