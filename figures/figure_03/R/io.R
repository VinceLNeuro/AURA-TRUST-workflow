# Read study tables and the combined projection inputs.
# Source via the Figure 3 scripts from the AURA-TRUST-workflow root.
# Adapted from VS/analysis/signature_bulk_extension/R/io.R.
# Inputs, return values and file outputs are described at each function.

sample_id_aliases <- c(
  "sample_id", "sampleid", "sample", "sample_name", "sample_barcode",
  "patient_sample", "patient_id", "patient", "subject_id", "subject",
  "donor_id", "donor", "id"
)

# Read the table at path by extension. An optional missing path returns NULL.
read_table_auto <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop("Missing required input: ", path, call. = FALSE)
    return(NULL)
  }

  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("csv", "txt")) {
    return(read.csv(path, check.names = FALSE, stringsAsFactors = FALSE))
  }
  if (ext %in% c("tsv", "tab")) {
    return(read.delim(path, check.names = FALSE, stringsAsFactors = FALSE))
  }
  if (ext == "rds") {
    return(readRDS(path))
  }

  stop("Unsupported input extension for ", path, ". Use csv, tsv, txt, or rds.", call. = FALSE)
}

# Return the first matching sample-ID column in df, falling back to its first column.
detect_sample_column <- function(df) {
  original <- names(df)
  cleaned <- clean_colnames(original)
  idx <- match(sample_id_aliases, cleaned, nomatch = 0)
  idx <- idx[idx > 0]
  if (length(idx) > 0) return(original[idx[1]])
  original[1]
}

# Read sample IDs and numeric state columns from path. Reject blank or duplicated IDs.
read_state_matrix <- function(path, matrix_name = basename(path), required = TRUE) {
  df <- read_table_auto(path, required = required)
  if (is.null(df)) return(NULL)
  if (!is.data.frame(df)) stop(matrix_name, " must load as a data.frame.", call. = FALSE)
  if (ncol(df) < 2) stop(matrix_name, " must contain sample IDs and at least one state column.", call. = FALSE)

  sample_col <- detect_sample_column(df)
  sample_id <- trimws(as.character(df[[sample_col]]))
  if (any(is.na(sample_id) | sample_id == "")) {
    stop(matrix_name, " contains blank sample identifiers in column ", sample_col, ".", call. = FALSE)
  }
  if (anyDuplicated(sample_id)) {
    duplicated_ids <- unique(sample_id[duplicated(sample_id)])
    stop(matrix_name, " contains duplicate sample IDs: ", paste(head(duplicated_ids, 10), collapse = ", "), call. = FALSE)
  }

  state_df <- df[, setdiff(names(df), sample_col), drop = FALSE]
  numeric_state <- vapply(state_df, function(x) {
    suppressWarnings(all(is.na(x) | !is.na(as.numeric(as.character(x)))))
  }, logical(1))

  dropped <- names(state_df)[!numeric_state]
  if (length(dropped) > 0) {
    warning(matrix_name, " dropped non-numeric state columns: ", paste(dropped, collapse = ", "), call. = FALSE)
  }

  state_df <- state_df[, numeric_state, drop = FALSE]
  if (ncol(state_df) == 0) stop(matrix_name, " has no numeric atlas-state columns.", call. = FALSE)
  state_df[] <- lapply(state_df, function(x) as.numeric(as.character(x)))

  out <- data.frame(sample_id = sample_id, state_df, check.names = FALSE)
  attr(out, "source_path") <- path
  attr(out, "sample_column") <- sample_col
  attr(out, "dropped_columns") <- dropped
  out
}

# Read and standardize sample annotations. Blank IDs fail; duplicate IDs retain the first row.
read_metadata <- function(path, required = TRUE) {
  df <- read_table_auto(path, required = required)
  if (is.null(df)) return(NULL)
  if (!is.data.frame(df)) stop("Metadata must load as a data.frame.", call. = FALSE)
  if (ncol(df) < 2) stop("Metadata must contain sample IDs and at least one annotation column.", call. = FALSE)

  names(df) <- clean_colnames(names(df))
  sample_col <- detect_sample_column(df)
  names(df)[names(df) == sample_col] <- "sample_id"
  df$sample_id <- trimws(as.character(df$sample_id))

  alias_map <- list(
    response = c("response", "responder_status", "response_status", "benefit", "clinical_benefit", "ici_response"),
    cancer_type = c("cancer_type", "tumor_type", "indication", "disease", "histology"),
    cohort = c("cohort", "study", "dataset", "source"),
    regimen = c("regimen", "treatment", "therapy", "treatment_regimen", "drug", "ici_regimen"),
    modality = c("modality", "data_modality", "assay")
  )

  for (canonical in names(alias_map)) {
    hit <- intersect(alias_map[[canonical]], names(df))
    if (length(hit) > 0 && !(canonical %in% names(df))) {
      names(df)[names(df) == hit[1]] <- canonical
    }
  }

  if (any(is.na(df$sample_id) | df$sample_id == "")) {
    stop("Metadata contains blank sample identifiers.", call. = FALSE)
  }
  if (anyDuplicated(df$sample_id)) {
    duplicated_ids <- unique(df$sample_id[duplicated(df$sample_id)])
    warning("Metadata contains duplicate sample IDs; keeping first occurrence: ",
            paste(head(duplicated_ids, 10), collapse = ", "), call. = FALSE)
    df <- df[!duplicated(df$sample_id), , drop = FALSE]
  }
  df
}

# Read the two combined D/F tables from paths. Missing required files raise errors.
load_response_prediction_inputs <- function(paths, required = FALSE) {
  list(
    states = read_state_matrix(paths$processed$response_state_matrix, required = required),
    metadata = read_metadata(paths$processed$response_metadata, required = required)
  )
}
