# Path, identifier and CSV utilities.
# Source via the Figure 3 scripts from the AURA-TRUST-workflow root.
# Adapted from VS/analysis/signature_bulk_extension/R/utils.R.
# Inputs, return values and file outputs are described at each function.

# Use y when x is absent or entirely missing; returns the selected value.
`%||%` <- function(x, y) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) y else x
}

# Write a progress message from text fragments; returns invisibly.
message_step <- function(...) {
  message("[sigNATURE bulk] ", paste0(..., collapse = ""))
}

# Create the directory at path when needed and return its path invisibly.
ensure_dir <- function(path) {
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
  }
  invisible(path)
}

# Create the Figure 3 output directories defined in paths.
ensure_output_dirs <- function(paths) {
  invisible(lapply(
    c(paths$processed_dir, paths$tables_dir, paths$fig5_dir),
    ensure_dir
  ))
}

# Convert column names to the archived lower-case, underscore-delimited keys.
clean_colnames <- function(x) {
  x <- trimws(x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("^_|_$", "", x)
  tolower(x)
}

# Standardize sample IDs for the optional metadata-matching fallback.
normalize_sample_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- gsub("^['\"]|['\"]$", "", x)
  x <- gsub("\\s+", "", x)
  toupper(x)
}

# Write a data frame to path with the archived CSV format and return the path.
write_csv_safe <- function(x, path, row.names = FALSE) {
  ensure_dir(dirname(path))
  write.csv(x, path, row.names = row.names, na = "")
  invisible(path)
}
