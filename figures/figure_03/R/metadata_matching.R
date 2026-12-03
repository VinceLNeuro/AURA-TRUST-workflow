# Match projection inputs by sample identifier.
# Source via the Figure 3 scripts from the AURA-TRUST-workflow root.
# Adapted from VS/analysis/signature_bulk_extension/R/metadata_matching.R.
# Inputs, return values and file outputs are described at each function.

# Align metadata to state_matrix by sample_id; optionally retry unmatched IDs after normalization.
# Returns the matched rows and counts of matched/unmatched IDs for the caller's diagnostic table.
match_metadata <- function(state_matrix, metadata, dataset_name = "dataset", allow_normalized = TRUE) {
  if (is.null(state_matrix) || is.null(metadata)) {
    return(list(
      data = state_matrix,
      metadata = metadata,
      diagnostics = data.frame(
        dataset = dataset_name,
        n_matrix = if (is.null(state_matrix)) NA_integer_ else nrow(state_matrix),
        n_metadata = if (is.null(metadata)) NA_integer_ else nrow(metadata),
        n_exact_matches = NA_integer_,
        n_final_matches = NA_integer_,
        n_unmatched_matrix = NA_integer_,
        n_unmatched_metadata = NA_integer_,
        match_mode = NA_character_,
        stringsAsFactors = FALSE
      )
    ))
  }

  stopifnot("sample_id" %in% names(state_matrix), "sample_id" %in% names(metadata))

  exact <- match(state_matrix$sample_id, metadata$sample_id)
  use_idx <- exact
  match_mode <- "exact"

  if (allow_normalized && any(is.na(use_idx))) {
    matrix_norm <- normalize_sample_id(state_matrix$sample_id)
    meta_norm <- normalize_sample_id(metadata$sample_id)
    duplicated_meta_norm <- unique(meta_norm[duplicated(meta_norm)])

    if (length(duplicated_meta_norm) == 0) {
      norm_idx <- match(matrix_norm, meta_norm)
      fill <- is.na(use_idx) & !is.na(norm_idx)
      use_idx[fill] <- norm_idx[fill]
      if (any(fill)) match_mode <- "exact_plus_normalized"
    } else {
      warning(
        dataset_name,
        ": normalized metadata IDs are not unique; skipped normalized fallback for IDs: ",
        paste(head(duplicated_meta_norm, 10), collapse = ", "),
        call. = FALSE
      )
    }
  }

  matched <- !is.na(use_idx)
  matched_matrix <- state_matrix[matched, , drop = FALSE]
  matched_metadata <- metadata[use_idx[matched], , drop = FALSE]

  if (nrow(matched_matrix) > 0) {
    rownames(matched_matrix) <- NULL
    rownames(matched_metadata) <- NULL
  }

  unmatched_matrix <- setdiff(state_matrix$sample_id, matched_matrix$sample_id)
  unmatched_metadata <- setdiff(metadata$sample_id, matched_metadata$sample_id)

  diagnostics <- data.frame(
    dataset = dataset_name,
    n_matrix = nrow(state_matrix),
    n_metadata = nrow(metadata),
    n_exact_matches = sum(!is.na(exact)),
    n_final_matches = sum(matched),
    n_unmatched_matrix = length(unmatched_matrix),
    n_unmatched_metadata = length(unmatched_metadata),
    match_mode = match_mode,
    stringsAsFactors = FALSE
  )

  list(
    data = matched_matrix,
    metadata = matched_metadata,
    diagnostics = diagnostics,
    unmatched_matrix_sample_ids = unmatched_matrix,
    unmatched_metadata_sample_ids = unmatched_metadata
  )
}
