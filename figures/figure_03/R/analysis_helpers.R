# Select states and encode response for the D/F projection plots.
# Source via the Figure 3 scripts from the AURA-TRUST-workflow root.
# Adapted from VS/analysis/signature_bulk_extension/R/analysis_helpers.R.
# Inputs, return values and file outputs are described at each function.

# Return the features from an ID-plus-state table; assumes sample_id is its only non-state column.
state_columns <- function(df) {
  setdiff(names(df), "sample_id")
}

# Map the supported response labels to 1/0 for plotting; unknown labels return NA.
binary_response <- function(x) {
  y <- tolower(trimws(as.character(x)))
  ifelse(y %in% c("r", "responder", "response", "responding", "benefit", "clinical_benefit", "cb", "cr", "pr"),
         1,
         ifelse(y %in% c("nr", "nonresponder", "non_responder", "no_response", "non_response",
                         "no_benefit", "ncb", "sd", "pd", "progressive_disease"),
                0, NA_real_))
}
