# Calculate responder-minus-nonresponder Cohen's d for each cohort and state.
# Inputs: Figure 3 inventory, harmonized bulk percentages, single-cell profiles.
# Output: figures/figure_04/output/tables/fig4_cohort_state_effects.csv.
# From the workflow root: Rscript figures/figure_04/scripts/01_build_cohort_effects.R
# Source: SanikaPaper/data/fig4_panels.R

# 1. Input directories and lineage-specific cohort eligibility
projection <- "figures/figure_03/output/projection/processed"
bulk_dir <- "figures/figure_03/output/bulk"
sc_dir <- "figures/prepare_cd8_cohorts/harmonized_single_cell_mapping"
tables <- "figures/figure_04/output/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
previous <- c("17_169", "Aust", "Gide", "Riaz")
single_cell <- list(CD4 = c("Liu", "Yost", "17169-sc"),
                    CD8 = c("Liu", "Yost", "17169-sc", "VIG", "Sade", "Huuhtanen"))

# Read an input CSV. Return a data frame with the archive's lower-case state names. 
# Stop if cleaning creates duplicates.
read_profile <- function(path) {
  x <- read.csv(path, check.names = FALSE)
  names(x) <- gsub("[^a-z0-9]+", "_", tolower(names(x)))
  if (anyDuplicated(names(x))) stop("Duplicate column names in ", path)
  x
}

# 2. Identify the 26 state columns and the response for each original bulk sample
clinical <- read_profile(file.path(projection, "response_prediction_metadata.csv"))
inventory <- read_profile(file.path(projection, "response_prediction_state_matrix.csv"))
if (!"response_binary" %in% names(clinical)) clinical$response_binary <- NA_integer_
missing <- is.na(clinical$response_binary)
if (any(missing) && "response" %in% names(clinical)) {
  lookup <- c(r = 1, responder = 1, response = 1, nr = 0, nonresponder = 0,
              "non-responder" = 0, non_response = 0, "non-response" = 0)
  clinical$response_binary[missing] <- lookup[tolower(clinical$response[missing])]
}
im_dir <- file.path(bulk_dir, "harmonized")
im_clinical <- read_profile(file.path(im_dir, "IMvigor210_metadata.csv"))
stopifnot(!anyDuplicated(im_clinical$sample_id))

# 3. Match samples, close each profile within lineage, and compute effects
results <- list()
for (lineage in names(single_cell)) {
  states <- grep(paste0("^", tolower(lineage), "_"), names(inventory), value = TRUE)
  expected <- c(CD4 = 12, CD8 = 14)
  stopifnot(length(states) == expected[[lineage]])
  for (cohort in sort(c(previous, "IMvigor210", single_cell[[lineage]]))) {
    if (cohort %in% previous) {
      profiles <- read_profile(file.path(bulk_dir, "harmonized_previous_bulk",
                                         paste0(cohort, "_deconv_harmonized_percent.csv")))
      meta <- clinical[clinical$cohort == cohort, , drop = FALSE]
      ids <- paste(cohort, profiles$sid, sep = "::")
      index <- match(meta$sample_id, ids)
      # One clinical row must identify exactly one profile.
      stopifnot(nrow(meta) > 0, !anyDuplicated(ids), !anyDuplicated(meta$sample_id), !anyNA(index))
      profiles <- profiles[index, , drop = FALSE]
      response <- meta$response_binary
    } else if (cohort == "IMvigor210") {
      profiles <- read_profile(file.path(im_dir, paste0(cohort, "_", lineage, "_state_proportions.csv")))
      stopifnot(!anyDuplicated(profiles$sample_id))
      response <- im_clinical$response_binary[match(profiles$sample_id, im_clinical$sample_id)]
    } else {
      filename <- paste0(gsub("-", "_", cohort), "_", lineage, "_baseline_proportions.csv")
      profiles <- read_profile(file.path(sc_dir, filename))
      response <- profiles$response_binary
    }
    stopifnot(length(response) == nrow(profiles), all(is.na(response) | response %in% 0:1),
              all(states %in% names(profiles)))
    x <- as.matrix(profiles[, states, drop = FALSE])
    stopifnot(is.numeric(x))
    x[!is.finite(x) | x < 0] <- 0
    totals <- rowSums(x)
    
    #### within lineage closure normalization ####
    x <- x / ifelse(totals > 0, totals, 1)
    
    #### calculate cohen's d ####
    # Exclude unknown outcomes. The denominator of d is the pooled within-group SD.
    r <- x[which(response == 1), , drop = FALSE]
    nr <- x[which(response == 0), , drop = FALSE]
    n1 <- nrow(r)
    n0 <- nrow(nr)
    if (min(n1, n0) < 2 || n1 + n0 < 6) stop("Insufficient outcomes for ", cohort, " ", lineage)
    pooled_sd <- sqrt(((n1 - 1) * apply(r, 2, var) + (n0 - 1) * apply(nr, 2, var)) /
                      (n1 + n0 - 2))
    # cohen's d
    effect <- (colMeans(r) - colMeans(nr)) / pooled_sd
    effect[pooled_sd == 0] <- NA_real_
    
    results[[paste(cohort, lineage)]] <- data.frame(
      cohort = cohort, compartment = lineage, state = states, n_response = n1,
      n_nonresponse = n0, mean_response = colMeans(r), mean_nonresponse = colMeans(nr),
      cohens_d = unname(effect), row.names = NULL
    )
  }
}
effects <- do.call(rbind, results)
stopifnot(nrow(effects) == 250, !anyDuplicated(effects[c("cohort", "compartment", "state")]))
write.csv(effects, file.path(tables, "fig4_cohort_state_effects.csv"), row.names = FALSE)
message("Saved ", nrow(effects), " cohort-by-state effects.")
