# Assemble the sample-by-state matrix for the Figure 5 response models.
# Inputs: Figure 3 inventory, IMvigor210 profiles and six locked single-cell profiles.
# Outputs: expanded_CD8_prediction_matrix.csv/.rds and expanded_cohort_inventory.csv.
# Run from the workflow root: Rscript figures/figure_05/scripts/01_build_prediction_matrix.R

# 1. Input and output directories
processed <- "figures/figure_03/output/projection/processed"
bulk_dir <- "figures/figure_03/output/bulk/harmonized"
sc_dir <- "figures/prepare_cd8_cohorts/harmonized_single_cell_mapping"
tables <- "figures/figure_05/output/tables"
dir.create(tables, recursive = TRUE, showWarnings = FALSE)
sc_cohorts <- c("Liu", "Yost", "17169-sc", "VIG", "Sade", "Huuhtanen")
historical_bulk <- c("17_169", "Aust", "Gide", "Riaz")

# Read a profile or metadata CSV and standardize its headers.
read_profile <- function(directory, filename) {
  dat <- read.csv(file.path(directory, filename), check.names = FALSE,
                  stringsAsFactors = FALSE, colClasses = c(sample_id = "character"))
  names(dat) <- tolower(gsub("[^A-Za-z0-9]+", "_", names(dat)))
  names(dat) <- gsub("(^_+|_+$)", "", names(dat))
  stopifnot(!anyDuplicated(names(dat)), "sample_id" %in% names(dat),
            !anyNA(dat$sample_id), !anyDuplicated(dat$sample_id))
  dat
}

# Return metadata plus the 14 CD8 state fractions for each sample.
# - Negative/Nonfinite entries become zero, positive rows sum to one, and an
# all-zero row stays zero. Require all expected numeric state columns.
close_profiles <- function(dat, states) {
  stopifnot(all(states %in% names(dat)),
            all(vapply(dat[states], is.numeric, logical(1))))
  x <- as.matrix(dat[states])
  x[!is.finite(x) | x < 0] <- 0
  total <- rowSums(x)
  positive <- total > 0
  x[positive, ] <- x[positive, , drop = FALSE] / total[positive]
  dat[states] <- x
  dat[, c("sample_id", "cohort", "modality", "response_binary", states)]
}

# 2. Four historical bulk cohorts in the Figure 3 inventory
features <- read_profile(processed, "response_prediction_state_matrix.csv")
metadata <- read_profile(processed, "response_prediction_metadata.csv")
states <- grep("^cd8_", names(features), value = TRUE)
stopifnot(length(states) == 14)
bulk <- metadata[metadata$modality == "bulk", , drop = FALSE]
stopifnot(setequal(bulk$cohort, historical_bulk), all(bulk$sample_id %in% features$sample_id))
bulk <- merge(bulk, features, by = "sample_id")
status <- tolower(bulk$response)
bulk$response_binary <- ifelse(status %in% c("r", "responder"), 1,
                               ifelse(status %in% c("nr", "nonresponder", "non-responder"), 0, NA_integer_))
bulk <- close_profiles(bulk[!is.na(bulk$response_binary), ], states)

# 3. Add IMvigor210 plus the six harmonized single-cell cohorts
im <- read_profile(bulk_dir, "IMvigor210_CD8_state_proportions.csv")
clinical <- read_profile(bulk_dir, "IMvigor210_metadata.csv")
im <- merge(im, clinical[c("sample_id", "response_binary")], by = "sample_id")
im$cohort <- "IMvigor210"
im$modality <- "bulk"
profiles <- list(bulk, close_profiles(im, states))
for (cohort in sc_cohorts) {
  filename <- paste0(gsub("-", "_", cohort), "_CD8_baseline_proportions.csv")
  sc <- read_profile(sc_dir, filename)
  stopifnot(all(sc$cohort == cohort), all(sc$modality == "single_cell"))
  profiles[[cohort]] <- close_profiles(sc, states)
}
# names(profiles)

# 4. Preserve script 29's sample order for seeded folds and model fitting
dat <- do.call(rbind, profiles)
dat <- dat[order(dat$cohort, dat$sample_id), ]
stopifnot(setequal(dat$cohort, c(historical_bulk, "IMvigor210", sc_cohorts)),
          !anyDuplicated(dat[c("cohort", "sample_id")]), all(dat$response_binary %in% 0:1))
dat$response <- ifelse(dat$response_binary == 1, "R", "NR")

#### SAVE ####
saveRDS(dat, file.path(tables, "expanded_CD8_prediction_matrix.rds"))
write.csv(dat, file.path(tables, "expanded_CD8_prediction_matrix.csv"), row.names = FALSE)
inventory <- aggregate(cbind(n = rep(1, nrow(dat)),  #aggregate adds up; this is nrow (sample size)
                             responders = dat$response_binary,
                             nonresponders = 1 - dat$response_binary),
                       dat[c("cohort", "modality")], sum)
write.csv(inventory, file.path(tables, "expanded_cohort_inventory.csv"), row.names = FALSE)
