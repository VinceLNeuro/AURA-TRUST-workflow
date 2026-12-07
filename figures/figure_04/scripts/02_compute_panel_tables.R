# Compute Figure 4A and 4C–E statistics from the shared response effects.
# Reads the step 01 table, Figure 3E baseline matrix, and cohort_metadata_used.csv.
# Writes panel source tables under figures/figure_04/output/tables/.
# From the workflow root: Rscript figures/figure_04/scripts/02_compute_panel_tables.R
# Methods: SanikaPaper/data/fig4_panels.R; VS/analysis/pan_cohort/01_run_pan_cohort_analyses.R.

########## 1. Load inputs and settings ########## 
figure_dir <- "figures/figure_04"
tables <- file.path(figure_dir, "output", "tables")
baseline_file <- "figures/figure_03/output/projection/tables/fig3E_cohort_cd8_composition_similarity.csv"
source(file.path(figure_dir, "R", "fig4_methods.R"))
effects <- read.csv(file.path(tables, "fig4_cohort_state_effects.csv"))
metadata <- read.csv(file.path(figure_dir, "data", "cohort_metadata_used.csv"))
baseline <- as.matrix(read.csv(baseline_file, row.names = 1, check.names = FALSE))
stopifnot(identical(rownames(baseline), colnames(baseline)), isSymmetric(baseline))
seed <- 6101
n_sign_flips <- 100000
n_boot <- 10000
n_permutations <- 9999


########## 2. A: compare two measures of similarity for each distinct pair of CD8 cohorts ########## 
similarity <- fig4_similarity(effects, baseline) #calculate response similarity
response <- similarity$response

delta <- response - similarity$baseline
edge <- upper.tri(delta)
ij <- which(edge, arr.ind = TRUE)
# convert to per-edge in one row [pairs creates one dot per plot]
pairs <- data.frame(cohort_1 = rownames(delta)[ij[, 1]], cohort_2 = colnames(delta)[ij[, 2]],
                    baseline = similarity$baseline[edge], response = response[edge],
                    difference = delta[edge])
stopifnot(nrow(pairs) == 55)

# mean response - baseline
observed <- mean(pairs$difference)

#### Permutation test with bootstrapping estimation ####
# One independent sign flip per pair (each rep multiply diff by +1/-1) 
# Create reference distribution under the assumption that either sign is equally plausible for each pair. 
# The alternative is response similarity > baseline.
set.seed(seed)
null <- replicate(n_sign_flips, mean(pairs$difference * sample(c(-1, 1), nrow(pairs), replace = TRUE)))

# Resample cohort indices to retain dependence among pairs sharing a cohort.
boot <- replicate(n_boot, {
  ids <- sample.int(nrow(delta), replace = TRUE)
  mean(delta[ids, ids][edge])
})
ci <- quantile(boot, c(.025, .975), names = FALSE)

summary_a <- data.frame(mean_delta = observed, ci_low = ci[1], ci_high = ci[2],
                        p_value = (1 + sum(null >= observed)) / (1 + n_sign_flips))

write.csv(pairs, file.path(tables, "fig4A_cohort_pairs.csv"), row.names = FALSE)
write.csv(summary_a, file.path(tables, "fig4A_inference.csv"), row.names = FALSE)


########## 3. C/E: pool CD8 Hedges' g separately within the five prespecified cohort sets ##########
# DerSimonian–Laird random-effects meta-analysis for a single cell state (z), per cohort set,
#   combining effect sizes across multiple patient cohorts into one overall standardized effect size (Hedges' g).
# - Input rows contain d and both group sizes.
# - Returns one random-effects Hedges' g estimate, SE, and 95% CI, or NULL when no fit is possible.
pooled <- fig4_pooled(effects)
pool_rows <- lapply(names(pooled), function(group) {
  data.frame(cohort_set = group, pooled[[group]], row.names = NULL)
})
write.csv(do.call(rbind, pool_rows), file.path(tables, "fig4CE_pooled_effects.csv"), row.names = FALSE)


########## 4. D: original vegan analysis, with metadata order and factor order preserved for permutations ##########
stopifnot(!anyDuplicated(metadata$cohort), setequal(metadata$cohort, rownames(response)))

states_by_cohort <- effect_matrix(subset(effects, compartment == "CD8"))
states_by_cohort <- states_by_cohort[, metadata$cohort, drop = FALSE]
rho <- cor(states_by_cohort, method = "spearman", use = "pairwise.complete.obs")
rho[!is.finite(rho)] <- 0
diag(rho) <- 1
distance <- as.dist(1 - rho)

factors <- c(cancer = "Cancer type", therapy = "Therapy", modality = "Modality",
             tissue = "Tissue", sampling_time = "Sampling time")
stopifnot(all(names(factors) %in% names(metadata)), !anyNA(metadata[names(factors)]))

# Permutational ANOVA: measure how much each cohort-level characteristic 
#   (such as cancer type, therapy regimen, or sequencing platform) explains the 
#   overall variation in cell-state composition or effect-size profiles (distance) 
#   across patient cohorts.
permanova <- list()
set.seed(seed)
for (variable in names(factors)) {
  # Tests one metadata factor at a time against a precomputed pairwise distance matrix (distance) between cohorts
  formula <- reformulate(variable, response = "distance") #e.g., distance ~ cancer
  fit <- vegan::adonis2(formula, data = metadata, permutations = n_permutations, by = NULL)
  df <- fit$Df[1]
  r2 <- fit$R2[1]
  n <- nrow(metadata)
  permanova[[variable]] <- data.frame(
    label = factors[[variable]], df = df, n_cohorts = n, r2 = r2,
    # Adjusted R2 using Wherry's formula
    adjusted = 1 - (1 - r2) * (n - 1) / (n - df - 1),
    pseudo_F = fit$F[1], p = fit[["Pr(>F)"]][1]
  )
}
write.csv(do.call(rbind, permanova), file.path(tables, "fig4D_permanova.csv"), row.names = FALSE)
