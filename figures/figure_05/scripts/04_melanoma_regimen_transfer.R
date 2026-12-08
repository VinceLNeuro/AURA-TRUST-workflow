# Predict melanoma response within monotherapy and across regimen groups for D/E.
# Inputs: step 01 CD8 matrix and data/Fig4DE_cohort_context_annotations.csv.
# Outputs: eligibility/group audit, sample predictions and cohort metrics in output/tables/.
# Run: Rscript figures/figure_05/scripts/04_melanoma_regimen_transfer.R

# 1. Restrict to independent melanoma cohorts and assign study regimen
source("figures/figure_05/R/transfer_methods.R")
for (package in c("glmnet", "e1071")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing model package: ", package)
}
out_dir <- "figures/figure_05/output/tables"
dat <- read.csv(file.path(out_dir, "expanded_CD8_prediction_matrix.csv"), check.names = FALSE)
ctx <- read.csv("figures/figure_05/data/Fig4DE_cohort_context_annotations.csv", check.names = FALSE)
stopifnot(!anyDuplicated(ctx$cohort), all(dat$cohort %in% ctx$cohort))

fit_seed <- 5201
inference_seed <- 5202
n_resamples <- 1000
set.seed(fit_seed)

states <- grep("^cd8_", names(dat), value = TRUE)
dat$response_binary <- as.integer(dat$response_binary)
dat <- dat[dat$cohort != "17_169", , drop = FALSE]
dat <- merge(dat, ctx[, c("cohort", "Display name", "Cancer type", "Treatment regimen")],
             by = "cohort", all.x = TRUE, sort = FALSE)

# Subset to only melanoma
dat <- dat[dat$`Cancer type` == "Melanoma", , drop = FALSE]
dat$treatment_group <- ifelse(dat$`Treatment regimen` == "Anti-PD-1",
                              "Anti-PD-1 only", "Combination / mixed-arm")
audit <- unique(dat[, c("cohort", "Display name", "modality", "Cancer type",
                        "Treatment regimen", "treatment_group")])
audit <- audit[order(audit$treatment_group, audit$cohort), ]
write.csv(audit, file.path(out_dir, "melanoma_treatment_cohort_audit.csv"), row.names = FALSE)

# 2. Use fixed lambda = 0.1 (logistic) and cost = 1 (linear SVM)

# Predict one held-out target with only the listed training cohorts. 
# Return one row per target sample including source names, or NULL if either class is absent.
run_target <- function(target, training_cohorts, contrast, direction, method, representation) {
  test <- dat[dat$cohort == target, , drop = FALSE]
  train <- dat[dat$cohort %in% training_cohorts, , drop = FALSE]
  if (length(unique(train$response_binary)) < 2 || length(unique(test$response_binary)) < 2) return(NULL)
  score <- fit_predict(method, train, test, representation, default_for(method))
  data.frame(sample_id = test$sample_id, target_cohort = target,
             target_name = test$`Display name`, target_treatment = test$`Treatment regimen`,
             target_group = test$treatment_group, response_binary = test$response_binary,
             predicted_probability = score, contrast = contrast, direction = direction,
             method = method, representation = representation,
             n_train = nrow(train), n_source_cohorts = length(unique(train$cohort)),
             source_cohorts = paste(unique(train$cohort), collapse = ";"),
             stringsAsFactors = FALSE)
}

anti <- unique(dat$cohort[dat$treatment_group == "Anti-PD-1 only"])
combo <- unique(dat$cohort[dat$treatment_group == "Combination / mixed-arm"])
stopifnot(setequal(anti, c("Aust", "Riaz")),
          setequal(combo, c("17169-sc", "Gide", "Huuhtanen", "Sade", "VIG")))

methods <- c("ridge", "elastic_net", "svm_linear")
representations <- c("proportion", "clr")
rows <- list()
ii <- 0
for (repr in representations) {
  for (method in methods) {
    # Strictly within anti-PD-1: Lee -> Riaz and Riaz -> Lee.
    for (target in anti) {
      ii <- ii + 1
      rows[[ii]] <- run_target(target, setdiff(anti, target),
                               "Within anti-PD-1 only", "Anti-PD-1 -> anti-PD-1",
                               method, repr)
    }
    # Cross-treatment: all cohorts in the opposite treatment group are sources.
    for (target in combo) {
      ii <- ii + 1
      rows[[ii]] <- run_target(target, anti,
                               "Between treatment groups", "Anti-PD-1 -> combination",
                               method, repr)
    }
    for (target in anti) {
      ii <- ii + 1
      rows[[ii]] <- run_target(target, combo,
                               "Between treatment groups", "Combination -> anti-PD-1",
                               method, repr)
    } 
  }
}
pred <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
write.csv(pred, file.path(out_dir, "melanoma_treatment_transfer_predictions.csv"), row.names = FALSE)

# 3. Stratified 95% bootstrap intervals followed by one-sided permutation tests.
# Keep all representations and the original group order for the seeded draws.
set.seed(inference_seed)
keys <- interaction(pred$contrast, pred$direction, pred$method,
                    pred$representation, pred$target_cohort, drop = TRUE)
metrics <- do.call(rbind, lapply(split(pred, keys), function(z) {
  y <- z$response_binary
  p <- z$predicted_probability
  a <- auc_rank(y, p)
  pos <- which(y == 1)
  neg <- which(y == 0)
  boot <- replicate(n_resamples, {
    jj <- c(sample(pos, length(pos), TRUE), sample(neg, length(neg), TRUE))
    auc_rank(y[jj], p[jj])
  })
  null <- replicate(n_resamples, auc_rank(sample(y, replace = FALSE), p))
  data.frame(contrast = z$contrast[1], direction = z$direction[1],
             method = z$method[1], representation = z$representation[1],
             target_cohort = z$target_cohort[1], target_name = z$target_name[1],
             target_treatment = z$target_treatment[1], n = nrow(z),
             responders = sum(y == 1), nonresponders = sum(y == 0), auc = a,
             auc_ci_low = unname(quantile(boot, .025)),
             auc_ci_high = unname(quantile(boot, .975)),
             average_precision = average_precision(y, p), brier = mean((y - p)^2),
             permutation_p = (1 + sum(null >= a)) / (n_resamples + 1L))
}))
rownames(metrics) <- NULL
metrics$permutation_q <- ave(metrics$permutation_p, metrics$contrast,
                             metrics$method, metrics$representation,
                             FUN = function(x) p.adjust(x, "BH"))
write.csv(metrics, file.path(out_dir, "melanoma_treatment_transfer_metrics.csv"), row.names = FALSE)
