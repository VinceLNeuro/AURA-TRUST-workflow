# Fit the leave-one-cohort-out transfer models used in Figure 5B/C.
# Input: expanded_CD8_prediction_matrix.csv. Output: sample predictions and
# cohort-level metrics in figures/figure_05/output/tables/.
# Run: Rscript figures/figure_05/scripts/03_zero_shot_transfer.R

# 1. Load the expanded profiles and select independent cohorts
source("figures/figure_05/R/transfer_methods.R")
for (package in c("glmnet", "e1071")) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing model package: ", package)
}

tables <- "figures/figure_05/output/tables"
dat <- read.csv(file.path(tables, "expanded_CD8_prediction_matrix.csv"), check.names = FALSE)
states <- grep("^cd8_", names(dat), value = TRUE)
# Both Davar platforms come from the same trial. Retain its single-cell cohort.
dat <- dat[dat$cohort != "17_169", ]
stopifnot(length(states) == 14, length(unique(dat$cohort)) == 10,
          all(dat$response_binary %in% 0:1))

# Prespecified methods
methods <- c("ridge", "elastic_net", "svm_linear")

# Determines which cohorts can train the model
regimes <- c("all_source",     # LOO
             "same_modality",  # LOO + bulk to bulk or sc to sc
             "cross_modality") # LOO + cross

# Featurize input mat
representations <- c("proportion", "clr")

fit_seed <- 5103
inference_seed <- 5104
n_resamples <- 1000

# 2. Hold out one target cohort, tune on the sources, predict its samples
set.seed(fit_seed)
rows <- list()
for (representation in representations) {
  for (regime in regimes) {
    for (method in methods) {
      for (target in unique(dat$cohort)) {
        test <- dat[dat$cohort == target, ]
        train <- dat[dat$cohort != target, ]
        if (regime == "same_modality") train <- train[train$modality == test$modality[1], ]
        if (regime == "cross_modality") train <- train[train$modality != test$modality[1], ]
        if (nrow(train) < 10 || length(unique(train$response_binary)) < 2 ||
            length(unique(test$response_binary)) < 2) next
        
        #### LOO validation within training set ####
        tune <- tune_grouped(train, method, representation)
        
        score <- tryCatch(fit_predict(method, train, test, representation, tune$parameter),
                          error = function(e) {
                            warning(target, " / ", method, ": ", conditionMessage(e))
                            rep(NA_real_, nrow(test))
                          })
        rows[[length(rows) + 1]] <- data.frame(
          sample_id = test$sample_id, target_cohort = target, target_modality = test$modality,
          response_binary = test$response_binary, predicted_probability = score,
          regime = regime, method = method, representation = representation,
          selected_parameter = tune$parameter, inner_macro_auc = tune$inner_auc,
          n_inner_source_cohorts = tune$inner_folds, n_train = nrow(train),
          n_source_cohorts = length(unique(train$cohort)), excluded_source = ""
        )
      }
    }
  }
}
pred <- do.call(rbind, rows)
write.csv(pred, file.path(tables, "Fig5BC_zero_shot_predictions.csv"), row.names = FALSE)

# 3. Compute target AUC, a stratified bootstrap interval and a label-permutation P.
# Each null permutation keeps the scores fixed. BH correction is across targets
# within each model, training regime and representation.
# Return one row per target/model/regime/representation from sample predictions.
metric_rows <- function(pred, permutations = 1000, seed = 1) {
  set.seed(seed)
  keys <- interaction(pred$target_cohort, pred$regime, pred$method, pred$representation, drop = TRUE)
  out <- lapply(split(pred, keys), function(z) {
    y <- z$response_binary
    p <- z$predicted_probability
    a <- auc_rank(y, p)
    
    # Shuffles Y, while keep p fixed --> null distribution of AUC
    null <- replicate(permutations, auc_rank(sample(y, replace = FALSE), p))
    
    # Stratified bootstrap --> keeps both classes present --> AUC CI.
    pos <- which(y == 1)
    neg <- which(y == 0)
    boot <- replicate(permutations, {
      ii <- c(sample(pos, length(pos), TRUE), sample(neg, length(neg), TRUE))
      auc_rank(y[ii], p[ii])
    })
    data.frame(target_cohort = z$target_cohort[1], target_modality = z$target_modality[1],
               regime = z$regime[1], method = z$method[1], representation = z$representation[1],
               n = nrow(z), responders = sum(y == 1), nonresponders = sum(y == 0),
               
               auc = a, 
               auc_ci_low = unname(quantile(boot, .025, na.rm = TRUE)),
               auc_ci_high = unname(quantile(boot, .975, na.rm = TRUE)),
               
               average_precision = average_precision(y, p), brier = mean((y - p)^2),
               permutation_p = (1 + sum(null >= a, na.rm = TRUE)) / (1 + sum(is.finite(null))),
               selected_parameter = z$selected_parameter[1], inner_macro_auc = z$inner_macro_auc[1],
               n_source_cohorts = z$n_source_cohorts[1])
  })
  ans <- do.call(rbind, out)
  rownames(ans) <- NULL
  ans$permutation_p_bh <- ave(ans$permutation_p, ans$regime, ans$method, ans$representation,
                              FUN = function(x) p.adjust(x, "BH"))
  ans
}

metrics <- metric_rows(pred, permutations = n_resamples, seed = inference_seed)
write.csv(metrics, file.path(tables, "Fig5BC_zero_shot_metrics.csv"), row.names = FALSE)
