# Generate within-cohort response predictions and the AUCs used in Figure 5A/C.
# Input: step 01 expanded_CD8_prediction_matrix.rds. 
# Outputs: predictions, failures, per-repeat metrics and expanded_method_performance.csv in output/tables/.
# Run: Rscript figures/figure_05/scripts/02_within_cohort_cv.R

# 1. Load cohort data and the original model families in their fitting order
source("figures/figure_05/R/within_cohort.R")
out_dir <- "figures/figure_05/output/tables"
dat <- readRDS(file.path(out_dir, "expanded_CD8_prediction_matrix.rds"))

states <- grep("^cd8_", names(dat), value = TRUE)
stopifnot(length(states) == 14, all(dat$response %in% c("R", "NR")))
packages <- c("glmnet", "MASS", "class", "rpart", "nnet", "ranger", "e1071")
for (package in packages) {
  if (!requireNamespace(package, quietly = TRUE)) stop("Missing model package: ", package)
}
methods <- c("logistic", "ridge_logistic", "lasso_logistic", "elastic_net_logistic",
             "lda", "qda", "knn_3", "knn_5", "decision_tree", "neural_net",
             "ranger_rf", "svm_radial", "svm_linear", "naive_bayes")

# 2. Repeated stratified CV within each cohort
set.seed(2901)
bench <- benchmark_within_cohort_methods(
  dat[c("sample_id", states)], dat[c("sample_id", "cohort", "modality", "response")],
  methods = methods, k = 5, repeats = 5, min_class_n = 3, seed = 2901
)
pred <- bench$predictions
stopifnot(nrow(pred) > 0)
write.csv(pred, file.path(out_dir, "expanded_cv_predictions.csv"), row.names = FALSE)
write.csv(bench$failures, file.path(out_dir, "expanded_model_failures.csv"), row.names = FALSE)

# 3. Calculate an AUC across held-out samples within each repeat, then average
# finite repeat-level AUCs for each cohort and method.
repeat_perf <- do.call(rbind, lapply(
  split(pred, paste(pred$cohort, pred$method, pred$repeat_id, sep = "||")),
  function(z) {
    m <- classification_metrics(z$response_binary,
                                z$predicted_response_probability)
    data.frame(cohort = z$cohort[1], method = z$method[1],
               repeat_id = z$repeat_id[1], n = nrow(z), auc = m$auc,
               balanced_accuracy = m$balanced_accuracy, brier = m$brier)
  }))
write.csv(repeat_perf,
          file.path(out_dir, "expanded_repeat_level_method_performance.csv"),
          row.names = FALSE)

perf <- do.call(rbind, lapply(
  split(repeat_perf, paste(repeat_perf$cohort, repeat_perf$method, sep = "||")),
  function(z) {
    z <- z[is.finite(z$auc), , drop = FALSE]
    if (!nrow(z)) return(NULL)
    data.frame(
      cohort = z$cohort[1], method = z$method[1],
      n_repeats = nrow(z), auc = mean(z$auc),
      auc_sd = if (nrow(z) > 1) sd(z$auc) else NA_real_,
      auc_min = min(z$auc), auc_max = max(z$auc),
      balanced_accuracy = mean(z$balanced_accuracy, na.rm = TRUE),
      brier = mean(z$brier, na.rm = TRUE)
    )
  }))
rownames(perf) <- NULL
write.csv(perf, file.path(out_dir, "expanded_method_performance.csv"),
          row.names = FALSE)
