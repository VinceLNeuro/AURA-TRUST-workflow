# Within-cohort CV methods used by step 02. Source from that script.
# Inputs are numeric sample-by-state matrices and response labels. No files written.
# Extracted from VS analysis/signature_bulk_extension/R/ml_methods.R and analysis_helpers.R.

# Bound predicted probabilities away from 0 and 1. Return a numeric vector.
clip_prob <- function(x) {
  pmin(pmax(as.numeric(x), 1e-6), 1 - 1e-6)
}

# Replace missing train/test entries using **column medians** estimated on training rows.
# Return both matrices and medians. Entirely missing training columns use **zero**.
median_impute <- function(train_x, test_x) {
  meds <- apply(train_x, 2, stats::median, na.rm = TRUE)
  meds[is.na(meds)] <- 0
  for (j in seq_along(meds)) {
    train_x[is.na(train_x[, j]), j] <- meds[j]
    test_x[is.na(test_x[, j]), j] <- meds[j]
  }
  list(train = train_x, test = test_x, medians = meds)
}

# Center and scale both matrices using training statistics. Constant columns use scale one.
standardize_from_train <- function(train_x, test_x) {
  train_scaled <- scale(train_x)
  # store the mean and sd
  center <- attr(train_scaled, "scaled:center")
  scale_vals <- attr(train_scaled, "scaled:scale")
  scale_vals[is.na(scale_vals) | scale_vals == 0] <- 1
  train_scaled[!is.finite(train_scaled)] <- 0
  
  # Standardize test set using exact mean and sd from training set
  test_scaled <- sweep(test_x, 2, center, "-")
  test_scaled <- sweep(test_scaled, 2, scale_vals, "/")
  test_scaled[!is.finite(test_scaled)] <- 0
  list(train = as.matrix(train_scaled), test = as.matrix(test_scaled))
}

# Fit the named model on scaled training rows and binary labels; return held-out probabilities.
# Retains the archived tuning grids/defaults. Errors are recorded by the outer CV loop.
predict_method <- function(method, train_x, train_y, test_x) {
  train_y <- as.numeric(train_y)
  train_df <- data.frame(response = train_y, train_x, check.names = FALSE)
  test_df <- data.frame(test_x, check.names = FALSE)

  if (method == "logistic") {
    fit <- stats::glm(response ~ ., data = train_df, family = stats::binomial())
    return(clip_prob(stats::predict(fit, newdata = test_df, type = "response")))
  }

  if (method %in% c("ridge_logistic", "lasso_logistic", "elastic_net_logistic")) {
    alpha <- switch(method, ridge_logistic = 0, lasso_logistic = 1, elastic_net_logistic = 0.5)
    cv <- glmnet::cv.glmnet(train_x, train_y, family = "binomial", alpha = alpha,
                            nfolds = min(5, sum(train_y == 0), sum(train_y == 1)), #caps at 5 or smallest class
                            type.measure = "auc")
    return(clip_prob(as.numeric(stats::predict(cv, newx = test_x, s = "lambda.min", type = "response"))))
  }

  if (method == "lda") {
    fit <- MASS::lda(x = train_x, grouping = factor(train_y, levels = c(0, 1)))
    return(clip_prob(stats::predict(fit, test_x)$posterior[, "1"]))
  }

  if (method == "qda") {
    fit <- MASS::qda(x = train_x, grouping = factor(train_y, levels = c(0, 1)))
    return(clip_prob(stats::predict(fit, test_x)$posterior[, "1"]))
  }

  if (method %in% c("knn_3", "knn_5")) {
    k <- as.integer(sub("knn_", "", method))
    pred <- class::knn(train = train_x, test = test_x, cl = factor(train_y, levels = c(0, 1)), k = k, prob = TRUE)
    prob_win <- attr(pred, "prob")
    prob_1 <- ifelse(pred == "1", prob_win, 1 - prob_win)
    return(clip_prob(prob_1))
  }

  if (method == "decision_tree") {
    train_df$response <- factor(train_y, levels = c(0, 1))
    fit <- rpart::rpart(response ~ ., data = train_df, method = "class",
                        control = rpart::rpart.control(cp = 0.01, minsplit = 10))
    return(clip_prob(stats::predict(fit, newdata = test_df, type = "prob")[, "1"]))
  }

  if (method == "ranger_rf") {
    train_df$response <- factor(train_y, levels = c(0, 1))
    fit <- ranger::ranger(response ~ ., data = train_df, probability = TRUE,
                          num.trees = 500, min.node.size = 5, seed = 1)
    return(clip_prob(stats::predict(fit, data = test_df)$predictions[, "1"]))
  }

  if (method == "svm_radial") {
    train_df$response <- factor(train_y, levels = c(0, 1))
    fit <- e1071::svm(response ~ ., data = train_df, kernel = "radial", probability = TRUE,
                      scale = FALSE)
    pred <- stats::predict(fit, newdata = test_df, probability = TRUE)
    return(clip_prob(attr(pred, "probabilities")[, "1"]))
  }

  if (method == "svm_linear") {
    train_df$response <- factor(train_y, levels = c(0, 1))
    fit <- e1071::svm(response ~ ., data = train_df, kernel = "linear", probability = TRUE,
                      scale = FALSE)
    pred <- stats::predict(fit, newdata = test_df, probability = TRUE)
    return(clip_prob(attr(pred, "probabilities")[, "1"]))
  }

  if (method == "naive_bayes") {
    train_df$response <- factor(train_y, levels = c(0, 1))
    fit <- e1071::naiveBayes(response ~ ., data = train_df)
    return(clip_prob(stats::predict(fit, newdata = test_df, type = "raw")[, "1"]))
  }

  if (method == "neural_net") { #single-hidden-layer
    train_df$response <- train_y
    fit <- nnet::nnet(response ~ ., data = train_df, size = 3, decay = 0.01,
                      linout = FALSE, trace = FALSE, maxit = 500)
    return(clip_prob(stats::predict(fit, newdata = test_df, type = "raw")))
  }

  stop("Unsupported method: ", method, call. = FALSE)
}

# Repeated Stratified k-Fold Cross-Validation
#   - Shuffle sample indices within each response class in each repeat using the supplied seed.
# Return test indices for each repeat and fold; k cannot exceed the smaller class size.
make_stratified_folds <- function(y, k = 5, repeats = 5, seed = 1) {
  set.seed(seed)
  y <- as.numeric(y)
  folds <- list()
  for (r in seq_len(repeats)) {
    fold_id <- rep(NA_integer_, length(y))
    for (cls in sort(unique(y))) {
      idx <- which(y == cls)
      idx <- sample(idx)
      cls_k <- min(k, length(idx))
      fold_id[idx] <- rep(seq_len(cls_k), length.out = length(idx))
    }
    for (f in sort(unique(fold_id))) {
      folds[[length(folds) + 1]] <- list(repeat_id = r, fold = f, test_idx = which(fold_id == f))
    }
  }
  folds
}

# For aligned state and metadata tables, fit each method separately inside each cohort.
# Return out-of-fold probabilities and a failure log. Undersized cohorts are recorded.
# A failed fit contributes missing scores for that fold and method.
benchmark_within_cohort_methods <- function(state_matrix, metadata, methods,
                                            k = 5, repeats = 10, min_class_n = 3,
                                            seed = 1) {
  states <- setdiff(names(state_matrix), "sample_id")
  stopifnot(identical(metadata$sample_id, state_matrix$sample_id))
  dat <- cbind(metadata, state_matrix[, states, drop = FALSE])
  dat$response_binary <- as.integer(dat$response == "R")
  dat <- dat[!is.na(dat$response_binary), , drop = FALSE]
  cohorts <- if ("cohort" %in% names(dat)) unique(dat$cohort) else "all"

  all_predictions <- list()
  failures <- list()

  for (cohort in cohorts) {
    cohort_idx <- if ("cohort" %in% names(dat)) which(dat$cohort == cohort) else seq_len(nrow(dat))
    sub <- dat[cohort_idx, , drop = FALSE]
    class_counts <- table(sub$response_binary)
    if (length(class_counts) < 2 || any(class_counts < min_class_n)) {
      failures[[length(failures) + 1]] <- data.frame(
        cohort = as.character(cohort),
        method = "all",
        repeat_id = NA_integer_,
        fold = NA_integer_,
        error = "Skipped cohort: fewer than minimum samples in one response class.",
        stringsAsFactors = FALSE
      )
      next
    }

    folds <- make_stratified_folds(sub$response_binary, k = min(k, min(class_counts)), repeats = repeats, seed = seed)
    raw_x <- as.matrix(sub[, states, drop = FALSE])

    for (fold_info in folds) {
      test_local <- fold_info$test_idx
      train_local <- setdiff(seq_len(nrow(sub)), test_local)
      train_y <- sub$response_binary[train_local]
      test_y <- sub$response_binary[test_local]
      if (length(unique(train_y)) < 2 || length(unique(test_y)) < 2) next

      imputed <- median_impute(raw_x[train_local, , drop = FALSE], raw_x[test_local, , drop = FALSE])
      scaled <- standardize_from_train(imputed$train, imputed$test)

      for (method in methods) {
        score <- tryCatch(
          predict_method(method, scaled$train, train_y, scaled$test),
          error = function(e) {
            failures[[length(failures) + 1]] <<- data.frame(
              cohort = as.character(cohort),
              method = method,
              repeat_id = fold_info$repeat_id,
              fold = fold_info$fold,
              error = conditionMessage(e),
              stringsAsFactors = FALSE
            )
            rep(NA_real_, length(test_y))
          }
        )
        all_predictions[[length(all_predictions) + 1]] <- data.frame(
          cohort = as.character(cohort),
          method = method,
          repeat_id = fold_info$repeat_id,
          fold = fold_info$fold,
          sample_id = sub$sample_id[test_local],
          response = sub$response[test_local],
          response_binary = test_y,
          predicted_response_probability = score,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  predictions <- if (length(all_predictions) == 0) data.frame() else do.call(rbind, all_predictions)
  failure_df <- if (length(failures) == 0) {
    data.frame(cohort = character(), method = character(), repeat_id = integer(),
               fold = integer(), error = character(), stringsAsFactors = FALSE)
  } else {
    do.call(rbind, failures)
  }
  list(predictions = predictions, failures = failure_df)
}



# Rank-based AUC (Mann-Whitney U) for binary responses and finite model scores. One observed class gives NA.
safe_auc <- function(y, score) {
  ok <- !is.na(y) & !is.na(score)
  y <- y[ok]
  score <- score[ok]
  if (length(unique(y)) < 2) return(NA_real_)
  n_pos <- sum(y == 1)
  n_neg <- sum(y == 0)
  if (n_pos == 0 || n_neg == 0) return(NA_real_)
  # rank prediction score
  ranks <- rank(score, ties.method = "average")
  (sum(ranks[y == 1]) - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg) #numerator = U = remove the lowest possible rank
}

# Calculate AUC, threshold-based classification metrics and Brier score for a held-out repeat.
# Missing predictions are omitted and empty or single-class groups have undefined metrics.
classification_metrics <- function(y, score, threshold = 0.5) {
  ok <- !is.na(y) & !is.na(score)
  y <- y[ok]
  score <- score[ok]
  if (length(y) == 0) {
    return(data.frame(
      n = 0, n_response = 0, n_nonresponse = 0, auc = NA_real_,
      accuracy = NA_real_, sensitivity = NA_real_, specificity = NA_real_,
      balanced_accuracy = NA_real_, precision = NA_real_, f1 = NA_real_,
      brier = NA_real_, stringsAsFactors = FALSE
    ))
  }
  pred <- ifelse(score >= threshold, 1, 0)
  tp <- sum(pred == 1 & y == 1)
  tn <- sum(pred == 0 & y == 0)
  fp <- sum(pred == 1 & y == 0)
  fn <- sum(pred == 0 & y == 1)
  sensitivity <- if ((tp + fn) == 0) NA_real_ else tp / (tp + fn)
  specificity <- if ((tn + fp) == 0) NA_real_ else tn / (tn + fp)
  precision <- if ((tp + fp) == 0) NA_real_ else tp / (tp + fp)
  f1 <- if (is.na(precision) || is.na(sensitivity) || (precision + sensitivity) == 0) {
    NA_real_
  } else {
    2 * precision * sensitivity / (precision + sensitivity)
  }
  data.frame(
    n = length(y),
    n_response = sum(y == 1),
    n_nonresponse = sum(y == 0),
    auc = safe_auc(y, score),
    accuracy = mean(pred == y),
    sensitivity = sensitivity,
    specificity = specificity,
    balanced_accuracy = mean(c(sensitivity, specificity), na.rm = TRUE),
    precision = precision,
    f1 = f1,
    brier = mean((score - y)^2),
    stringsAsFactors = FALSE
  )
}
