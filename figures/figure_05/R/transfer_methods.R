# Model fitting for steps 03 and 04; source from those entry points.
# Helpers return scores or fit parameters in memory and write no files.
# Both analyses use the common finite, closed CD8 matrix from step 01.

# Return finite predicted probabilities bounded at one millionth from each endpoint.
clip <- function(x) pmin(pmax(as.numeric(x), 1e-6), 1 - 1e-6)

# Compute tie-averaged, rank-based ROC AUC for paired binary labels and scores.
# Omit nonfinite pairs and return NA if only one response class is present.
auc_rank <- function(y, score) {
  ok <- is.finite(y) & is.finite(score)
  y <- y[ok]
  score <- score[ok]
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (!n1 || !n0) return(NA_real_)
  (sum(rank(score, ties.method = "average")[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
# For binary labels and probabilities, average precision at the ranks of responders.
# Return NA if there are no responders with finite scores.
average_precision <- function(y, score) {
  ok <- is.finite(y) & is.finite(score)
  y <- y[ok]
  score <- score[ok]
  if (!length(y) || !sum(y == 1)) return(NA_real_)
  y <- y[order(score, decreasing = TRUE)]
  sum((cumsum(y == 1) / seq_along(y)) * (y == 1) / sum(y == 1))
}

# Return the state matrix as proportions or centered log ratios. For CLR use the
# original 0.0001 pseudocount after row closure to handle zero proportions.
represent <- function(x, representation) {
  x <- as.matrix(x)
  x[!is.finite(x)] <- NA_real_
  if (representation == "clr") {
    x <- pmax(x, 0)
    rs <- rowSums(x, na.rm = TRUE)
    rs[!is.finite(rs) | rs == 0] <- 1
    x <- x / rs
    lx <- log(x + 1e-4)
    x <- lx - rowMeans(lx, na.rm = TRUE)
  }
  x
}

# Select the supplied CD8 columns; impute and scale training and test rows using
# training medians, means and standard deviations. Return two matrices.
prep_xy <- function(train, test, representation, states_now) {
  tr <- represent(train[, states_now, drop = FALSE], representation)
  te <- represent(test[, states_now, drop = FALSE], representation)
  meds <- apply(tr, 2, median, na.rm = TRUE)
  meds[!is.finite(meds)] <- 0
  for (j in seq_along(meds)) {
    tr[!is.finite(tr[, j]), j] <- meds[j]
    te[!is.finite(te[, j]), j] <- meds[j]
  }
  ctr <- colMeans(tr)
  scl <- apply(tr, 2, sd)
  scl[!is.finite(scl) | scl == 0] <- 1
  tr <- sweep(sweep(tr, 2, ctr, "-"), 2, scl, "/")
  te <- sweep(sweep(te, 2, ctr, "-"), 2, scl, "/")
  tr[!is.finite(tr)] <- 0
  te[!is.finite(te)] <- 0
  list(train = tr, test = te)
}

# Give each observed source-cohort/response-class combination equal total weight.
# Return per-sample weights with mean one for the logistic models.
cohort_class_weights <- function(dat) {
  key <- paste(dat$cohort, dat$response_binary, sep = "||")
  w <- 1 / as.numeric(table(key)[key])
  w / mean(w)
}

# Fit a source-only model with the supplied lambda or SVM cost. Predict responder
# probabilities for target rows in their input order. SVM uses class weights.
fit_predict <- function(method, train, test, representation, parameter,
                        states_now = states) {
  pp <- prep_xy(train, test, representation, states_now)
  y <- train$response_binary
  w <- cohort_class_weights(train)
  if (method %in% c("ridge", "elastic_net")) {
    alpha <- if (method == "ridge") 0 else 0.5
    fit <- glmnet::glmnet(pp$train, y, family = "binomial", alpha = alpha,
                  lambda = parameter, weights = w, standardize = FALSE)
    return(clip(predict(fit, newx = pp$test, s = parameter, type = "response")))
  }
  cw <- table(factor(y, levels = 0:1))
  cw <- sum(cw) / (2 * cw)
  names(cw) <- c("0", "1")
  fit <- e1071::svm(x = pp$train, y = factor(y, levels = 0:1), kernel = "linear",
                    cost = parameter, probability = TRUE, scale = FALSE,
                    class.weights = cw)
  pr <- predict(fit, pp$test, probability = TRUE)
  probs <- attr(pr, "probabilities")
  clip(probs[, match("1", colnames(probs))])
}

# Return the source-validation parameter grid for the named transfer method.
grid_for <- function(method) {
  if (method == "svm_linear") c(0.01, 0.1, 1, 10) else 10^seq(-3, 1, length.out = 7)
}
# Return the archived fallback parameter if source-cohort tuning cannot be performed.
default_for <- function(method) if (method == "svm_linear") 1 else 0.1

# Hold out each source cohort in turn and maximize the mean validation AUC.
# Return the selected parameter, source-only mean AUC and number of inner cohorts.
tune_grouped <- function(train, method, representation) {
  src <- unique(train$cohort)
  if (length(src) < 2) return(list(parameter = default_for(method), inner_auc = NA_real_, inner_folds = 0))
  grid <- grid_for(method)
  scores <- sapply(grid, function(param) {
    fold_auc <- sapply(src, function(v) {
      tr <- train[train$cohort != v, , drop = FALSE]
      va <- train[train$cohort == v, , drop = FALSE]
      if (length(unique(tr$response_binary)) < 2 || length(unique(va$response_binary)) < 2) return(NA_real_)
      p <- tryCatch(fit_predict(method, tr, va, representation, param), error = function(e) rep(NA_real_, nrow(va)))
      auc_rank(va$response_binary, p)
    })
    mean(fold_auc, na.rm = TRUE)
  })
  scores[!is.finite(scores)] <- -Inf
  if (all(scores == -Inf)) return(list(parameter = default_for(method), inner_auc = NA_real_, inner_folds = 0))
  # Prefer stronger regularization / lower SVM cost when tied.
  best <- if (method == "svm_linear") which(scores == max(scores))[1] else tail(which(scores == max(scores)), 1)
  list(parameter = grid[best], inner_auc = scores[best], inner_folds = length(src))
}
