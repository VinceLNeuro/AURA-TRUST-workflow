# sigNATURE simulation: atlas cell-type separability via deconvolution simulation
#
# Purpose: demonstrate that the TCellMap atlas cell-type definitions have
#   sufficiently distinct transcriptional/gene signatures for their proportions
#   to be faithfully recovered from mixed gene-expression data (pseudo-bulk) --> 
#   meaning that the predictor space used by sigNATURE (the sample × cell-type
#   proportion matrix) is grounded in separable biological programs.
#
# Outputs: 1. (sim1) Global plot_pred with permutation-based p-value
#          2. (sim1) Per-cell-type correlation table (r, p, RMSE)
#          3. (sim1) Annotated plot_set panels
#          4. (sim2) Tidy CSV: pred, obs, cell, sampleID


# fn1: Permutation test for pooled correlation (non-independence between points or within samples)
# - Non-parametric: comparing observed test stat to shuffled labels
# - (if the null hypothesis (obs and pred are independent) is true, the y labels are exchangeable. 
#    Therefore, randomly permuting the y labels should not change the distribution of the test statistic.)
# Tests: fraction of random pairings that produce a correlation as large as the observed one

permutation_test_pooled <- function(obs_mat, pred_mat, n_perm = 1000, seed = 42) {
  set.seed(seed)
  
  # observed pooled Pearson r (flattened vector)
  r_obs <- cor(as.vector(obs_mat), as.vector(pred_mat))
  
  # permute n times, calculate all random pairing between X and y_perm
  r_perm <- replicate(n_perm, {
    perm_idx <- sample(nrow(pred_mat)) #uniform
    cor(as.vector(obs_mat), as.vector(pred_mat[perm_idx, ]))
  })
  
  # If the observed statistic (one arrangement) is unusually large compared with those random rearrangements, 
  # that provides evidence against the null.
  p_value <- (sum(r_perm >= r_obs) + 1) / (n_perm + 1)
  
  list(r_obs = r_obs, r_perm = r_perm, p_value = p_value)
}


# fn2: Per-cell-type correlation statistics (not perm)
# - For each cell type, Pearson correlation of obs vs pred across N samples.
per_celltype_stats <- function(obs_mat, pred_mat, p_adjust_method = "BH") {
  library(tidyverse)
  stopifnot(identical(dim(obs_mat), dim(pred_mat)))
  stopifnot(identical(colnames(obs_mat), colnames(pred_mat)))
  
  ct_names <- colnames(obs_mat)
  
  # Per-cell-type n=25
  stats <- map_dfr(ct_names, function(ct) {
    o <- obs_mat[, ct]
    p <- pred_mat[, ct]
    
    # Pearson correlation
    ct_test <- cor.test(o, p, method = "pearson")
    
    # RMSE
    rmse <- sqrt(mean((o - p)^2))
    
    # CCC (Lin's concordance) - same as cellGeometry's
    n <- length(o)
    ccc_val <- 2 * cov(o, p) / (var(o) + var(p) + (mean(o) - mean(p))^2 * n / (n - 1))
    
    tibble(
      cell_type   = ct,
      pearson_r   = ct_test$estimate,
      p_value_raw = ct_test$p.value,
      rmse        = rmse,
      ccc         = ccc_val,
      n_samples   = length(o)
    )
  })
  
  # Multiple testing correction across cell types
  stats$p_value_adj <- p.adjust(stats$p_value_raw, method = p_adjust_method)
  stats$sig <- ifelse(stats$p_value_adj < 0.05, "*", "")
  
  stats %>% arrange(desc(pearson_r))
}


# fn3: Build tidy long-format data frame
make_tidy_df <- function(obs_mat, pred_mat) {
  stopifnot(identical(dim(obs_mat), dim(pred_mat)))
  
  # Sample IDs from rownames, or generate them
  sample_ids <- rownames(obs_mat)
  if (is.null(sample_ids)) sample_ids <- paste0("sample_", seq_len(nrow(obs_mat)))
  
  ct_names <- colnames(obs_mat)
  
  # initiate a df with sample x cell rows
  expand_grid(
    sampleID = sample_ids,
    cell     = ct_names
  ) %>%
    mutate(
      # using the two inputs to search in the input matrices
      obs  = map2_dbl(sampleID, cell, ~ obs_mat[.x, .y]),
      pred = map2_dbl(sampleID, cell, ~ pred_mat[.x, .y])
    )
}


# fn4: Annotated plot_set: per-cell-type panels with r and p-value
# (plot_set from cellGeometry doesn't support annotation injection, so rebuild from the tidy data.)
annotated_plot_set <- function(tidy_df,     #fn3
                                stats_df,   #fn2
                                title_prefix = "") {
  
  # Merge stats into tidy data for annotation
  annot <- stats_df %>%
    mutate(
      label = sprintf("R²=%.3f, r=%.2f, p=%s",
                      pearson_r^2,   # same for SLR R2
                      pearson_r,
                      ifelse(p_value_adj < 0.001,
                             formatC(p_value_adj, format = "e", digits = 1),  #scientific notation
                             formatC(p_value_adj, format = "f", digits = 3))) #fixed decimal places
    ) %>%
    select(cell_type, label, pearson_r)
  
  # For placing annotation at _top-left_ of each panel
  # compute per-panel x/y range
  panel_ranges <- tidy_df %>%
    group_by(cell) %>%
    summarise(
      x_pos = min(obs) + 0.02 * (max(obs) - min(obs)),
      y_pos = max(pred) - 0.02 * (max(pred) - min(pred)),
      .groups = "drop"
    )
  
  annot_positioned <- annot %>%
    left_join(panel_ranges, by = c("cell_type" = "cell")) %>%
    rename(cell = cell_type)
  
  # Match the build-in plot_set()
  p <- ggplot(tidy_df, aes(x = obs, y = pred)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_point(size = 1.2, color = "black") +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, color = "blue") +
    geom_text(data = annot_positioned,
              aes(x = x_pos, y = y_pos, label = label),
              hjust = 0, vjust = 1, size = 2.5, color = "black") +
    facet_wrap(~ cell, scales = "free") +
    labs(x = NULL,       # cell type name comes from strip
         y = "Predicted %",
         title = paste0(title_prefix, "Per-cell-type deconvolution accuracy")) +
    theme_classic() +    # L-shaped axes, no grid
    theme(
      strip.text       = element_text(size = 8),
      strip.background = element_blank(),
      axis.text        = element_text(size = 7, colour = "black"),
      axis.ticks       = element_line(colour = "black"),
      panel.border     = element_blank(),
      plot.title       = element_text(size = 11)
    )
  
  p
}


# fn5: Enhanced plot_pred with permutation p-value in subtitle

## Local copies — these are internal to cellGeometry and not exported
Rsq <- function(obs, pred) {
  rss <- sum((pred - obs)^2)
  tss <- sum((obs - mean(obs))^2)
  1 - rss/tss
}
# Lin's CCC
ccc <- function(x, y) {
  x <- as.vector(x)
  y <- as.vector(y)
  n <- length(x)
  2* cov(x, y) / (var(x) + var(y) + ((mean(x) - mean(y))^2 * n/(n-1)))
}

annotated_plot_pred <- function(obs_mat, pred_mat, perm_result, mk = NULL) { #fn1
  # Use cellGeometry's plot_pred as base
  p <- plot_pred(obs_mat, pred_mat, mk = mk)
  
  # Replace subtitle with permutation info
  ccc_val  <- format(ccc(as.vector(obs_mat), as.vector(pred_mat)), digits = 3)
  rsq_val  <- format(Rsq(obs_mat, pred_mat), digits = 3)
  perm_p   <- perm_result$p_value
  perm_str <- ifelse(perm_p < 0.001,
                     formatC(perm_p, format = "e", digits = 1),
                     formatC(perm_p, format = "f", digits = 3))
  
  new_subtitle <- bquote(
    CCC == .(ccc_val) * "," ~ R^2 == .(rsq_val) * "," ~ p[perm] == .(perm_str) ~ "(n" == .(N_PERM) * ")" #N_PERM is a global var
  )
  
  p + labs(subtitle = new_subtitle)
}

