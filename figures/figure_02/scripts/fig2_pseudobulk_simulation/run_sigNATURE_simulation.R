# sigNATURE simulation: atlas cell-type separability via deconvolution
#
# Generates pseudo-bulk from depth-1 atlas labels, deconvolves, and evaluates whether atlas cell-type proportions are faithfully recoverable.
# Outputs per compartment:
#   - plot_pred with permutation p-value (png)
#   - permutation null distribution (png)
#   - per-cell-type stats table (csv)
#   - annotated plot_set panels (png)
#   - tidy obs/pred source data (csv)
#   - compensation diagnostic (png)
#   - full results (rds)
#
# 8 cores 200 GB

library(Seurat)
library(cellGeometry)
library(tidyverse)
source("/ihome/hpark/til177/storage/ParkLab/Project_Shane_scRNA_AtlasNewDeconv/code/6_sigNATURE_simulation/fn_simulation.R")

# -- Paths --
data_dir <- "/ihome/hpark/til177/storage/ParkLab/Project_Shane_scRNA_AtlasNewDeconv/code/3_decide_depth2_labels/depth2_labels_n_plots"
out_dir  <- "/ihome/hpark/til177/storage/ParkLab/Project_Shane_scRNA_AtlasNewDeconv/code/6_sigNATURE_simulation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -- Parameters --
#pseudo-bulk (mode2-sampling) and deconvolve
N_SAMPLES <- 25     # number of simulated pseudo-bulk samples
TIMES     <- 3      # oversampling for mode 2 (higher = less noise, approaches mode 1); enough noise, while easier than =1 
CORES     <- 8
#eval
N_PERM    <- 1000
#seed
SEED_SIM  <- 42
SEED_PERM <- 42


for (cmp in c("CD8", "CD4")) {
  
  cat(sprintf("\n\n==================== %s compartment ====================\n", cmp))
  cmp_dir <- file.path(out_dir, cmp)
  dir.create(cmp_dir, recursive = TRUE, showWarnings = FALSE)
  
  
  # ================================================================
  # Stage 1: Load atlas and build depth-1 cellMarkers
  # ================================================================
  
  cat("Loading atlas object...\n")
  obj <- readRDS(file.path(data_dir, paste0(cmp, "_with_depth2.rds")))
  # raw count matrix
  mat <- obj@assays$RNA$counts
  # get labels
  depth1_labels <- obj$depth1_label
  
  cat(sprintf("  %d cells, %d depth-1 types\n",
              ncol(obj), length(unique(depth1_labels))))
  cat("  Cell types:", paste(sort(unique(depth1_labels)), collapse = ", "), "\n")
  
  cat("\nBuilding depth-1 cellMarkers...\n")
  t0 <- Sys.time()
  mk_d1 <- cellMarkers(mat,                        #scdata with genes in rows and cells in cols
                       subclass   = depth1_labels, #deeper than cellgroup
                       cellgroup  = NULL,
                       dual_mean  = TRUE,          #stores both log2 and arithmetic means (simulation only)
                       cores      = CORES)
  cat(sprintf("  Done in %.1f min\n", difftime(Sys.time(), t0, units = "mins")))
  
  
  # ================================================================
  # Stage 2: Simulate pseudo-bulk and deconvolve (depth-1 only)
  # ================================================================
  
  # Simulation-optimal settings (per cellGeometry tutorial):'
  #   count_space = TRUE   (linear mixing is valid in count space)
  #   arith_mean  = TRUE   (bulk is in count space, reference/sigMat should match)
  #   use_filter  = FALSE  (no chemistry mismatch to denoise in simulation)
  
  cat(sprintf("\nSimulating pseudo-bulk (mode 2, times=%d)...\n", TIMES))
  set.seed(SEED_SIM)
  # Cell counts are randomly sampled from the uniform distribution, using the original subclass contingency table as a limit on the maximum number of cells in each subclass. 
  sim_counts  <- generate_samples(mk_d1, N_SAMPLES)
  sim_percent <- sim_counts / rowSums(sim_counts) * 100
  sim_bulk <- simulate_bulk(mat, samples = sim_counts,
                            subclass = depth1_labels, times = TIMES)
  
  cat("Deconvolving...\n")
  fit_d1 <- deconvolute(mk_d1, 
                        test = sim_bulk, #gene-by-sample
                        count_space = TRUE,
                        arith_mean  = TRUE,
                        weight_method = "equal", #not dilute by housekeeping genes
                        use_filter  = FALSE,
                        check_comp = TRUE,) # allow visualize comp values
  # npass not required in simulation
  
  # check if group level is null (should be NULL)
  fit_d1$group
  
  # Save pred percent (that is what is concerned)
  pred_percent <- fit_d1$subclass$percent
  stopifnot(all(colnames(sim_percent) == colnames(pred_percent)))
  
  
  ## DIAGNOSTIC PLOT
  # plot_comp(fit_d1)
  cat("`fit_d1$subclass$comp_amount`:\n")
  print(fit_d1$subclass$comp_amount)
  ### Each line is a cell type; Y-axis = the minimum estimated count across all 25 samples for that type at that w value.
  ### Interpretation: At w = 0 (left, no compensation): every type has a large positive minimum — raw projections are always positive but inflated by spillover. The yellow-green line at ~150,000 is likely t-Teff (45K cells, dominant cluster, most inflated). As w increases (moving right): spillover gets subtracted, estimates shrink toward true values. Each line drops because compensation removes the inflated signal from other types.
  ###                   - Where a line crosses zero: that's where the algorithm sets w for that type. 
  ### Conclusion: healthy! high compensation
  
  
  # ================================================================
  # Stage 3: Evaluate
  # ================================================================
  
  # per-ct stats table (NOTE: pearson r2 & RMSE corresponds to `per_celltype_stats`)
  metrics <- metric_set(sim_percent, pred_percent)
  cat("Built-in metrics:\n"); print(metrics)
  
  # ---- 3a. Permutation test (global) ----
  cat("\nPermutation test...\n")
  perm_res <- permutation_test_pooled(sim_percent, pred_percent,
                                      n_perm = N_PERM, seed = SEED_PERM)
  cat(sprintf("  Pooled r = %.4f, permutation p = %f\n",
              perm_res$r_obs,     perm_res$p_value))
  
  ## We should care about CCC/concordance, rather than just correlation (not considering bias)
  ## ***However, for the p-value, both are testing the same thing: "is agreement better than chance?" In simulation with arith_mean=TRUE and use_filter=FALSE, there's no chemistry mismatch to cause *systematic shift* — so any cell type with high r will also have high CCC, and any cell type with low r will also have low CCC. The p-values will track each other almost perfectly.
  permutation_test_pooled_ccc <- function(obs_mat, pred_mat, n_perm = 1000, seed = 42) {
    set.seed(seed)
    
    ccc_obs <- ccc(as.vector(obs_mat), as.vector(pred_mat))
    ccc_perm <- replicate(n_perm, {
      idx <- sample(nrow(pred_mat))
      ccc(as.vector(obs_mat), as.vector(pred_mat[idx, ]))
    })
    p_value <- (sum(ccc_perm >= ccc_obs) + 1) / (n_perm + 1)
    
    list(stat_obs = ccc_obs, stat_perm = ccc_perm, p_value = p_value)
  }
  perm_res_ccc <- permutation_test_pooled_ccc(sim_percent, pred_percent, n_perm = N_PERM, seed = SEED_PERM)
  cat(sprintf("  Pooled CCC = %.4f, permutation p = %f\n",
                 perm_res_ccc$stat_obs,        perm_res_ccc$p_value))
  
  
  # plot_pred with permutation p for corr (can redraw CCC if different; mention they correspond with each other, otherwise stated)
  #   CCC: Concordance Correlation Coefficient
  #   R2: regression based coefficient of determination (more strict)
  #   ***color: subclass/cell type
  p_pred <- annotated_plot_pred(sim_percent, pred_percent, perm_res)
  ggsave(file.path(cmp_dir, "plot_pred_percent_annotatedPpermCor.png"),
         p_pred, width = 6, height = 6, dpi = 500)
  
  # permutation null distribution
  p_null <- ggplot(tibble(r = perm_res$r_perm), aes(x = r)) +
    geom_histogram(bins = 50, fill = "grey70", color = "grey40") +
    geom_vline(xintercept = perm_res$r_obs, color = "firebrick", linewidth = 1) +
    annotate("text", x = perm_res$r_obs, y = Inf, vjust = 2, hjust = 1.1,
             label = sprintf("observed r = %.3f\np = %s",
                             perm_res$r_obs,
                             ifelse(perm_res$p_value < 0.001, "< 0.001",
                                    round(perm_res$p_value, 4))),
             color = "firebrick", size = 3.5) +
    labs(x = "Pooled Pearson r (permuted)", y = "Count",
         title = sprintf("%s: Permutation null distribution (n=%d)", cmp, N_PERM)) +
    theme_classic()
  ggsave(file.path(cmp_dir, "permutation_null.png"),
         p_null, width = 6, height = 4, dpi = 300)
  
  
  # ---- 3b. Per-cell-type stats ----
  ct_stats <- per_celltype_stats(sim_percent, pred_percent, p_adjust_method = "BH")
  cat("\nPer-cell-type statistics:\n")
  print(ct_stats, n = Inf)
  cat(sprintf("\n%d/%d cell types significant (BH p < 0.05)\n",
              sum(ct_stats$p_value_adj < 0.05), nrow(ct_stats)))
  
  write_csv(ct_stats, file.path(cmp_dir, "per_celltype_stats.csv"))
  
  
  # ---- 3c. Annotated plot_set ----
  tidy_df <- make_tidy_df(sim_percent, pred_percent)
  
  p_set <- annotated_plot_set(tidy_df, ct_stats, title_prefix = paste0(cmp, ": "))
  n_ct  <- ncol(sim_percent)
  nr1   <- ceiling(sqrt(n_ct))
  nr2   <- ceiling(n_ct / nr1)
  ggsave(file.path(cmp_dir, "plot_set_percent_annotated.png"),
         p_set, width = nr2 * 3, height = nr1 * 3, dpi = 500)
  
  
  # ---- 3d. Source data CSV ----
  write_csv(tidy_df, file.path(cmp_dir, "deconv_tidy_obs_pred.csv"))
  
  
  # ---- 3e. Compensation diagnostic ----
  png(file.path(cmp_dir, "compensation_diagnostic.png"),
      width = 8, height = 8, units = "in", res = 300)
  print(plot_comp(fit_d1))
  dev.off()
  
  
  # ================================================================
  # Stage 4: Save full results
  # ================================================================
  
  saveRDS(list(
    compartment  = cmp,
    mk_d1        = mk_d1,
    sim_bulk     = sim_bulk,
    sim_counts   = sim_counts,
    sim_percent  = sim_percent,
    fit_d1       = fit_d1,
    pred_percent = pred_percent,
    perm_result  = perm_res,
    perm_res_ccc = perm_res_ccc,
    ct_stats     = ct_stats,
    tidy_df      = tidy_df,
    params       = list(N_SAMPLES = N_SAMPLES, TIMES = TIMES,
                        N_PERM = N_PERM, SEED_SIM = SEED_SIM)
  ), file.path(cmp_dir, "sigNATURE_simulation_results.rds"))
  
  cat(sprintf("\nAll outputs saved to %s/\n", cmp_dir))
  rm(obj, mat); gc(verbose = FALSE)
}


# ====================================================================
# Summary
# ====================================================================
cat("\n\n==================== Summary ====================\n")

for (cmp in c("CD8", "CD4")) {
  res <- readRDS(file.path(out_dir, cmp, "sigNATURE_simulation_results.rds"))
  st  <- res$ct_stats
  
  cat(sprintf("\n%s: %d/%d significant (BH p < 0.05)\n",
              cmp, sum(st$p_value_adj < 0.05), nrow(st)))
  cat(sprintf("  Pooled r = %.3f, permutation p = %s\n",
              res$perm_result$r_obs,
              ifelse(res$perm_result$p_value < 0.001, "< 0.001",
                     round(res$perm_result$p_value, 4))))
  cat(sprintf("  Per-type r: median=%.3f, range=[%.3f, %.3f]\n",
              median(st$pearson_r), min(st$pearson_r), max(st$pearson_r)))
  cat(sprintf("  Per-type RMSE: median=%.3f\n", median(st$rmse)))
}

cat("\nDone.\n")

