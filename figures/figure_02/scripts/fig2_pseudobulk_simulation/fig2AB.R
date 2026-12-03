# Figure 2A and 2B: CD8 pseudobulk recovery
# Input: the saved CD8 result from run_sigNATURE_simulation.R.

# 1. Read the CD8 simulation ---------------------------------------------------

figure_dir <- file.path("figures", "figure_02")
simulation_dir <- file.path(figure_dir, "scripts", "fig2_pseudobulk_simulation")
out <- file.path(figure_dir, "output")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

cd8 <- readRDS(file.path(simulation_dir, "CD8", "sigNATURE_simulation_results.rds"))
names(cd8)
observed <- as.matrix(cd8$sim_percent)
predicted <- as.matrix(cd8$pred_percent)
recovery <- as.data.frame(cd8$ct_stats)

# Each matrix row is a mixture. Both matrices must use the same state columns.
stopifnot(identical(cd8$compartment, "CD8"),
          identical(dim(observed), dim(predicted)),
          identical(colnames(observed), colnames(predicted)),
          setequal(colnames(observed), recovery$cell_type))


# 2. Figure 2A. Plot all known versus estimated state proportions --------------

# R flattens matrices column by column: all mixtures for state 1, then state 2.
x <- as.vector(observed)
y <- as.vector(predicted)
point_states <- rep(colnames(observed), each = nrow(observed))
states <- sort(colnames(observed))
colors <- setNames(hcl.colors(length(states), "Dynamic"), states)

# The simulation already saved Lin's CCC and the pooled Pearson permutation P.
# Prediction R-squared compares squared prediction errors with observed variation.
ccc <- cd8$perm_res_ccc$stat_obs
permutation_p <- cd8$perm_result$p_value
n_permutations <- length(cd8$perm_result$r_perm)
prediction_r2 <- 1 - sum((y - x)^2) / sum((x - mean(x))^2)
annotation <- sprintf("CCC = %.3f, R\u00b2 = %.3f, p_perm = %.1e (n = %d)",
                      ccc, prediction_r2, permutation_p, n_permutations)

png(file.path(out, "Fig2A.png"), width = 2188, height = 1563, res = 300, bg = "white")
tryCatch({
  par(mar = c(4, 4.5, 2, 1))
  plot(x, y, pch = 16, col = colors[point_states], bty = "l", #point_states correspond to the sequence of x,y
       xlab = "Observed cell proportion (%)", ylab = "Predicted cell proportion (%)")
  abline(lm(y ~ x), lwd = 2)
  legend("topleft", legend = states, col = colors, pch = 16, cex = 0.64, bty = "n")
  text(max(x), min(y), annotation, adj = c(1, -0.7), cex = 0.85)
  mtext("A", side = 3, line = 0.2, adj = 0, font = 2, cex = 1.3)
}, finally = dev.off())


# 3. Figure 2B. Plot recovery separately for each CD8 state --------------------

# Each row summarizes one state's Pearson correlation across the same mixtures.
# Start in simulation column order so ties retain the order used in fig2_panels.R.
recovery <- recovery[match(colnames(observed), recovery$cell_type), ]
recovery$r2 <- recovery$pearson_r^2
recovery <- recovery[order(recovery$r2, decreasing = TRUE), ]

# The simulation adjusted P values across CD8 states using Benjamini-Hochberg.
# Scale the red points to the bar heights, then label their own axis on the right.
significance <- -log10(pmax(recovery$p_value_adj, .Machine$double.xmin))
right_max <- max(significance, 5) * 1.08
right_ticks <- seq(0, right_max, by = 5)
blue <- "#416CB3"
red <- "#BC0000"

png(file.path(out, "Fig2B.png"), width = 2188, height = 1563, res = 300, bg = "white")
tryCatch({
  par(mar = c(10, 4, 2, 4))
  positions <- barplot(recovery$r2, col = blue, ylim = c(0, 1),
                       axes = FALSE, axisnames = FALSE)
  # x-axis
  axis(1, at = positions, labels = FALSE)
  text(positions, par("usr")[3] - 0.035, #ymin
       recovery$cell_type,
       srt = 45, adj = 1, xpd = NA, cex = 0.75)
  mtext("Cell type", side = 1, line = 8) #side=1; bottom
  
  # left
  axis(2, las = 1, col.axis = blue)
  mtext(expression(R^2), side = 2, line = 2.5, col = blue)
  
  # right (lineplot)
  axis(4, at = right_ticks / right_max, labels = right_ticks, las = 1, col.axis = red)
  mtext(expression(-log[10]*"(BH-adjusted p-value)"), side = 4, line = 2.5, col = red)
  lines(positions, significance / right_max, type = "b", pch = 16, col = red, lwd = 1.5)
  abline(h = -log10(0.05) / right_max, col = red, lty = 2)
  
  mtext("B", side = 3, line = 0.2, adj = 0, font = 2, cex = 1.3)
}, finally = dev.off())

