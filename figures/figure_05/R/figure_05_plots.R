# Draw the five Figure 5 panels from cohort-level performance tables.
# Source from the workflow root. draw_figure_05() draws the composite; supply
# panel = "A", ..., "E" for one panel. Saving is handled by script 05.
# Source data and the panel definitions follow SanikaPaper/data/fig5_panels.R.

# 1. Manuscript labels, fixed display order, and annotation colours
fig5_names <- c(Riaz = "Riaz et al.", IMvigor210 = "Mariathasan et al.", Gide = "Gide et al.",
                Liu = "Liu et al.", Yost = "Yost et al.", Huuhtanen = "Huuhtanen et al.",
                VIG = "Cillo et al.", Aust = "Lee et al.", `17169-sc` = "Davar et al.",
                Sade = "Sade-Feldman et al.")
cv_order <- c("neural_net", "knn_3", "elastic_net_logistic", "naive_bayes",
              "lasso_logistic", "ridge_logistic", "knn_5", "svm_linear", "svm_radial",
              "lda", "logistic", "decision_tree", "ranger_rf")
transfer_names <- c(ridge = "Ridge logistic", elastic_net = "Elastic net", svm_linear = "Linear SVM")
context_colors <- list(
  `Treatment regimen` = c("Anti-PD-1" = "#4E79A7", "Anti-PD-L1" = "#59A14F",
    "TLR9 agonist + anti-PD-1" = "#F28E2B", "Anti-PD-1 + chemotherapy" = "#E15759",
    "Anti-PD-1 +/- anti-CTLA-4" = "#B07AA1", "Anti-PD-1 + anti-LAG-3" = "#76B7B2",
    "Anti-PD-1 +/- anti-LAG-3" = "#EDC948"),
  `Cancer type` = c(Melanoma = "#6A3D9A", NSCLC = "#1F78B4",
    "Basal cell carcinoma" = "#E6AB02", "Urothelial carcinoma" = "#A6761D"),
  Modality = c("Bulk RNA-seq" = "#00865A", "Single-cell RNA-seq" = "#D62728")
)


# Read the three cohort summaries plus the checked-in study annotations.
# table_dir can point to data/reference_tables or to freshly computed output/tables.
# Return a named list; require data for every expected target before plotting.
read_figure_05 <- function(table_dir) {
  cv <- read.csv(file.path(table_dir, "expanded_method_performance.csv"))
  z <- read.csv(file.path(table_dir, "Fig5BC_zero_shot_metrics.csv"))
  m <- read.csv(file.path(table_dir, "melanoma_treatment_transfer_metrics.csv"))
  context <- read.csv("figures/figure_05/data/Fig4DE_cohort_context_annotations.csv",
                      check.names = FALSE, row.names = "cohort")
  
  z <- subset(z, regime == "all_source" & representation == "proportion")
  m <- subset(m, representation == "proportion")
  names(z)[names(z) == "target_cohort"] <- "cohort"
  names(m)[names(m) == "target_cohort"] <- "cohort"
  stopifnot(all(names(fig5_names) %in% rownames(context)),
            setequal(z$cohort, names(fig5_names)), all(cv_order %in% cv$method))
  list(cv = cv, external = z, melanoma = m, context = context)
}

# Place one numeric column (AUC or adjusted P) by method and cohort into a
# matrix following the specified order. A missing model fit stays NA. Repeated
# keys are ambiguous and trigger an error. No files written.
panel_matrix <- function(dat, methods, cohorts, column = "auc") {
  dat <- dat[dat$method %in% methods & dat$cohort %in% cohorts, ]
  stopifnot(!anyDuplicated(dat[c("method", "cohort")]), nrow(dat) > 0,
            all(dat[[column]][is.finite(dat[[column]])] >= 0 &
                dat[[column]][is.finite(dat[[column]])] <= 1))
  x <- matrix(NA_real_, length(methods), length(cohorts), dimnames = list(methods, cohorts))
  x[cbind(match(dat$method, methods), match(dat$cohort, cohorts))] <- dat[[column]]
  x
}

# Build a fixed-order pheatmap grob from an AUC matrix. annotation supplies
# cohort-indexed column strips. Mark significant D/E cells with a black outline.
# The outline uses the centers of the drawn tiles, including any column gap.
auc_heatmap <- function(x, labels, title, annotation = NA, gap = NULL,
                        significant = NULL, discrete = FALSE, annotation_legend = FALSE) {
  numbers <- matrix("", nrow(x), ncol(x))
  numbers[is.finite(x)] <- sprintf("%.2f", x[is.finite(x)])
  colors <- grDevices::colorRampPalette(c("#3B69B1", "#F7F7F7", "#CC4C4C"))(101)
  breaks <- seq(0, 1, length.out = length(colors) + 1)
  color_values <- x
  if (discrete) {
    # Use the archived four bins; a value exactly at .50 starts the third bin.
    colors <- c("#6B8ABC", "#CDD5E8", "#F3C8C4", "#CA5755")
    color_values[] <- (pmin(floor(x * 4), 3) + 0.5) / 4
    breaks <- seq(0, 1, by = 0.25)
  }
  g <- pheatmap::pheatmap(
    color_values, color = colors, breaks = breaks, cluster_rows = FALSE, cluster_cols = FALSE,
    labels_row = labels, labels_col = unname(fig5_names[colnames(x)]), angle_col = "45",
    display_numbers = numbers, number_color = "#222222", na_col = "white", border_color = "white",
    annotation_col = annotation, annotation_colors = context_colors, annotation_legend = annotation_legend,
    gaps_col = gap, legend_breaks = seq(0, 1, .25), main = title, fontsize = 9,
    silent = TRUE
  )$gtable
  if (!is.null(significant) && any(significant, na.rm = TRUE)) {
    tile_id <- which(g$layout$name == "matrix")
    children <- g$grobs[[tile_id]]$children
    tiles <- children[[which(vapply(children, inherits, logical(1), "rect"))]]
    idx <- which(significant)
    outline <- grid::rectGrob(tiles$x[idx], tiles$y[idx], width = tiles$width,
                              height = tiles$height, gp = grid::gpar(fill = NA, col = "black", lwd = 2))
    g$grobs[[tile_id]] <- grid::addGrob(g$grobs[[tile_id]], outline)
  }
  g
}

# Create panel C from one external and one within-cohort ridge AUC per target.
# Draw a point for every finite value and a line when both estimates exist.
gap_plot <- function(cv, external) {
  within <- subset(cv, method == "ridge_logistic", select = c(cohort, auc))
  zero <- subset(external, method == "ridge", select = c(cohort, auc))
  stopifnot(!anyDuplicated(within$cohort), !anyDuplicated(zero$cohort))
  gap <- merge(zero, within, by = "cohort", all.x = TRUE, suffixes = c("_external", "_within"))
  p <- ggplot2::ggplot(gap) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = 2, colour = "grey60") +
    ggplot2::geom_segment(ggplot2::aes(x = 1, xend = 2, y = auc_external, yend = auc_within),
                          colour = "grey65", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = 1, y = auc_external), colour = "#F8766D", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(x = 2, y = auc_within), colour = "#00BFC4", na.rm = TRUE) +
    ggplot2::scale_x_continuous(breaks = 1:2, labels = c("External zero-shot", "Within-cohort CV"),
                                limits = c(0.75, 2.25)) +
    ggplot2::scale_y_continuous(limits = c(0, 1)) +
    ggplot2::labs(title = "C   Paired ridge AUC", x = NULL, y = "AUC") +
    ggplot2::theme_minimal(base_size = 10)
  ggplot2::ggplotGrob(p)
}

# Build A-E as named grid grobs from read_figure_05(). Panel E orders the five
# combination/mixed targets before the two monotherapy targets. No clustering.
figure_05_panels <- function(dat) {
  cohorts_a <- names(fig5_names)
  cohorts_b <- c("17169-sc", "Aust", "Gide", "Huuhtanen", "IMvigor210", "Liu", "Riaz", "Sade", "VIG", "Yost")
  model_order <- names(transfer_names)
  strips <- names(context_colors)
  a <- panel_matrix(dat$cv, cv_order, cohorts_a)
  b <- panel_matrix(dat$external, model_order, cohorts_b)
  panels <- list(
    A = auc_heatmap(a, gsub("_", " ", cv_order), "A   Within-cohort CV", discrete = TRUE),
    B = auc_heatmap(b, transfer_names, "B   External zero-shot transfer",
                    annotation = dat$context[cohorts_b, strips], annotation_legend = TRUE),
    C = gap_plot(dat$cv, dat$external)
  )
  methods_de <- rev(model_order)
  for (panel in c("D", "E")) {
    between <- panel == "E"
    contrast <- if (between) "Between treatment groups" else "Within anti-PD-1 only"
    z <- dat$melanoma[dat$melanoma$contrast == contrast, ]
    cohorts <- if (between) c("17169-sc", "Gide", "Huuhtanen", "Sade", "VIG", "Aust", "Riaz") else c("Aust", "Riaz")
    stopifnot(setequal(z$cohort, cohorts))
    
    x <- panel_matrix(z, methods_de, cohorts)
    q <- panel_matrix(z, methods_de, cohorts, "permutation_q")
    title <- if (between) paste("E   Transfer across treatment groups",
      "Anti-PD-1 to combination (left)  |  Combination to anti-PD-1 (right)", sep = "\n") else
      "D   Within anti-PD-1 monotherapy"
    
    annotations <- NA
    if (between) {
      annotations <- dat$context[cohorts, strips]
    }
    
    panels[[panel]] <- auc_heatmap(x, transfer_names[methods_de], title, annotation = annotations,
                                   gap = if (between) 5 else NULL, significant = q < .05)
  }
  panels
}

# Arrange the five named grobs in manuscript order. Return a grob without drawing it.
figure_05_composite <- function(panels) {
  left <- gridExtra::arrangeGrob(panels$A, panels$B, ncol = 1, heights = c(.56, .44))
  right <- gridExtra::arrangeGrob(panels$C, panels$D, panels$E, ncol = 1, heights = c(.40, .24, .36))
  gridExtra::arrangeGrob(left, right, ncol = 2, widths = c(.62, .38))
}

# Reviewer entry point. From the workflow root, draw one panel or the composite on
# the active device. Defaults to the supplied aggregate tables. Return the grob invisibly.
draw_figure_05 <- function(panel = "all", table_dir = "figures/figure_05/data/reference_tables") {
  panel <- match.arg(panel, c("all", LETTERS[1:5]))
  panels <- figure_05_panels(read_figure_05(table_dir))
  plot <- if (panel == "all") figure_05_composite(panels) else panels[[panel]]
  grid::grid.newpage()
  grid::grid.draw(plot)
  invisible(plot)
}
