# Figure 4 drawing functions, adapted from SanikaPaper/data/fig4_panels.R.
# Source from 03_draw_figure_04.R. All panel functions draw on the active device.

# Select a rectangle (left, right, bottom, top) and margins in lines. Requires an open page.
begin_panel <- function(region, margins) {
  par(fig = region, new = TRUE, mar = margins, cex = 1)
}
# Place a one-letter panel identifier on the active plot.
panel_tag <- function(panel) mtext(panel, side = 3, line = .1, adj = 0, font = 2, cex = 1.3)

# Format CD4/CD8 state identifiers for the heatmap. Returns one label per input.
# Source: VS/analysis/redraw_fig4b_with_cohort_annotations.R.
pretty_state <- function(x) {
  out <- sub("^cd([48])_c[0-9]+_", "CD\\1 ", tolower(x), ignore.case = TRUE)
  out <- gsub("_", "-", out)
  replacements <- c(
    "t-teff" = "t-Teff", "p-tex" = "p-Tex", "tex" = "Tex",
    "teff" = "Teff", "tcm" = "Tcm", "trm" = "Trm", "treg" = "Treg",
    "tstr" = "Tstr", "tisg" = "Tisg", "tfh" = "Tfh", "th17" = "Th17",
    "tctl" = "Tctl", "tsen" = "Tsen", "tn" = "Tn", "fhit" = "FHIT",
    "lef1" = "LEF1", "ankrd55" = "ANKRD55", "tcf7" = "TCF7",
    "slc40a1" = "SLC40A1", "klrg1" = "KLRG1", "cd244" = "CD244",
    "sema4a" = "SEMA4A"
  )
  for (from in names(replacements)) {
    out <- gsub(from, replacements[[from]], out, ignore.case = TRUE)
  }
  out
}

# Return a panel A drawing function from one row per cohort pair and one inference row.
similarity_panel <- function(pairs, summary) {
  note <- sprintf("Mean response - baseline = %.2f\nCohort-bootstrap 95%% CI %.2f to %.2f\nPaired-edge P(response > baseline) = %.3f",
                  summary$mean_delta, summary$ci_low, summary$ci_high, summary$p_value)
  function(region) {
    begin_panel(region, c(4.5, 5, 2.3, 1))
    x <- pairs$baseline
    y <- pairs$response
    plot(x, y, type = "n", xlim = c(-1, 1), ylim = c(-1, 1),
         xlab = "Baseline composition similarity (Spearman rho)",
         ylab = "Response-effect similarity (Spearman rho)")
    
    abline(h = axTicks(2), v = axTicks(1), col = "#E8E8E8")
    abline(0, 1, lty = 2, col = "grey50")
    
    xx <- seq(min(x), max(x), length.out = 100)
    fit <- predict(lm(y ~ x), newdata = data.frame(x = xx), interval = "confidence")
    polygon(c(xx, rev(xx)), c(fit[, 2], rev(fit[, 3])), border = NA, col = "#E6DBEB")
    lines(xx, fit[, 1], col = "#6A3D9A", lwd = 2)
    
    points(x, y, pch = 16, col = adjustcolor("#54278F", .78))
    legend("topleft", legend = strsplit(note, "\n", fixed = TRUE)[[1]], bg = "white", cex = .82)
    panel_tag("A")
  }
}

# Return a panel D drawing function from one row per tested cohort characteristic.
permanova_panel <- function(stats) {
  stats <- stats[order(stats$r2), ]
  function(region) {
    begin_panel(region, c(4.3, 6.4, 2, 1))
    y <- barplot(stats$r2, xlim = c(0, max(stats$r2) * 1.46), horiz = TRUE,
                 names.arg = stats$label, col = "#6B7280", border = NA,
                 las = 1, xlab = "Univariable PERMANOVA R2")
    text(stats$r2 + .012, y, sprintf("R2=%.2f; adj.R2=%.2f; P=%.3f",
                                    stats$r2, stats$adjusted, stats$p), adj = 0, cex = .72)
    panel_tag("D")
  }
}

# Return a panel C drawing function from the core and expanded pooling tables.
precision_panel <- function(pooled) {
  core <- pooled$core
  expanded <- pooled$expanded[match(core$state, pooled$expanded$state), ]
  stopifnot(nrow(core) > 0, !anyNA(expanded$se))
  
  p <- binom.test(sum(expanded$se < core$se), nrow(core), alternative = "greater")$p.value
  palette <- c(Positive = "#2166AC", Negative = "#B2182B")
  message("C: exact one-sided sign-test P = ", signif(p, 4))
  
  function(region) {
    begin_panel(region, c(4, 5, 2, 1))
    plot(NA_real_, NA_real_, xlim = c(.52, 2.12),
         ylim = c(min(expanded$se, core$se) * .9, max(core$se) * 1.11),
         xaxt = "n", xlab = "", ylab = "Random-effects standard error")
    abline(h = axTicks(2), col = "#E8E8E8")
    # x=1 for core, x=2 for expanded
    axis(1, 1:2, c("4 scRNA cohorts", "4 scRNA + 3 bulk cohorts"))
    segments(1, core$se, 2, expanded$se, col = "grey70", lwd = 1.8)
    points(rep(1, nrow(core)), core$se, pch = 16, col = palette[1 + (core$pooled_g < 0)])
    points(rep(2, nrow(core)), expanded$se, pch = 16, col = palette[1 + (expanded$pooled_g < 0)])
    
    # sort the state by core$se
    ix <- order(core$se)
    y <- seq(min(core$se) * .72, max(core$se), length.out = nrow(core))
    segments(.93, y, .99, core$se[ix], col = "grey45")
    text(.915, y, core$state_label[ix], adj = 1, cex = .7)
    
    y_top <- max(core$se) * 1.07
    segments(1, y_top, 2, y_top, lty = 2)
    text(1.54, y_top, sprintf("P = %.2g", p), pos = 1, cex = .85)
    
    legend("topright", inset = c(.15, .19), legend = names(palette), pch = 16, col = palette,
           title = "Effect direction", cex = .8, bty = "n")
    panel_tag("C")
  }
}

# Return a panel E drawing function from the three treatment-specific pooling tables.
regimen_panel <- function(pooled) {
  # treatment-defined cohort set
  sets <- pooled[c("rl", "davar", "sg")]
  stats <- do.call(rbind, lapply(names(sets), function(set) transform(sets[[set]], set = set)))
  
  # order the states by their mean
  means <- sort(tapply(stats$pooled_g, stats$state_label, mean))
  position <- match(stats$state_label, names(means)) + c(-.24, 0, .24)[match(stats$set, names(sets))]
  
  colors <- c(rl = "#4C78A8", davar = "#F58518", sg = "#54A24B")
  function(region) {
    begin_panel(region, c(4.5, 8.6, 2, 1))
    plot(NA_real_, NA_real_, xlim = extendrange(c(stats$ci_low, stats$ci_high), f = .035),
         ylim = c(.45, length(means) + .6), yaxt = "n",
         xlab = "Pooled Hedges' g (responder minus nonresponder)", ylab = "")
    abline(v = axTicks(1), col = "#E8E8E8")
    abline(v = 0, col = "grey55")
    
    #bars
    rect(pmin(0, stats$pooled_g), position - .10, pmax(0, stats$pooled_g), position + .10,
         col = adjustcolor(unname(colors[stats$set]), .9), border = NA)
    segments(stats$ci_low, position, stats$ci_high, position, col = "#444444") #CI
    
    axis(2, seq_along(means), names(means), las = 1, cex.axis = .75)
    legend("topleft", legend = c("Riaz + Lee (anti-PD-1)", "Davar single-cell (anti-PD-1 + TLR9 agonist)",
                                  "Sade-Feldman + Gide (anti-PD-1 +/- anti-CTLA-4)"),
           fill = colors, cex = .72, bg = "white")
    panel_tag("E")
  }
}

# Return the panel B heatmap drawing function from the effect table and cohort annotations.
# Missing effects are mean-imputed for tree construction only; their tiles remain grey.
response_heatmap <- function(effects, annotations_path) {
  
  x <- effect_matrix(effects)
  
  fill <- x
  # mean-imputation
  for (i in seq_len(nrow(fill))) {
    missing <- !is.finite(fill[i, ])
    fill[i, missing] <- mean(fill[i, !missing])
  }
  fill[!is.finite(fill)] <- 0
  
  # prep cluster
  ## Cluster states by Euclidean distance across cohorts.
  row_tree <- hclust(dist(fill), method = "average")
  ## Cluster cohorts by Spearman correlation across states.
  cohort_cor <- cor(fill, method = "spearman")
  col_tree <- hclust(as.dist(1 - cohort_cor), method = "average")
  
  ## Keep x in its original order. pheatmap applies both tree orders when drawing.
  ## Only fill was imputed. Missing effects in x will appear grey.
  x[!is.finite(x)] <- NA_real_
  
  ## One lineage annotation per heatmap row, matched by the original state ID.
  lineage <- data.frame(
    Lineage = toupper(substr(rownames(x), 1, 3)),
    row.names = rownames(x)
  )
  
  # prep metadata and annotations
  metadata <- read.csv(annotations_path, check.names = FALSE, row.names = 1)
  metadata <- metadata[colnames(x), , drop = FALSE]
  stopifnot(!anyNA(metadata))
  plus_minus <- rawToChar(as.raw(c(0xC2, 0xB1)))
  metadata[["Treatment regimen"]] <- gsub(
    plus_minus, "+/-", metadata[["Treatment regimen"]], fixed = TRUE, useBytes = TRUE
  )
  cohorts <- c(`17_169` = "Davar et al. (bulk)", `17169-sc` = "Davar et al. (single-cell)",
               Aust = "Lee et al.", IMvigor210 = "Mariathasan et al.", VIG = "Cillo et al.",
               Sade = "Sade-Feldman et al.", Huuhtanen = "Huuhtanen",
               Gide = "Gide", Liu = "Liu", Riaz = "Riaz", Yost = "Yost")
  states <- pretty_state(rownames(x))
  annotations <- list(
    "Treatment regimen" = c("Anti-PD-1" = "#4E79A7", "Anti-PD-L1" = "#59A14F",
      "TLR9 agonist + anti-PD-1" = "#F28E2B", "Anti-PD-1 + chemotherapy" = "#E15759",
      "Anti-PD-1 +/- anti-CTLA-4" = "#B07AA1", "Anti-PD-1 + anti-LAG-3" = "#76B7B2",
      "Anti-PD-1 +/- anti-LAG-3" = "#EDC948"),
    "Cancer type" = c(Melanoma = "#6A3D9A", NSCLC = "#1F78B4",
      "Basal cell carcinoma" = "#E6AB02", "Urothelial carcinoma" = "#A6761D"),
    "Resolution" = c("Bulk RNA-seq" = "#00865A", "Single-cell RNA-seq" = "#D62728"),
    "Lineage" = c(CD4 = "#7B61A8", CD8 = "#008C95")
  )
  palette <- colorRampPalette(c("#3B70B2", "#F7F7F7", "#C74343"))(101)
  breaks <- seq(-1.5, 1.5, length.out = 102)
  
  function(region) {
    # region contains left, right, bottom, top in fractions of the full figure.
    panel <- grid::viewport(
      x = mean(region[1:2]),
      y = mean(region[3:4]),
      width  = region[2] - region[1],
      height = region[4] - region[3],
      clip = "on"
    )
    grid::pushViewport(panel)
    on.exit(grid::popViewport(), add = TRUE)
    
    heatmap <- pheatmap::pheatmap(
      x,
      scale = "none",
      cluster_rows = row_tree,
      cluster_cols = col_tree,
      labels_row = states,
      labels_col = unname(cohorts[colnames(x)]),
      annotation_row = lineage,
      annotation_col = metadata,
      annotation_colors = annotations,
      color = palette,
      breaks = breaks,
      legend_breaks = seq(-1.5, 1.5, 0.5),
      na_col = "#8C8C8C",
      border_color = NA,
      main = "B. Cohort response effects (Cohen's d)",
      silent = TRUE
    )
    
    grid::grid.draw(heatmap$gtable)
  }
}
