# Draw Figure 4A–E and the assembled figure from saved statistics.
# Inputs: the five CSVs under output/tables/ and data/Fig4B_cohort_annotations.csv.
# Outputs: figures/figure_04/output/Fig4{A,B,C,D,E}.png and Fig4.png.
# From the workflow root: Rscript figures/figure_04/scripts/03_draw_figure_04.R
# Layout and drawing code adapted from SanikaPaper/data/rebuild_fig4.R and fig4_panels.R.

# 1. Load the numerical tables and drawing functions
figure_dir <- "figures/figure_04"
out <- file.path(figure_dir, "output")
tables <- file.path(out, "tables")
source(file.path(figure_dir, "R", "fig4_methods.R"))
source(file.path(figure_dir, "R", "fig4_plots.R"))

effects <- read.csv(file.path(tables, "fig4_cohort_state_effects.csv"))
pairs <- read.csv(file.path(tables, "fig4A_cohort_pairs.csv"))
summary_a <- read.csv(file.path(tables, "fig4A_inference.csv"))
pool_table <- read.csv(file.path(tables, "fig4CE_pooled_effects.csv"))
pooled <- split(pool_table, pool_table$cohort_set)
permanova <- read.csv(file.path(tables, "fig4D_permanova.csv"))
annotations <- file.path(figure_dir, "data", "Fig4B_cohort_annotations.csv")

# 2. Build the five panels
plots <- list(A = similarity_panel(pairs, summary_a),
              B = response_heatmap(effects, annotations),
              C = precision_panel(pooled),
              D = permanova_panel(permanova),
              E = regimen_panel(pooled))
regions <- list(A = c(0, .5, .70, 1), B = c(0, .5, .22, .70),
                C = c(.5, 1, .57, 1), D = c(0, .5, 0, .22), E = c(.5, 1, 0, .57))

# 3. Export panels at the dimensions used by the manuscript redraw
# Save one PNG at the given pixel dimensions. draw() draws onto the initialized page.
# Closes the graphics device even if a panel fails; plotting errors propagate.
save_png <- function(path, width, height, draw) {
  png(path, width = width, height = height, res = 260, bg = "white")
  on.exit(dev.off())
  par(mar = rep(0, 4))
  plot.new()
  draw()
}
for (panel in names(plots)) {
  region <- regions[[panel]]
  save_png(file.path(out, paste0("Fig4", panel, ".png")),
           round(4531 * diff(region[1:2])), round(4688 * diff(region[3:4])),
           function() plots[[panel]](c(0, 1, 0, 1)))
}
save_png(file.path(out, "Fig4.png"), 4531, 4688, function() {
  for (panel in names(plots)) plots[[panel]](regions[[panel]])
})
