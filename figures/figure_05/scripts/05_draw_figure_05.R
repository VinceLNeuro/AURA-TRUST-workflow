# Export Figure 5A-E and the composite without running any prediction models.
# Inputs: three cohort-level metrics tables and data/Fig4DE_cohort_context_annotations.csv.
# Outputs: figures/figure_05/output/Fig5{A,B,C,D,E}.png and Fig5.png.
# Run from the workflow root: Rscript figures/figure_05/scripts/05_draw_figure_05.R

# 1. Choose one complete set of summary tables for the entire figure
source("figures/figure_05/R/figure_05_plots.R")
fig_dir <- "figures/figure_05"
out_dir <- file.path(fig_dir, "output")
table_dir <- file.path(out_dir, "tables")
files <- c("expanded_method_performance.csv", 
           "Fig5BC_zero_shot_metrics.csv",
           "melanoma_treatment_transfer_metrics.csv")
available <- file.exists(file.path(table_dir, files))
if (!any(available)) {
  table_dir <- file.path(fig_dir, "data", "reference_tables")
} else if (!all(available)) {
  stop("Incomplete regenerated table set. Missing: ", paste(files[!available], collapse = ", "),
       ". Complete steps 02-04 or call draw_figure_05() for the archived tables.")
}
message("Drawing all panels from ", table_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 2. Build the panels once; save the standalone images and the composite
# Use an in-memory device for grid text measurements before opening the PNGs.
grDevices::pdf(NULL)
on_device <- grDevices::dev.cur()
panels <- figure_05_panels(read_figure_05(table_dir))
plots <- c(panels, list(composite = figure_05_composite(panels)))
grDevices::dev.off(on_device)

width <- c(A = 10, B = 13, C = 5, D = 5, E = 9, composite = 21)
height <- c(A = 7, B = 5.4, C = 4, D = 3, E = 4.5, composite = 12)
for (name in names(plots)) {
  filename <- if (name == "composite") "Fig5.png" else paste0("Fig5", name, ".png")
  grDevices::png(file.path(out_dir, filename), width = width[name], height = height[name],
                 units = "in", res = 180, bg = "white")
  tryCatch({
    grid::grid.newpage()
    grid::grid.draw(plots[[name]])
  }, finally = grDevices::dev.off())
}
