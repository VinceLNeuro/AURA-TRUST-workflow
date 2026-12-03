# Build CD8 and CD4 balanced marker models from the original Seurat references.
# Adapted from VS/analysis/public_ici_extension/03_build_balanced_atlas_markers.R.
# Inputs: CD8_Obj.rds and CD4.rds. Outputs: two *_balanced_cellMarkers.rds and a sampling CSV.
# Run from /ix/hpark/tvl/AURA-TRUST-workflow with
# Rscript figures/figure_03/scripts/bulk/01_build_markers.R

suppressPackageStartupMessages({
  library(Seurat)
  library(cellGeometry)
})

# 1. Paths and original sampling settings
set.seed(177)
max_cells_per_state <- 2500L
# cellGeometry uses forked mclapply; Windows requires a single worker.
cores <- 1L
out_dir <- "figures/figure_03/output/bulk/harmonized"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

references <- c(
  CD8 = "figures/data/reference/CD8_Obj.rds",
  CD4 = "figures/data/reference/CD4.rds"
)

# Read raw counts from the Seurat reference default assay, with a legacy slot fallback.
# Returns genes by cells, writes nothing, and requires a counts layer or slot.
get_counts <- function(obj) {
  assay <- obj[[DefaultAssay(obj)]]
  tryCatch(
    LayerData(assay, layer = "counts"),
    error = function(e) GetAssayData(obj, assay = DefaultAssay(obj), slot = "counts")
  )
}

# 2. Preserve the original CD8-then-CD4 RNG stream across a fresh build.
# A partial cache would skip sampling for one lineage and alter the other.
existing <- file.exists(file.path(out_dir, paste0(names(references), "_balanced_cellMarkers.rds")))
if (any(existing) && !all(existing)) stop("Partial marker cache. Use both archived markers or rebuild both in a fresh output directory.")
sampling_log <- list()
for (lineage in names(references)) {
  cache <- file.path(out_dir, paste0(lineage, "_balanced_cellMarkers.rds"))
  if (file.exists(cache)) {
    message("Using existing marker cache: ", cache)
    next
  }

  message("Loading ", lineage, " atlas")
  obj <- readRDS(references[[lineage]])
  labels <- as.character(obj$cell.type)
  selected <- unlist(lapply(split(seq_along(labels), labels), function(idx) {
    if (length(idx) <= max_cells_per_state) idx else sample(idx, max_cells_per_state)
  }), use.names = FALSE)
  labels_balanced <- labels[selected]
  counts <- get_counts(obj)[, selected, drop = FALSE]
  keep_gene <- Matrix::rowSums(counts) > 0
  counts <- counts[keep_gene, , drop = FALSE]

  sampling_log[[lineage]] <- data.frame(
    lineage = lineage,
    state = names(table(labels)),
    atlas_cells = as.integer(table(labels)),
    marker_cells = as.integer(table(labels_balanced)[names(table(labels))]),
    stringsAsFactors = FALSE
  )

  message(sprintf("Building markers from %s genes x %s balanced cells", nrow(counts), ncol(counts)))
  mk <- cellMarkers(
    scdata = counts,
    subclass = labels_balanced,
    cellgroup = NULL,
    dual_mean = TRUE,
    cores = cores,
    sliceMem = 8
  )
  attr(mk, "reference_file") <- normalizePath(references[[lineage]], winslash = "/", mustWork = TRUE)
  attr(mk, "sampling_seed") <- 177L
  attr(mk, "max_cells_per_state") <- max_cells_per_state
  saveRDS(mk, cache, compress = "xz")
  rm(obj, counts, mk); invisible(gc())
}

if (length(sampling_log)) {
  current <- do.call(rbind, sampling_log)
  log_path <- file.path(out_dir, "balanced_marker_sampling.csv")
  if (file.exists(log_path)) {
    prior <- read.csv(log_path, check.names = FALSE)
    current <- rbind(prior[!prior$lineage %in% unique(current$lineage), , drop = FALSE], current)
  }
  write.csv(current, log_path, row.names = FALSE)
}
