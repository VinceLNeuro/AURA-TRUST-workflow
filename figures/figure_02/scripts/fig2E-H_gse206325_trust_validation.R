#!/usr/bin/env Rscript
# GSE206325 independent AURA/TRUST validation.
#
# Exact/locked AURA settings used where applicable:
#   - reference capped/balanced by state
#   - log-normalization, 3,000 variable features, scaling, 30 PCs
#   - anchor transfer on PCs 1:20
#   - k = 10 reference-neighbor vote
#   - assignment requires >=5 agreeing neighbors
#
# TRUST:
#   cell_clr <- 0.5 * log((same + 0.5) / (k - same + 0.5))
#     later patient/state mean, followed by an equal-weight mean across patients.
#
# Exact original simulation settings used where applicable:
#   N_SAMPLES=25, TIMES=3, seed=42, dual_mean=TRUE,
#   count_space=TRUE, arith_mean=TRUE, equal weights, use_filter=FALSE.

options(stringsAsFactors = FALSE, future.globals.maxSize = Inf)

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(Seurat)
  library(FNN)
  library(cellGeometry)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")

# set.seed(20260724) #atlas mapping

########## Define Path ##########

data_dir <- file.path("figures", "data", "GSE206325")
out_dir <- file.path("figures", "figure_02", "output", "GSE206325_TRUST_validation_heldout")
# out_dir <- file.path("figures", "figure_02", "output", "GSE206325_TRUST_validation_atlas_mapped")
cache_dir <- file.path(out_dir, "cache")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

## INPUT
sce_path <- file.path(data_dir, "GSE206325_data_SingleCellExperiment_object.Rda")
cluster_path <- file.path(data_dir, "GSE206325_full_HCC_cluster_annotation.csv.gz")
sample_path <- file.path(data_dir, "GSE206325_sample_annots_Liver_Treated_patients.csv.gz")

## for atlas mapping
# reference_cache <- c(
#   CD8 = file.path(
#     "figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/CD8_balanced_locked_reference.rds"
#   ),
#   CD4 = file.path(
#     "figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/CD4_atlas_balanced_mapping_reference.rds"
#   )
# )

required <- c(sce_path, cluster_path, sample_path)
missing <- required[!file.exists(required)]
if (length(missing)) stop("Missing required file(s): ", paste(missing, collapse = ", "))


#### Settings documented for the held-out analysis ####
split_seed <- c(CD4 = 20260725, CD8 = 20260726)
reference_cap <- 2500
n_features <- 3000
n_pcs <- 30
mapping_dims <- 1:20
k <- 10
minimum_votes <- 5


########## Analysis ##########

message("Loading official GSE206325 SingleCellExperiment...")
sce_env <- new.env(parent = emptyenv())
loaded <- load(gzfile(sce_path), envir = sce_env)
if (!"sce" %in% loaded) stop("Expected object `sce` not found in deposited Rda")
sce <- sce_env[["sce"]]
rm(sce_env)
invisible(gc())

cluster_annot <- read.csv(gzfile(cluster_path), check.names = FALSE)
sample_annot <- read.csv(gzfile(sample_path), check.names = FALSE,
                         na.strings = c("", "NA"))

state_key <- cluster_annot %>%
  filter(type %in% c("CD4", "CD8"), is.na(exclude)) %>%
  transmute(
    cluster_ID = as.integer(cluster_ID),
    lineage = type,
    deposited_state = subgroup
  ) %>%
  distinct()

# All cell infos here
cell_meta <- as.data.frame(colData(sce)) %>%
  transmute(
    cell = rownames(.),
    sample_ID = as.integer(cell_to_sample_ID),
    cluster_ID = as.integer(cell_to_cluster),
    barcode = as.character(barcodes)
  ) %>%
  left_join(state_key, by = "cluster_ID") %>%
  left_join(
    sample_annot %>%
      transmute(
        sample_ID = as.integer(sample_ID),
        patient_ID = as.character(patient_ID),
        tissue = as.character(tissue),
        response = case_when(
          treatment_Resp == "anti-PD1_R" ~ "R",
          treatment_Resp == "anti-PD1_NR" ~ "NR",
          TRUE ~ NA_character_
        )
      ),
    by = "sample_ID"
  )

cell_meta <- cell_meta %>%
  filter(lineage %in% c("CD4", "CD8"), !is.na(deposited_state))

if (!nrow(cell_meta)) stop("No CD4/CD8 cells recovered from deposited labels")

deposited_inventory <- cell_meta %>%
  count(lineage, deposited_state, name = "n_cells") %>%
  left_join(
    # patient coverage for each state
    cell_meta %>% distinct(lineage, deposited_state, patient_ID) %>%
      count(lineage, deposited_state, name = "n_patients"),
    by = c("lineage", "deposited_state")
  ) %>%
  arrange(lineage, deposited_state)

## SAVE
write.csv(deposited_inventory,
          file.path(out_dir, "deposited_state_inventory_audit.csv"),
          row.names = FALSE)

# Process counts
counts_all <- assay(sce, "counts")
sce_dimensions <- dim(sce)
cell_index <- match(cell_meta$cell, colnames(counts_all))
if (anyNA(cell_index)) stop("Cell metadata did not match deposited count matrix")
# Only the count assay is needed below.  The deposited SCE also retains large
# auxiliary assays, so release the container before cellGeometry allocates its
# dense, subclass-wise working slices.
rm(sce)
invisible(gc())


########## [DEPRECATED] Prepare and Map to Ref ##########

# # cor.test with method and Ha input
# safe_cor <- function(x, y, method = "pearson", alternative = "two.sided") {
#   # validate
#   ok <- is.finite(x) & is.finite(y)
#   x <- x[ok]; y <- y[ok]
#   if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) {
#     return(tibble(n = length(x), estimate = NA_real_, p_value = NA_real_))
#   }
#   
#   z <- suppressWarnings(cor.test(x, y, method = method,
#                                  alternative = alternative, exact = FALSE))
#   tibble(n = length(x), estimate = unname(z$estimate), p_value = z$p.value)
# }
# 
# # calculate and store
# association_table <- function(dat, x, y, expected = "greater", label) {
#   p <- safe_cor(dat[[x]], dat[[y]], "pearson", "two.sided") %>%
#     mutate(analysis = label, method = "Pearson", alternative = "two-sided")
#   s <- safe_cor(dat[[x]], dat[[y]], "spearman", "two.sided") %>%
#     mutate(analysis = label, method = "Spearman", alternative = "two-sided")
#   pe <- safe_cor(dat[[x]], dat[[y]], "pearson", expected) %>%
#     mutate(analysis = label, method = "Pearson",
#            alternative = expected)
#   bind_rows(p, s, pe) %>%
#     select(analysis, method, alternative, n, estimate, p_value)
# }
# 
# ## ***TRUST aggregation (patient -> state)***
# patient_balanced <- function(dat, value, state_col = "assigned_state") {
#   dat %>%
#     filter(!is.na(patient_ID), !is.na(.data[[state_col]]),
#            is.finite(.data[[value]])) %>%
#     group_by(lineage, state = .data[[state_col]], patient_ID) %>%
#     summarise(patient_value = mean(.data[[value]]), .groups = "drop") %>%
#     group_by(lineage, state) %>%
#     summarise(
#       value = mean(patient_value),
#       n_patients = n(),
#       patient_sd = sd(patient_value),
#       .groups = "drop"
#     )
# }

# # [DEPRECATED] Map to ref (lineage of CD4/8)
# prepare_and_map <- function(lineage_now) {
#   message("Mapping GSE206325 ",lineage_now," cells to the locked atlas reference...")
#   
#   cache_file <- file.path(cache_dir, paste0(lineage_now, "_mapping.rds"))
#   if (file.exists(cache_file)) return(readRDS(cache_file)) # if exist read, if not create
# 
#   md <- cell_meta %>% filter(lineage == lineage_now)
#   global_idx <- match(md$cell, colnames(counts_all))
#   # subset count mat
#   query_counts_all <- counts_all[, global_idx, drop = FALSE]
#   query_md <- data.frame(
#     deposited_state = md$deposited_state,
#     patient_ID = md$patient_ID,
#     sample_ID = md$sample_ID,
#     tissue = md$tissue,
#     response = md$response,
#     row.names = md$cell
#   )
#   # seurat obj for query
#   query_all <- CreateSeuratObject(
#     counts = query_counts_all, meta.data = query_md
#   )
#   
#   # Filter to only mapping genes (HVGs in ref)
#   ref <- readRDS(reference_cache[[lineage_now]])
#   mapping_genes <- VariableFeatures(ref) #3000 HVGs
#   
#   present_mapping <- intersect(mapping_genes, rownames(query_all))
#   query_counts <- Matrix::Matrix(
#     0, nrow = length(mapping_genes), ncol = ncol(query_all), sparse = TRUE,
#     dimnames = list(mapping_genes, colnames(query_all))
#   )
#   query_counts[present_mapping, ] <- SeuratObject::LayerData(
#     query_all[["RNA"]], layer = "counts"
#   )[present_mapping, , drop = FALSE]
#   
#   # Recreate seurat object for filtered matrix of query
#   query <- CreateSeuratObject(
#     counts = query_counts,
#     meta.data = query_md[colnames(query_counts), , drop = FALSE]
#   )
#   rm(query_all, query_counts)
#   invisible(gc())
#   
#   
#   ### Normalize and Map ###
#   query <- NormalizeData(query, verbose = FALSE)
#   query <- ScaleData(query, features = mapping_genes, verbose = FALSE)
#   query <- RunPCA(query, features = mapping_genes, npcs = 30,
#                   verbose = FALSE)
#   
#   anchors <- FindTransferAnchors(
#     reference = ref, query = query, dims = 1:20,
#     features = mapping_genes, reference.reduction = "pca",
#     verbose = FALSE
#   )
#   mapped <- MapQuery(
#     anchorset = anchors, query = query, reference = ref,
#     refdata = list(predicted.celltype = "cell.type"),
#     reference.reduction = "pca", reduction.model = NULL,
#     verbose = FALSE
#   )
# 
#   # KNN voting
#   ref_pca <- Embeddings(ref, "pca")[, 1:20, drop = FALSE]
#   query_pca <- Embeddings(mapped, "ref.pca")[, 1:20, drop = FALSE]
#   nn <- FNN::get.knnx(ref_pca, query_pca, k = 10)[["nn.index"]]
#   ref_labels <- as.character(ref[["cell.type"]][, 1])
#   n_states <- length(unique(ref_labels))
# 
#   vote <- lapply(seq_len(nrow(nn)), function(i) {
#     labs <- ref_labels[nn[i, ]] #ref label for the query cell
#     tab <- sort(table(labs), decreasing = TRUE)
#     assigned <- if (max(tab) >= 5) names(tab)[1] else NA_character_
#     
#     # count the vote number (same_state_neighbors_k10)
#     same <- if (is.na(assigned)) NA_integer_ else
#       sum(labs == assigned)
#     
#     # proportion of each state
#     p <- as.numeric(tab) / sum(tab)
#     # entroypy of the neighborhood
#     entropy <- -sum(p * log(p)) / log(n_states)
#     
#     c(assigned_state = assigned, same = same, entropy = entropy)
#   })
# 
#   vote_mat <- do.call(rbind, vote)
#   
#   # Add to the query cell metadata
#   labels <- query_md
#   labels$cell <- rownames(query_md)
#   labels$lineage <- lineage_now
#   labels$assigned_state <- vote_mat[, "assigned_state"]
#   labels$same_state_neighbors_k10 <- as.integer(vote_mat[, "same"])
#   labels$neighbor_entropy <- as.numeric(vote_mat[, "entropy"])
#   labels$cell_TRUST <- labels$same_state_neighbors_k10 / 10
#   
#   
#   # Get the mapped metadata
#   mapped_md <- mapped[[]]
#   transfer_col <- intersect(
#     c("predicted.predicted.celltype", "predicted.celltype"),
#     colnames(mapped_md)
#   )[1]
#   
#   #### 1. classification_correct: get the transferred label ("truth") VS vote assigned state ("pred")
#   labels$transfer_label <- if (!is.na(transfer_col)) {
#     as.character(mapped_md[rownames(query_md), transfer_col])
#   } else {
#     NA_character_
#   }
#   labels$classification_correct <- as.integer(
#     labels$assigned_state == labels$transfer_label
#   )
#   
#   #### 2. neighborhood_purity
#   labels$neighborhood_purity <- labels$cell_TRUST
#   
#   ans <- list(
#     labels = labels,       #*cell meta table
#     query_pca = query_pca, #*proxy for mapped obj
#     reference_inventory = as.data.frame(table(ref_labels)),
#     settings = list(
#       n_reference = ncol(ref), n_query = ncol(query),
#       n_mapping_genes = length(mapping_genes),
#       reference_file = normalizePath(reference_cache[[lineage_now]],
#                                      winslash = "/"),
#       dims = "1:20", k = 10, majority_threshold = 5
#     )
#   )
#   saveRDS(ans, cache_file, compress = FALSE)
#   rm(ref, query, mapped, anchors, query_counts_all)
#   invisible(gc())
#   ans
# }


########## [NEW] Prepare and Map to HELDOUT ##########

# Build a within-study reference and map held-out cells for one lineage.
# Input: "CD4" or "CD8"; uses `cell_meta` and the genes-by-cells `counts_all`.
# Returns and saves a list with labels and query_pca in identical cell order.
# Stops if cell IDs are duplicated, counts are missing, or a state cannot split.

prepare_and_map <- function(lineage_now) {
  
  # 1. Split the cells within each deposited state ---------------------------
  md <- cell_meta[cell_meta$lineage == lineage_now,
                  c("cell", "deposited_state", "patient_ID",
                    "sample_ID", "tissue", "response")]
  names(md)[names(md) == "deposited_state"] <- "true_state"
  md$true_state <- as.character(md$true_state)
  
  stopifnot(nrow(md) > 0, !anyNA(md$true_state),
            !anyDuplicated(md$cell), all(md$cell %in% colnames(counts_all)))
  rownames(md) <- md$cell
  
  # split all cells into state vectors
  cells_by_state <- split(md$cell, md$true_state)
  if (any(lengths(cells_by_state) < 2)) {
    stop("A state has too few cells to split in ", lineage_now)
  }
  
  # store all state ref into 1 vector
  set.seed(split_seed[[lineage_now]])
  reference_cells <- character()
  for (state_cells in cells_by_state) {
    n_reference <- min(reference_cap, length(state_cells) %/% 2) #correspond to methods file on onedrive 
    selected <- sample.int(length(state_cells), size = n_reference)
    reference_cells <- c(reference_cells, state_cells[selected])
  }
  
  # Preserve the input order of the held-out cells for plotting and comparison.
  query_cells <- md$cell[!md$cell %in% reference_cells] #heldout
  stopifnot(length(intersect(reference_cells, query_cells)) == 0,
            length(reference_cells) + length(query_cells) == nrow(md))
  
  # 2. Fit the reference using only its own cells ---------------------------
  ref_md <- md[reference_cells, , drop = FALSE]
  ref <- CreateSeuratObject(
    counts = counts_all[, reference_cells, drop = FALSE],
    meta.data = ref_md
  )
  ref$cell.type <- ref_md$true_state
  
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = n_features, verbose = FALSE)
  mapping_genes <- VariableFeatures(ref)
  ref <- ScaleData(ref, features = mapping_genes, verbose = FALSE)
  ref <- RunPCA(ref, features = mapping_genes, npcs = n_pcs, verbose = FALSE)
  ref <- RunUMAP(ref, reduction = "pca", dims = mapping_dims,
                 return.model = TRUE, verbose = FALSE)
  
  # 3. Project the held-out cells into the reference PCA space --------------
  # Normalize from the full count matrix so each cell's library size includes
  # all genes. Use the reference variable genes for scaling, PCA, and anchors.
  query_md <- md[query_cells, , drop = FALSE]
  query <- CreateSeuratObject(
    counts = counts_all[, query_cells, drop = FALSE],
    meta.data = query_md
  )
  query <- NormalizeData(query, verbose = FALSE)
  query <- ScaleData(query, features = mapping_genes, verbose = FALSE)
  query <- RunPCA(query, features = mapping_genes, npcs = n_pcs,
                  verbose = FALSE)
  
  # Map
  anchors <- FindTransferAnchors(
    reference = ref, query = query, features = mapping_genes,
    reference.reduction = "pca", dims = mapping_dims, verbose = FALSE
  )
  mapped <- MapQuery(
    anchorset = anchors, query = query, reference = ref,
    refdata = list(predicted.celltype = "cell.type"),
    reference.reduction = "pca", reduction.model = "umap",
    verbose = FALSE
  )
  
  # 4. Count the 10 reference neighbors for every held-out cell --------------
  ref_pca <- Embeddings(ref, "pca")[, mapping_dims, drop = FALSE]
  query_pca <- Embeddings(mapped, "ref.pca")[, mapping_dims, drop = FALSE]
  
  # Align both label vectors explicitly to the rows passed to neighbor search.
  ref_labels <- ref_md[rownames(ref_pca), "true_state"]
  labels <- query_md[rownames(query_pca),
                     c("true_state", "patient_ID", "sample_ID",
                       "tissue", "response"), drop = FALSE]
  labels$cell <- rownames(labels)
  labels$lineage <- lineage_now
  stopifnot(!anyNA(ref_labels), !anyNA(labels$true_state),
            identical(labels$cell, rownames(query_pca)))
  
  nn <- FNN::get.knnx(ref_pca, query_pca, k = k)$nn.index
  neighbor_labels <- matrix(ref_labels[nn], nrow = nrow(nn), ncol = k)
  
  # One row per query cell, one column per possible reference state.
  states <- sort(unique(ref_labels))
  votes <- vapply(states, function(state) rowSums(neighbor_labels == state),
                  numeric(nrow(nn)))
  stopifnot(all(rowSums(votes) == k))
  
  cell_row <- seq_len(nrow(votes))
  winner_col <- max.col(votes, ties.method = "first")
  winner_votes <- votes[cbind(cell_row, winner_col)]
  accepted <- winner_votes >= minimum_votes
  
  labels$assigned_state <- ifelse(accepted, states[winner_col], NA_character_)
  labels$same_state_neighbors_k10 <- ifelse(accepted, winner_votes, NA_integer_)
  
  # Count support for the query cell's deposited state (true_state_neighbors_k10)
  #   even if the vote selected a different state or failed to reach the assignment threshold.
  true_col <- match(labels$true_state, states)
  stopifnot(!anyNA(true_col))
  labels$true_state_neighbors_k10 <- votes[cbind(cell_row, true_col)]
  
  # 5. Calculate the fields consumed by the Figure 2 redraw -----------------
  
  # A state with zero neighbors contributes zero to Shannon entropy.
  p <- votes / k
  log_p <- matrix(0, nrow = nrow(p), ncol = ncol(p))
  log_p[p > 0] <- log(p[p > 0])
  labels$neighbor_entropy <- -rowSums(p * log_p) / log(length(states)) #scaled
  
  same <- labels$same_state_neighbors_k10
  
  #### CLR of TRUST ####
  labels$cell_clr <- 0.5 * log((same + 0.5) / (k - same + 0.5))
  
  labels$classification_correct <- as.integer(
    labels$assigned_state == labels$true_state
  )
  
  labels$neighborhood_purity <- labels$true_state_neighbors_k10 / k
  
  # Keep the query PCA for panel H and the reference IDs to audit the split.
  result <- list(labels = labels, query_pca = query_pca,
                 reference_cells = reference_cells)
  cache_file <- file.path(cache_dir, paste0(lineage_now, "_mapping.rds"))
  saveRDS(result, cache_file, compress = FALSE)
  result
}


########## Run map ##########

message("Starting held-out CD4 mapping")
cd4_labels <- prepare_and_map("CD4")$labels
invisible(gc())

message("Starting held-out CD8 mapping")
cd8_labels <- prepare_and_map("CD8")$labels

# Both mappings are saved. The full count matrix is no longer needed.
rm(counts_all, cell_meta)
invisible(gc())

heldout_labels <- dplyr::bind_rows(cd4_labels, cd8_labels)
write.csv(
  heldout_labels,
  file.path(out_dir, "heldout_cell_mapping_labels.csv"),
  row.names = FALSE
)



########## RUN 2 - Plotting ##########

# same as 2D aggregation
patient_balanced <- function(values, state, patient) {
  patient_means <- aggregate(values, list(state = state, patient = patient), 
                             mean, na.rm = TRUE)
  patient_means <- patient_means[is.finite(patient_means$x), ]
  aggregate(x ~ state, patient_means, mean)
}

separability_panels <- function(mappings, titles) {
  stopifnot(identical(names(mappings), c("CD4", "CD8"))) #for seed
  
  fields <- c(E = "classification_correct", F = "neighborhood_purity",
              G = "neighbor_entropy", H = "silhouette")
  
  scores <- do.call(rbind, 
    lapply(names(mappings), function(lineage) {
      # Load CD4/8 label file
      mapping <- mappings[[lineage]]
      cells <- mapping$labels
      stopifnot(nrow(cells) == nrow(mapping$query_pca))
      
      # Set seed for silhouette score sampling
      set.seed(20260724 + match(lineage, names(mappings)))
      sampled <- unlist(
        lapply(
          # sample up to 300 cells from each state
          split(seq_len(nrow(cells)), cells$true_state), function(ix) {
            ix[sample.int(length(ix), min(300, length(ix)))]
          }), use.names = FALSE
        )
      # Calculate sil score
      cells$silhouette <- NA_real_
      cells$silhouette[sampled] <- cluster::silhouette(
        as.integer(factor(cells$true_state[sampled])),
        dist(mapping$query_pca[sampled, , drop = FALSE])
      )[, "sil_width"]
      
      
      # Calculate state-patient aggregated scores
      values <- c(TRUST = "cell_clr", fields)
      summaries <- lapply(names(values), function(name) {
        # TRUST (how much support for this pred/mapped state)
        # Other four metrics (performance for the true state)
        state <- if (name == "TRUST") cells$assigned_state else cells$true_state
        statistic <- patient_balanced(cells[[values[[name]]]], state, cells$patient_ID)
        # assign metric name
        names(statistic)[2] <- name
        statistic
      })
      
      # Merge all metrics 
      scores <- Reduce(function(x, y) merge(x, y, by = "state", all = TRUE), summaries)
      scores$lineage <- lineage
      scores
    })
    # rowbind cd4/8
  )
  
  stopifnot(nrow(scores) == 12)
  message("Computed GSE206325 metrics for ", nrow(scores), " states.")
  
  setNames(
    lapply(names(fields), function(panel) { #E,F,G,H
      force(panel)
      function() {
        draw_association(scores$TRUST, scores[[panel]], scores$lineage, scores$state,
                         "TRUST (patient-balanced mean CLR)", titles[[panel]],
                         c(CD4 = "#7860A7", CD8 = "#00868F"),
                         if (panel %in% c("E", "F")) "bottomright" else "topleft")
      }
    }), 
    names(fields) #label the function as E,F,G,H -- so that `panels[["F"]]()` can draw    
  ) 
}

draw_association <- function(x, y, lineage, labels, 
                             xlab, ylab, 
                             colors, 
                             legend_position,
                             annotation = NULL) {
  par(mar = c(4, 4.6, 2, 1.4))
  frame <- data.frame(x = x, y = y)
  trend <- seq(min(x), max(x), length.out = 100)
  #fit with upr and lwr
  fit <- predict(lm(y ~ x, data = frame), newdata = data.frame(x = trend), interval = "confidence")
  
  plot(x, y, type = "n", xlab = xlab, ylab = ylab,
       xlim = extendrange(x, f = .08), ylim = extendrange(c(y, fit), f = .05), bty = "l")
  polygon(c(trend, rev(trend)), c(fit[, "lwr"], rev(fit[, "upr"])), col = "#ECECEC", border = NA)
  lines(trend, fit[, "fit"], lwd = 2)
  points(x, y, pch = 16, cex = 1.2, col = colors[lineage])
  text(x, y, labels, pos = 3, offset = .5, cex = .65, col = colors[lineage], xpd = NA)
  legend(legend_position, legend = names(colors), col = colors, pch = 16,
         title = "Lineage", horiz = TRUE, bty = "n", cex = .85)
  if (!is.null(annotation)) mtext(annotation, 1, line = 2.25, adj = 1, cex = .7)
}


#### Draw Figure 2E–H from the completed GSE206325 held-out mappings ####

# 1. Read the two held-out mappings -------------------------------------------
output_dir <- file.path("figures", "figure_02", "output")
cache_dir <- file.path(output_dir, "GSE206325_TRUST_validation_heldout", "cache")

# Keep CD4 first and CD8 second. The original silhouette sampling seeds
# depend on each lineage's position in this list.
mappings <- list(
  CD4 = readRDS(file.path(cache_dir, "CD4_mapping.rds")),
  CD8 = readRDS(file.path(cache_dir, "CD8_mapping.rds"))
)

# Panel H uses PCA rows by position. Verify that each row is the intended cell.
for (mapping in mappings) {
  stopifnot(identical(mapping$labels$cell, rownames(mapping$query_pca)))
}

# 2. Calculate the 12 state-level points and prepare the four panels ----------
titles <- c(
  E = "Classification consistency",
  F = "Neighborhood purity",
  G = "Normalized state entropy (lower = cleaner)",
  H = "Silhouette"
)

panels <- separability_panels(mappings, titles)

# 3. Save each panel at the original redraw dimensions -----------------------
for (panel in names(panels)) {
  figure_file <- file.path(output_dir, paste0("Fig2", panel, ".png"))
  
  png(figure_file, width = 2188, height = 1563, res = 300, bg = "white")
  tryCatch({
    panels[[panel]]()
    mtext(panel, side = 3, line = 0.2, adj = 0, font = 2, cex = 1.3)
  }, finally = dev.off())
  
  message("Saved ", figure_file)
}




########## SFig2G-I ########## 

# run_simulation <- function(lineage_now) {
#   message("Running original cellGeometry simulation for ", lineage_now, "...")
#   cache <- file.path(cache_dir, paste0(lineage_now, "_simulation_summary.rds"))
#   if (file.exists(cache)) return(readRDS(cache))
# 
#   md <- mapped_labels %>%
#     filter(lineage == lineage_now, !is.na(assigned_state))
#   idx <- match(md$cell, colnames(counts_all))
#   mat <- counts_all[, idx, drop = FALSE]
#   labs <- md$assigned_state
#   keep_genes <- Matrix::rowSums(mat) > 0
#   mat <- mat[keep_genes, , drop = FALSE]
# 
#   mk <- cellMarkers(
#     mat, subclass = labs, cellgroup = NULL,
#     dual_mean = TRUE, cores = 1, sliceMem = 1
#   )
# 
#   set.seed(42)
#   sim_counts <- generate_samples(mk, 25)
#   sim_percent <- sim_counts / rowSums(sim_counts) * 100
#   sim_bulk <- simulate_bulk(mat, samples = sim_counts,
#                             subclass = labs, times = 3)
#   fit <- deconvolute(
#     mk, test = sim_bulk, count_space = TRUE, arith_mean = TRUE,
#     weight_method = "equal", use_filter = FALSE, check_comp = TRUE
#   )
#   pred <- fit$subclass$percent
#   common <- intersect(colnames(sim_percent), colnames(pred))
#   sim_percent <- sim_percent[, common, drop = FALSE]
#   pred <- pred[, common, drop = FALSE]
# 
#   per_state <- bind_rows(lapply(common, function(st) {
#     obs <- sim_percent[, st]
#     prd <- pred[, st]
#     pearson <- suppressWarnings(cor.test(obs, prd, method = "pearson"))
#     n <- length(obs)
#     ccc <- 2 * cov(obs, prd) /
#       (var(obs) + var(prd) +
#          (mean(obs) - mean(prd))^2 * n / (n - 1))
#     tibble(
#       lineage = lineage_now, state = st, n_simulated_samples = n,
#       pearson_r = unname(pearson$estimate),
#       recovery_R2 = unname(pearson$estimate)^2,
#       pearson_p = pearson$p.value,
#       RMSE = sqrt(mean((obs - prd)^2)),
#       CCC = ccc
#     )
#   }))
#   per_state$pearson_p_BH <- p.adjust(per_state$pearson_p, "BH")
# 
#   pooled_obs <- as.vector(sim_percent)
#   pooled_pred <- as.vector(pred)
#   pooled_r <- cor(pooled_obs, pooled_pred)
#   set.seed(42)
#   perm_r <- replicate(1000, {
#     perm <- sample(nrow(pred))
#     cor(as.vector(sim_percent), as.vector(pred[perm, , drop = FALSE]))
#   })
#   pooled_perm_p <- (sum(perm_r >= pooled_r) + 1) / 1001
# 
#   tidy <- expand_grid(
#     sample = rownames(sim_percent),
#     state = common
#   ) %>%
#     mutate(
#       lineage = lineage_now,
#       observed = mapply(function(i, j) sim_percent[i, j], sample, state),
#       predicted = mapply(function(i, j) pred[i, j], sample, state)
#     )
# 
#   ans <- list(
#     per_state = per_state, tidy = tidy,
#     pooled = tibble(
#       lineage = lineage_now, pooled_pearson_r = pooled_r,
#       permutation_p = pooled_perm_p, n_permutations = 1000
#     )
#   )
#   saveRDS(ans, cache, compress = FALSE)
#   rm(mat, mk, sim_bulk, fit, pred)
#   invisible(gc())
#   ans
# }
# 
# simulation <- lapply(c("CD4", "CD8"), run_simulation)
# names(simulation) <- c("CD4", "CD8")
# recovery <- bind_rows(lapply(simulation, `[[`, "per_state"))
# simulation_tidy <- bind_rows(lapply(simulation, `[[`, "tidy"))
# simulation_pooled <- bind_rows(lapply(simulation, `[[`, "pooled"))
# write.csv(recovery, file.path(out_dir, "experiment1_state_recoverability.csv"),
#           row.names = FALSE)
# write.csv(simulation_tidy,
#           file.path(out_dir, "experiment1_simulated_observed_predicted.csv"),
#           row.names = FALSE)
# write.csv(simulation_pooled,
#           file.path(out_dir, "experiment1_pooled_simulation_tests.csv"),
#           row.names = FALSE)
# 
# exp1 <- inner_join(trust, recovery, by = c("lineage", "state"))
# exp1_stats <- bind_rows(
#   association_table(exp1, "TRUST_patient_balanced_mean", "recovery_R2",
#                     "greater", "Pooled CD4+CD8: TRUST vs recovery R2"),
#   bind_rows(lapply(split(exp1, exp1$lineage), function(z) {
#     association_table(z, "TRUST_patient_balanced_mean", "recovery_R2",
#                       "greater",
#                       paste0(unique(z$lineage), ": TRUST vs recovery R2"))
#   }))
# )
# write.csv(exp1, file.path(out_dir, "experiment1_TRUST_recoverability.csv"),
#           row.names = FALSE)
# write.csv(exp1_stats,
#           file.path(out_dir, "experiment1_TRUST_recoverability_statistics.csv"),
#           row.names = FALSE)
# 

# # Experiment 4: patient-level tumor composition and within-cohort stability.
# response_cells <- mapped_labels %>%
#   filter(tissue == "Tumor", response %in% c("R", "NR"),
#          !is.na(patient_ID))
# 
# response_totals <- response_cells %>%
#   count(lineage, patient_ID, response, name = "n_total_cells")
# 
# response_props <- response_cells %>%
#   filter(!is.na(assigned_state)) %>%
#   count(lineage, patient_ID, response,
#         state = assigned_state, name = "n_cells") %>%
#   group_by(lineage, patient_ID, response) %>%
#   group_modify(function(z, key) {
#     complete(
#       z,
#       state = atlas_inventory$state[atlas_inventory$lineage == key$lineage],
#       fill = list(n_cells = 0)
#     )
#   }) %>%
#   ungroup() %>%
#   left_join(response_totals,
#             by = c("lineage", "patient_ID", "response")) %>%
#   mutate(proportion = n_cells / n_total_cells)
# 
# write.csv(response_props,
#           file.path(out_dir, "experiment4_patient_tumor_state_proportions.csv"),
#           row.names = FALSE)
# 
# hedges_g <- function(x_r, x_nr) {
#   x_r <- x_r[is.finite(x_r)]
#   x_nr <- x_nr[is.finite(x_nr)]
#   nr <- length(x_r); nn <- length(x_nr)
#   if (nr < 2 || nn < 2) return(NA_real_)
#   sp <- sqrt(((nr - 1) * var(x_r) + (nn - 1) * var(x_nr)) /
#                (nr + nn - 2))
#   if (!is.finite(sp) || sp == 0) return(NA_real_)
#   d <- (mean(x_r) - mean(x_nr)) / sp
#   j <- 1 - 3 / (4 * (nr + nn) - 9)
#   j * d
# }
# 
# effect_one <- function(z) {
#   hedges_g(z$proportion[z$response == "R"],
#            z$proportion[z$response == "NR"])
# }
# 
# set.seed(20260724)
# response_effects <- response_props %>%
#   group_by(lineage, state) %>%
#   group_modify(function(z, key) {
#     patients_r <- unique(z$patient_ID[z$response == "R"])
#     patients_nr <- unique(z$patient_ID[z$response == "NR"])
#     observed <- effect_one(z)
# 
#     loco <- sapply(unique(z$patient_ID), function(p) {
#       effect_one(z[z$patient_ID != p, , drop = FALSE])
#     })
#     loco <- loco[is.finite(loco)]
# 
#     boot <- replicate(1000, {
#       sr <- sample(patients_r, length(patients_r), replace = TRUE)
#       sn <- sample(patients_nr, length(patients_nr), replace = TRUE)
#       br <- bind_rows(lapply(sr, function(p) {
#         z[z$patient_ID == p & z$response == "R", , drop = FALSE]
#       }))
#       bn <- bind_rows(lapply(sn, function(p) {
#         z[z$patient_ID == p & z$response == "NR", , drop = FALSE]
#       }))
#       hedges_g(br$proportion, bn$proportion)
#     })
#     boot <- boot[is.finite(boot)]
# 
#     tibble(
#       n_responders = length(patients_r),
#       n_nonresponders = length(patients_nr),
#       hedges_g = observed,
#       loco_effect_sd = if (length(loco) > 1) sd(loco) else NA_real_,
#       bootstrap_effect_sd = if (length(boot) > 1) sd(boot) else NA_real_,
#       bootstrap_sign_consistency = if (
#         length(boot) && is.finite(observed) && observed != 0
#       ) mean(sign(boot) == sign(observed)) else NA_real_,
#       bootstrap_ci_low = if (length(boot)) quantile(boot, 0.025) else NA_real_,
#       bootstrap_ci_high = if (length(boot)) quantile(boot, 0.975) else NA_real_
#     )
#   }) %>%
#   ungroup() %>%
#   left_join(trust, by = c("lineage", "state"))
# 
# write.csv(response_effects,
#           file.path(out_dir, "experiment4_response_effect_stability.csv"),
#           row.names = FALSE)
# 
# exp4_stats <- bind_rows(
#   association_table(
#     response_effects, "TRUST_patient_balanced_mean", "loco_effect_sd",
#     "less", "Pooled CD4+CD8: TRUST vs LOPO effect SD"
#   ),
#   association_table(
#     response_effects, "TRUST_patient_balanced_mean",
#     "bootstrap_sign_consistency", "greater",
#     "Pooled CD4+CD8: TRUST vs bootstrap sign consistency"
#   )
# )
# write.csv(exp4_stats,
#           file.path(out_dir, "experiment4_TRUST_stability_statistics.csv"),
#           row.names = FALSE)

# # Figures.
# lineage_cols <- c(CD4 = "#7B61A8", CD8 = "#008C95")
# 
# p1 <- ggplot(exp1, aes(TRUST_patient_balanced_mean, recovery_R2,
#                        color = lineage, label = state)) +
#   geom_smooth(method = "lm", se = TRUE, color = "grey25", fill = "grey80") +
#   geom_point(size = 3) +
#   geom_text(size = 2.7, check_overlap = TRUE, nudge_y = 0.00035) +
#   scale_x_continuous(expand = expansion(mult = c(0.20, 0.22))) +
#   scale_color_manual(values = lineage_cols) +
#   labs(
#     title = "Experiment 1 | Locked atlas-state recoverability",
#     subtitle = "GSE206325 mapped to the manuscript CD4/CD8 atlases",
#     x = "TRUST (patient-balanced mean neighbor fraction)",
#     y = expression(paste("State recoverability (Pearson ", R^2, ")")),
#     color = "Lineage"
#   ) +
#   theme_bw(base_size = 11) +
#   theme(legend.position = "top")
# ggsave(file.path(out_dir, "Experiment1_TRUST_recoverability.png"),
#        p1, width = 8.5, height = 6, dpi = 400)
# ggsave(file.path(out_dir, "Experiment1_TRUST_recoverability.pdf"),
#        p1, width = 8.5, height = 6)

# p4a <- ggplot(response_effects,
#               aes(TRUST_patient_balanced_mean, loco_effect_sd,
#                   color = lineage, label = state)) +
#   geom_smooth(method = "lm", se = TRUE, color = "grey25", fill = "grey85") +
#   geom_point(size = 2.8) +
#   geom_text(size = 2.4, check_overlap = TRUE, nudge_y = 0.01) +
#   scale_x_continuous(expand = expansion(mult = c(0.20, 0.22))) +
#   scale_color_manual(values = lineage_cols) +
#   labs(
#     title = "A. Leave-one-patient-out instability",
#     x = "TRUST (patient-balanced mean neighbor fraction)",
#     y = "SD of leave-one-patient-out Hedges' g",
#     color = "Lineage"
#   ) +
#   theme_bw(base_size = 10) + theme(legend.position = "top")
# 
# p4b <- ggplot(response_effects,
#               aes(TRUST_patient_balanced_mean,
#                   bootstrap_sign_consistency,
#                   color = lineage, label = state)) +
#   geom_smooth(method = "lm", se = TRUE, color = "grey25", fill = "grey85") +
#   geom_point(size = 2.8) +
#   geom_text(size = 2.4, check_overlap = TRUE, nudge_y = 0.01) +
#   scale_x_continuous(expand = expansion(mult = c(0.20, 0.22))) +
#   scale_color_manual(values = lineage_cols) +
#   labs(
#     title = "B. Bootstrap effect-direction stability",
#     x = "TRUST (patient-balanced mean neighbor fraction)",
#     y = "Fraction of bootstrap effects with observed sign",
#     color = "Lineage"
#   ) +
#   theme_bw(base_size = 10) + theme(legend.position = "top")
# 
# p4 <- (p4a | p4b) +
#   plot_annotation(
#     title = "Experiment 4 | GSE206325 within-cohort response stability",
#     subtitle = paste(
#       "Tumor cells aggregated by patient; baseline/post-treatment cannot be",
#       "separated from deposited sample annotations"
#     )
#   )
# ggsave(file.path(out_dir, "Experiment4_TRUST_response_stability.png"),
#        p4, width = 13, height = 6.5, dpi = 400)
# ggsave(file.path(out_dir, "Experiment4_TRUST_response_stability.pdf"),
#        p4, width = 13, height = 6.5)

