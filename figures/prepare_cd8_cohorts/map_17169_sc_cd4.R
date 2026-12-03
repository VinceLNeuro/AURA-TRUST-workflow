#!/usr/bin/env Rscript

# Recover CD4 T cells from the full 17169 integrated object, map them to the
# AURA CD4 atlas, and export baseline patient-level state proportions for the
# response-effect analysis in Fig. 4.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(FNN)
  library(dplyr)
  library(tidyr)
})

options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 30 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
set.seed(20260720)

root <- normalizePath(".", winslash = "/")
source_full <- file.path(root, "data", "integrated_obj.rds")
source_cd8 <- file.path(root, "data", "17169.rds")
reference_file <- file.path(root, "..", "SanikaPaper", "data",
                            "BCC DATASET", "DATA", "CD4.rds")
out_dir <- file.path(root, "output", "priority_extensions",
                     "17169_sc_cd4_mapping")
data_dir <- file.path(root, "data", "public_ici", "harmonized")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

query_file <- file.path(out_dir, "17169_sc_high_confidence_CD4_query.rds")
reference_cache <- file.path(out_dir, "CD4_atlas_balanced_mapping_reference.rds")
mapped_file <- file.path(out_dir, "17169_sc_CD4_mapped.rds")
patient_file <- file.path(data_dir,
                          "17169-sc_CD4_state_proportions_response.csv")

cd4_states <- c(
  "CD4_c0_Tcm", "CD4_c1_Treg", "CD4_c10_Tn_LEF1_ANKRD55",
  "CD4_c11_Tisg", "CD4_c2_Tn", "CD4_c3_Tfh", "CD4_c4_Tstr",
  "CD4_c5_Tctl", "CD4_c6_Tn_FHIT", "CD4_c7_Tn_TCEA3",
  "CD4_c8_Th17", "CD4_c9_Tn_TCF7_SLC40A1"
)

# Cluster selection was defined from layer-aware RNA means in the full object.
# Required properties were strong CD3D/CD3E, a CD4/IL7R/CCR7 profile exceeding
# the CD8A/CD8B/NKG7/GNLY profile, and absence of B-cell/myeloid markers.
high_conf_cd4_clusters <- c("0", "2", "10", "11", "13", "14", "20")

if (!file.exists(reference_cache)) {
  message("Preparing balanced CD4 atlas mapping reference...")
  ref <- readRDS(reference_file)
  ref_md <- ref[[]]
  chosen <- unlist(lapply(split(rownames(ref_md), ref_md[["cell.type"]]),
                          function(z) sample(z, min(length(z), 2500))))
  ref <- subset(ref, cells = chosen)
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = 3000, verbose = FALSE)
  ref <- ScaleData(ref, features = VariableFeatures(ref), verbose = FALSE)
  ref <- RunPCA(ref, features = VariableFeatures(ref), npcs = 30,
                verbose = FALSE)
  ref <- RunUMAP(ref, reduction = "pca", dims = 1:20,
                 return.model = TRUE, verbose = FALSE)
  saveRDS(ref, reference_cache, compress = FALSE)
  ref_inventory <- as.data.frame(table(ref[["cell.type"]][, 1]))
  names(ref_inventory) <- c("state", "n_reference_cells")
  write.csv(ref_inventory,
            file.path(out_dir, "balanced_CD4_reference_inventory.csv"),
            row.names = FALSE)
  rm(ref); invisible(gc())
}

if (!file.exists(query_file)) {
  mapping_ref <- readRDS(reference_cache)
  mapping_genes <- unique(c(
    VariableFeatures(mapping_ref),
    "CD3D", "CD3E", "TRAC", "CD4", "IL7R", "CCR7", "FOXP3",
    "IL2RA", "CTLA4", "CD8A", "CD8B", "NKG7", "GNLY"
  ))
  rm(mapping_ref); invisible(gc())

  message("Reading confirmed 17169 CD8 subset to recover its exact cell names...")
  cd8 <- readRDS(source_cd8)
  cd8_cells <- colnames(cd8)
  rm(cd8); invisible(gc())

  message("Reading full integrated 17169 object...")
  full <- readRDS(source_full)
  md <- full[[]]
  overlap <- intersect(colnames(full), cd8_cells)
  overlap_fraction <- length(overlap) / length(cd8_cells)
  if (overlap_fraction < 0.95) {
    stop("Fewer than 95% of confirmed CD8 cells match the integrated object")
  }

  cluster <- as.character(md[["seurat_clusters"]])
  keep <- rownames(md)[cluster %in% high_conf_cd4_clusters &
                        !rownames(md) %in% cd8_cells]
  if (length(keep) < 1000) stop("Too few high-confidence CD4 cells recovered")

  message("Extracting RNA counts for ", length(keep), " CD4 cells...")
  rna <- full[["RNA"]]
  count_layers <- grep("^counts([.]|$)", Layers(rna), value = TRUE)
  mats <- lapply(count_layers, function(ly) {
    m <- LayerData(rna, layer = ly)
    use <- intersect(colnames(m), keep)
    if (!length(use)) return(NULL)
    present <- intersect(mapping_genes, rownames(m))
    out <- Matrix(0, nrow = length(mapping_genes), ncol = length(use),
                  sparse = TRUE,
                  dimnames = list(mapping_genes, use))
    out[present, ] <- m[present, use, drop = FALSE]
    out
  })
  mats <- Filter(Negate(is.null), mats)
  counts <- do.call(cbind, mats)
  counts <- counts[, keep[keep %in% colnames(counts)], drop = FALSE]
  qmeta <- md[colnames(counts), , drop = FALSE]
  query <- CreateSeuratObject(counts = counts, meta.data = qmeta,
                              project = "17169_sc_CD4")
  query[["source_cluster"]] <- as.character(qmeta[["seurat_clusters"]])
  saveRDS(query, query_file, compress = FALSE)

  qc <- data.frame(
    metric = c("full_cells", "confirmed_cd8_cells", "cd8_cell_name_overlap",
               "cd8_overlap_fraction", "high_confidence_cd4_cells",
               "high_confidence_cd4_clusters", "patients", "pre_cells",
               "post_cells"),
    value = c(ncol(full), length(cd8_cells), length(overlap), overlap_fraction,
              ncol(query), paste(high_conf_cd4_clusters, collapse = ";"),
              length(unique(qmeta[["sample_ID"]])),
              sum(qmeta[["Time"]] == "pre"),
              sum(qmeta[["Time"]] == "post"))
  )
  write.csv(qc, file.path(out_dir, "17169_sc_CD4_recovery_QC.csv"),
            row.names = FALSE)
  rm(full, rna, mats, counts, query); invisible(gc())
}

if (!file.exists(mapped_file)) {
  message("Mapping 17169 CD4 cells to the balanced CD4 atlas...")
  ref <- readRDS(reference_cache)
  query <- readRDS(query_file)
  query <- NormalizeData(query, verbose = FALSE)
  query <- FindVariableFeatures(query, nfeatures = 3000, verbose = FALSE)
  features <- intersect(VariableFeatures(ref), rownames(query))
  if (length(features) < 1000) stop("Insufficient mapping-feature overlap")
  query <- ScaleData(query, features = features, verbose = FALSE)
  query <- RunPCA(query, features = features, npcs = 30, verbose = FALSE)

  anchors <- FindTransferAnchors(
    reference = ref, query = query, dims = 1:20,
    features = features, reference.reduction = "pca",
    verbose = FALSE
  )
  mapped <- MapQuery(
    anchorset = anchors, query = query, reference = ref,
    refdata = list(predicted.celltype = "cell.type"),
    reference.reduction = "pca", reduction.model = "umap",
    verbose = FALSE
  )

  ref_pca <- Embeddings(ref, "pca")[, 1:20, drop = FALSE]
  query_pca <- Embeddings(mapped, "ref.pca")[, 1:20, drop = FALSE]
  nn <- get.knnx(ref_pca, query_pca, k = 10)[["nn.index"]]
  ref_labels <- as.character(ref[["cell.type"]][, 1])
  majority <- apply(nn, 1, function(idx) {
    tab <- sort(table(ref_labels[idx]), decreasing = TRUE)
    if (!length(tab) || max(tab) < 5) return(NA_character_)
    names(tab)[1]
  })
  same_neighbors <- vapply(seq_len(nrow(nn)), function(i) {
    if (is.na(majority[i])) return(NA_integer_)
    sum(ref_labels[nn[i, ]] == majority[i])
  }, integer(1))
  mapped[["majority_vote_pca"]] <- majority
  mapped[["same_state_neighbors_k10"]] <- same_neighbors
  saveRDS(mapped, mapped_file, compress = FALSE)
  rm(ref, query, anchors); invisible(gc())
} else {
  mapped <- readRDS(mapped_file)
}

message("Exporting baseline patient-level CD4 state proportions...")
md <- mapped[[]] %>%
  mutate(
    patient = as.character(sample_ID),
    response_binary = ifelse(Response == "R", 1,
                             ifelse(Response == "NR", 0, NA_real_)),
    state = as.character(majority_vote_pca)
  )

baseline <- md %>% filter(Time == "pre", !is.na(response_binary))
patient_qc <- baseline %>%
  group_by(patient, response_binary) %>%
  summarise(n_cd4_cells = n(), n_assigned = sum(!is.na(state)),
            assigned_fraction = n_assigned / n_cd4_cells,
            median_same_state_neighbors = median(same_state_neighbors_k10,
                                                  na.rm = TRUE),
            .groups = "drop") %>%
  mutate(eligible_for_effect_analysis = n_cd4_cells >= 50 & n_assigned >= 20)

eligible_patients <- patient_qc %>%
  filter(eligible_for_effect_analysis) %>%
  select(patient, response_binary)

counts <- baseline %>%
  semi_join(eligible_patients, by = c("patient", "response_binary")) %>%
  filter(!is.na(state), state %in% cd4_states) %>%
  count(patient, response_binary, state, name = "n") %>%
  group_by(patient, response_binary) %>%
  complete(state = cd4_states, fill = list(n = 0)) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

wide <- counts %>%
  select(patient, response_binary, state, proportion) %>%
  pivot_wider(names_from = state, values_from = proportion,
              values_fill = 0) %>%
  left_join(patient_qc, by = c("patient", "response_binary")) %>%
  mutate(sample_id = paste("17169-sc", patient, sep = "::"),
         cohort = "17169-sc", modality = "single_cell") %>%
  select(sample_id, cohort, modality, response_binary,
         all_of(cd4_states), n_cd4_cells, n_assigned, assigned_fraction,
         median_same_state_neighbors)

write.csv(wide, patient_file, row.names = FALSE)
write.csv(patient_qc, file.path(out_dir, "baseline_patient_mapping_QC.csv"),
          row.names = FALSE)

state_qc <- baseline %>%
  semi_join(eligible_patients, by = c("patient", "response_binary")) %>%
  filter(!is.na(state)) %>%
  group_by(state) %>%
  summarise(n_cells = n(), n_patients = n_distinct(patient),
            median_same_state_neighbors = median(same_state_neighbors_k10,
                                                  na.rm = TRUE),
            .groups = "drop")
write.csv(state_qc, file.path(out_dir, "state_mapping_QC.csv"),
          row.names = FALSE)

message("Completed 17169-sc CD4 mapping: ", patient_file)
