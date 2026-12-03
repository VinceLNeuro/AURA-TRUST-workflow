# ==============================================================================
# Prepare Yost BCC T cells data -> CD8 atlas mapping (label transfer) 
#   -> majority vote -> alluvial plot
#   -> proportion analysis
# ==============================================================================
rm(list=ls())
suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(dplyr)
  library(readxl)
  library(ggplot2)
  library(Matrix)
  library(FNN)
  library(scales)
  library(ggalluvial)
  library(gridExtra)
  library(cowplot)
})
# --- Custom helper: Add missing genes with zero expression for Seurat v5 ---
AddMissingGenes <- function(seurat_obj, gene_list, assay = "RNA") {
  current_genes <- rownames(seurat_obj)
  missing_genes <- setdiff(gene_list, current_genes)
  
  if (length(missing_genes) > 0) {
    zero_mat <- Matrix::Matrix(
      0,
      nrow = length(missing_genes),
      ncol = ncol(seurat_obj),
      dimnames = list(missing_genes, colnames(seurat_obj)),
      sparse = TRUE
    )
    
    counts <- GetAssayData(seurat_obj, assay = assay, layer = "counts")
    counts <- rbind(counts, zero_mat)
    seurat_obj <- SetAssayData(seurat_obj, assay = assay, layer = "counts", new.data = counts)
    
    data <- GetAssayData(seurat_obj, assay = assay, layer = "data")
    data <- rbind(data, zero_mat)
    seurat_obj <- SetAssayData(seurat_obj, assay = assay, layer = "data", new.data = data)
  }
  
  return(seurat_obj)
}

########## 0) Define Paths ##########

data_dir      <- file.path("figures", "data", "bcc")
out_dir       <- file.path("figures", "figure_01", "output")

counts_file   <- file.path(data_dir, "GSE123813_bcc_scRNA_counts.txt.gz")
meta_file     <- file.path(data_dir, "GSE123813_bcc_tcell_metadata.txt.gz")
clin_xlsx     <- file.path(data_dir, "41591_2019_522_MOESM2_ESM.xlsx")

ref_rds       <- file.path("figures", "data", "reference", "CD8.rds")

out_rds       <- file.path(out_dir, "Yost_BCC_Tcells_Final.rds")
out_prefix    <- file.path(out_dir, "Yost_to_CD8Atlas")

# Metadata column in the atlas that you want to transfer
ref_label_col <- "cell.type"

# Yost clusters that define CD8 states in the paper metadata
cd8_clusters <- c("CD8_act","CD8_eff","CD8_ex","CD8_ex_act","CD8_mem")


########## 1) LOAD BCC COUNTS ##########

message("Loading Counts...")
stopifnot(file.exists(counts_file))

counts_dt <- fread(counts_file)
## first column is gene names
gene_col <- counts_dt[[1]]
## drop the first col
counts_mat <- as.matrix(counts_dt[, -1, with = FALSE])
rownames(counts_mat) <- gene_col

rm(counts_dt); gc()

# OPTIONAL but recommended:
# Seurat replaces "_" with "-" in feature names. Do it explicitly here
# so intersections across objects behave predictably.
rownames(counts_mat) <- gsub("_", "-", rownames(counts_mat))

# Convert to sparse for memory
counts_mat <- Matrix(counts_mat, sparse = TRUE)

########## 2) LOAD T-CELL METADATA + CLINICAL RESPONSE ##########

message("Loading metadata + clinical data...")
stopifnot(file.exists(meta_file))
stopifnot(file.exists(clin_xlsx))

meta_tcell <- fread(meta_file)

supp <- read_excel(clin_xlsx, skip = 2)
# Extract patient-response data
clin <- supp %>%
  filter(!is.na(Patient)) %>%
  transmute(
    patient = Patient,
    response_binary = case_when(
      Response %in% c("Yes", "Yes (CR)") ~ "Responder",
      Response == "No" ~ "NonResponder",
      TRUE ~ NA_character_
    )
  )

# Join
meta_tcell_final <- meta_tcell %>%
  left_join(clin, by = "patient") %>%
  as.data.frame()

stopifnot("cell.id" %in% colnames(meta_tcell_final))
rownames(meta_tcell_final) <- meta_tcell_final$cell.id

########## 3) ALIGN CELLS + CREATE SEURAT OBJECT ##########

message("Creating Seurat object...")
common_cells <- intersect(colnames(counts_mat), rownames(meta_tcell_final))
message("Common cells: ", length(common_cells))

if (length(common_cells) == 0) {
  stop("No common cells between counts and metadata. Check cell IDs.")
}

counts_tcell_only <- counts_mat[, common_cells]
meta_tcell_final  <- meta_tcell_final[common_cells, , drop = FALSE]

obj <- CreateSeuratObject(
  counts    = counts_tcell_only,
  meta.data = meta_tcell_final,
  project   = "Yost_BCC_Tcells"
)

message("Object summary:")
print(obj)
print(table(obj$response_binary, useNA="ifany"))
print(table(obj$cluster, useNA="ifany"))

########## 4) ADD UMAP slot (from metadata columns UMAP1/UMAP2) ##########

if (all(c("UMAP1","UMAP2") %in% colnames(obj@meta.data))) {
  author_umap <- as.matrix(obj@meta.data[, c("UMAP1","UMAP2")])
  colnames(author_umap) <- c("UMAP_1","UMAP_2")
  
  obj[["umap"]] <- CreateDimReducObject(
    embeddings = author_umap,
    key = "UMAP_",
    assay = DefaultAssay(obj)
  )
  
  p1 <- DimPlot(obj, reduction="umap", group.by="cluster", label=TRUE) +
    ggtitle("Yost BCC: Original Author UMAP")
  print(p1)
} else {
  message("UMAP1/UMAP2 not found in metadata; skipping author UMAP import.")
}

saveRDS(obj, out_rds)
message("Saved: ", out_rds)


########## 5) LOAD CD8 REFERENCE ATLAS ##########

message("Loading CD8 atlas...")
stopifnot(file.exists(ref_rds))
CD8_ref <- readRDS(ref_rds)

if (!(ref_label_col %in% colnames(CD8_ref@meta.data))) {
  stop("ref_label_col '", ref_label_col, "' not found in CD8_ref@meta.data. Available: ",
       paste(colnames(CD8_ref@meta.data), collapse=", "))
}

# Keep feature name convention consistent
rownames(CD8_ref) <- gsub("_", "-", rownames(CD8_ref))

########## 6) SUBSET YOST TO CD8 CLUSTERS ##########

message("Subsetting Yost to CD8 clusters...")
yost_cd8 <- subset(obj, subset = cluster %in% cd8_clusters)
print(yost_cd8)

########## 7) Preprocess reference atlas (for PCA + UMAP model) ########## 
CD8_ref <- CD8_ref %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()

## IMPORTANT: return.model=TRUE so query can be projected into reference UMAP
CD8_ref <- RunUMAP(CD8_ref, reduction = "pca", dims = 1:20, return.model = TRUE)
stopifnot("cell.type" %in% colnames(CD8_ref@meta.data))

DimPlot(CD8_ref, reduction="umap", group.by="CancerType", pt.size=1)


########## 8) Preprocess Yost CD8 query ##########
yost_cd8 <- yost_cd8 %>%
  NormalizeData() %>%
  FindVariableFeatures() %>%
  ScaleData() %>%
  RunPCA()

########## 9) Add missing atlas genes to Yost (so features = all_genes works) ########## 
all_genes <- rownames(CD8_ref)
yost_cd8  <- AddMissingGenes(yost_cd8, all_genes)


########## 10) Find anchors using ALL atlas genes + MapQuery ##########
message("Finding transfer anchors...")

anchors_yost <- FindTransferAnchors(
  reference = CD8_ref,
  query = yost_cd8,
  dims = 1:20,
  features = all_genes,
  reference.reduction = "pca"
)

yost_mapped <- MapQuery(
  anchorset = anchors_yost,
  query = yost_cd8,
  reference = CD8_ref,
  refdata = list(predicted.celltype = "cell.type"),  # name can be anything
  reference.reduction = "pca",
  reduction.model = "umap"
)

# MapQuery will create:
# yost_mapped$predicted.celltype
# yost_mapped$predicted.celltype.score
# plus ref.pca + ref.umap reductions


########## 11) Plot transfer ##########

message("Plotting projections...")

# Predicted labels in meta.data:
# predicted.Ref_cluster and predicted.Ref_cluster.score
grep("predicted|score", colnames(yost_mapped@meta.data), value = TRUE) |> print()

p2 <- DimPlot(
  yost_mapped,
  reduction = "ref.umap",
  group.by = "predicted.predicted.celltype",
  label = TRUE
) + ggtitle("Yost CD8 projected onto CD8 atlas (predicted states)")
print(p2)

# Plot prediction confidence
yost_mapped$pred_score <- yost_mapped$predicted.predicted.celltype.score

p3 <- FeaturePlot(
  yost_mapped,
  reduction = "ref.umap",
  features = "pred_score"
) + ggtitle("Prediction confidence (predicted.predicted.celltype.score)")
print(p3)

# High-confidence subset
yost_hi <- subset(yost_mapped, subset = predicted.predicted.celltype.score >= 0.5)

p4 <- DimPlot(
  yost_hi,
  reduction = "ref.umap",
  group.by = "predicted.predicted.celltype",
  label = TRUE
) + ggtitle("High-confidence projected cells (score ≥ 0.5)")
print(p4)


########## 12) Fig1G: OVERLAY REFERENCE + YOST ON SAME UMAP ##########

message("Creating overlay plot (reference + Yost)...")

ref_umap <- Embeddings(CD8_ref, "umap")
yost_umap <- Embeddings(yost_mapped, "ref.umap")  # projection coordinates

combined <- merge(
  x = CD8_ref,
  y = yost_cd8,
  add.cell.ids = c("Reference", "Yost"),
  merge.data = FALSE
)

# Prefix embedding rownames to match merged cell names
ref_umap_pref <- ref_umap
rownames(ref_umap_pref) <- paste0("Reference_", rownames(ref_umap_pref))

yost_umap_pref <- yost_umap
rownames(yost_umap_pref) <- paste0("Yost_", rownames(yost_umap_pref))

all_umap <- rbind(ref_umap_pref, yost_umap_pref)
all_umap <- all_umap[Cells(combined), , drop = FALSE]

combined[["umap"]] <- CreateDimReducObject(
  embeddings = as.matrix(all_umap),
  key = "UMAP_",
  assay = DefaultAssay(combined)
)

combined$dataset <- ifelse(startsWith(Cells(combined), "Reference_"), "Reference", "Yost")

p5 <- DimPlot(combined, reduction="umap", group.by="dataset", pt.size=1) +
  ggtitle("Yost CD8 overlaid on CD8 atlas UMAP") +
  ggplot2::scale_colour_manual(
    breaks = c("Reference", "Yost"), labels = c("CD8_Atlas", "CD8 in Yost"),
    values = c(Reference = "#F8766D", Yost = "#00BFC4")
  ) +
  ggplot2::labs(x = "UMAP_1", y = "UMAP_2", colour = NULL, title = NULL) +
  ggplot2::theme_classic() +
  ggplot2::theme(axis.text = ggplot2::element_blank(),
                 legend.position = "inside", legend.position.inside = c(.78, .92)) +
  ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 3))) + 
  coord_fixed()
print(p5)

ggsave(file.path(out_dir, "fig1G_Yost_CD8_ATLAS_PROJECTION.pdf"), 
      plot = p5, width=9, height=9)

# Save mapped object
saveRDS(yost_mapped, paste0(out_prefix, "_mapped.rds"))
message("Saved mapped object: ", paste0(out_prefix, "_mapped.rds"))



########## PART 2 ########## 

########## 13) **Majority vote label (PC space) ##########

ref_pca   <- Embeddings(CD8_ref, reduction = "pca")[, 1:20, drop = FALSE]
query_pca <- Embeddings(yost_mapped, reduction = "ref.pca")[, 1:20, drop = FALSE]

neighbors  <- get.knnx(data = ref_pca, query = query_pca, k = 10)$nn.index
ref_labels <- CD8_ref$cell.type

majority_vote <- apply(neighbors, 1, function(idx) {
  votes <- ref_labels[idx]
  tab <- sort(table(votes), decreasing = TRUE)
  if (length(tab) == 0 || max(tab) < 5) return(NA_character_)
  names(tab)[1]
})

yost_mapped$majority_vote_pca <- majority_vote

########## 14) Build label map + legend table (Predicted state -> number) ########## 

predicted_labels <- unique(na.omit(yost_mapped$majority_vote_pca))
label_map <- setNames(seq_along(predicted_labels), predicted_labels)

predicted_label_legend <- data.frame(
  Predicted_Cluster_Num  = seq_along(predicted_labels),
  Predicted_Cluster_Name = predicted_labels
)

legend_table <- tableGrob(
  predicted_label_legend,
  rows = NULL,
  theme = ttheme_minimal(
    core = list(fg_params = list(fontsize = 8)),
    colhead = list(fg_params = list(fontsize = 9, fontface = "bold"))
  )
)

########## "Proportion of original Yost clusters within each mapped atlas cluster" ########## 
data_yost <- yost_mapped@meta.data %>%
  mutate(
    majority_vote_pca = ifelse(is.na(majority_vote_pca), "NA", as.character(majority_vote_pca)),
    Yost_Cluster = as.character(cluster)   # original Yost cluster column
  ) %>%
  group_by(majority_vote_pca, Yost_Cluster) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(majority_vote_pca) %>%
  mutate(
    prop = n / sum(n),
    label_text = ifelse(prop > 0.05, paste0(round(prop * 100, 0), "%"), "")
  )

p_figC_yost <- ggplot(data_yost, aes(x = majority_vote_pca, y = prop, fill = Yost_Cluster)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  geom_text(aes(label = label_text),
            position = position_stack(vjust = 0.5),
            size = 3, color = "white", fontface = "bold") +
  labs(
    title = "Proportion of original Yost phenotypes within each mapped atlas state",
    x = "Predicted atlas state (majority vote)",
    y = "Proportion of cells",
    fill = "Original Yost cluster"
  ) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    panel.grid.major.x = element_blank(),
    legend.position = "right"
  )

print(p_figC_yost)

########## 15) Fig1H Alluvial ########## 
# Yost cluster -> Predicted atlas cluster #

yost_mapped$predicted_label_num <- as.character(label_map[as.character(yost_mapped$majority_vote_pca)])

saveRDS(yost_mapped, file = file.path(out_dir, "Yost_CD8_Mapped_Final.rds"))

# Prepare plotting data
summary_df_yost <- yost_mapped@meta.data %>%
  mutate(
    Yost_Cluster = as.character(cluster),
    Predicted_Label_Num = ifelse(is.na(predicted_label_num), "NA", predicted_label_num)
  ) %>%
  count(Yost_Cluster, Predicted_Label_Num, name = "Freq")

p_alluvial_yost <- 
  ggplot(summary_df_yost,
         aes(axis1 = Yost_Cluster, axis2 = Predicted_Label_Num, y = Freq)) +
  geom_alluvium(aes(fill = Yost_Cluster), width = 1/12, alpha = 0.8) +
  
  # Reset fill scale so geom_stratum can use its own colors
  ggnewscale::new_scale_fill() +
  
  # after_stat(x) maps axis1 (1) to Yost and axis2 (2) to AURA
  geom_stratum(aes(fill = factor(after_stat(x))), width = 1/12, color = "black") +
  scale_fill_manual(
    name = "Dataset",
    values = c("1" = "#00BFC4", "2" = "#F8766D"),
    labels = c("1" = "Yost", "2" = "AURA")
  ) +
  
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 3) +
  scale_x_discrete(
    limits = c("Yost Cluster", "AURA Cluster"),
    expand = c(0.1, 0.1)
  ) +
  labs(
    title = "Alluvial Plot: Yost clusters -> Predicted atlas clusters",
    x = NULL, y = "Number of Cells", fill = "Yost Cluster"
  ) +
  theme_minimal(base_size = 14)

final_plot_yost <- plot_grid(p_alluvial_yost, legend_table, rel_widths = c(2.5, 1), nrow = 1)
print(final_plot_yost)
ggsave(filename = file.path(out_dir,"fig1H_alluvial_Plot.pdf"),
       plot = final_plot_yost, 
       width = 9, height = 12)

# Table of counts
alluvial_counts <- yost_mapped@meta.data %>%
  dplyr::mutate(
    Yost_Cluster = as.character(cluster),
    Predicted_Label_Num = ifelse(is.na(predicted_label_num), "NA", as.character(predicted_label_num))
  ) %>%
  dplyr::count(Yost_Cluster, Predicted_Label_Num, name = "Freq") %>%
  dplyr::arrange(Yost_Cluster, dplyr::desc(Freq))
print(alluvial_counts)

# optional matrix-style view
print(xtabs(Freq ~ Yost_Cluster + Predicted_Label_Num, data = alluvial_counts))


# Legend for label numbers
legend_df <- data.frame(
  Predicted_Label_Num  = seq_along(pred_levels),
  Predicted_Label_Name = pred_levels
)
#write.csv(legend_df, file.path(resdir, "predicted_label_num_legend.csv"), row.names = FALSE)



########## PART 3 ########## 

########## 16) PROPORTION: PATIENT-LEVEL DATASET FOR YOST CD8 (two annots) ########## 

# Build cell-level meta
#   Use response_binary already in yost_mapped
#   If you prefer clin_bcc join, swap Response_Status line accordingly.

meta_yost <- yost_mapped@meta.data %>%
  mutate(
    SampleID        = as.character(patient),
    Yost_Cluster    = as.character(cluster),
    Atlas_Cluster   = as.character(majority_vote_pca),   # keep "NA" as a label if present
    Response_Status = as.character(response_binary)
  ) %>%
  filter(!is.na(SampleID)) %>%
  filter(Response_Status %in% c("Responder", "NonResponder")) %>%
  mutate(Response_Bin = ifelse(Response_Status == "Responder", 1, 0))

# Response status table (one row per patient)
patient_response <- meta_yost %>%
  dplyr::select(SampleID, Response_Status, Response_Bin) %>%
  dplyr::distinct()


# Yost cluster proportions (original phenotypes)
props_yost <- meta_yost %>%
  dplyr::filter(!is.na(Yost_Cluster)) %>%
  dplyr::count(SampleID, Yost_Cluster, name = "cells") %>%
  dplyr::group_by(SampleID) %>%
  dplyr::mutate(prop = cells / sum(cells)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-cells) %>%
  tidyr::pivot_wider(
    names_from = Yost_Cluster,
    values_from = prop,
    values_fill = 0,
    names_prefix = "YostProp_"
  )

# Atlas cluster proportions (our mapped states)
props_atlas <- meta_yost %>%
  dplyr::filter(!is.na(Atlas_Cluster)) %>%
  dplyr::count(SampleID, Atlas_Cluster, name = "cells") %>%
  dplyr::group_by(SampleID) %>%
  dplyr::mutate(prop = cells / sum(cells)) %>%
  dplyr::ungroup() %>%
  dplyr::select(-cells) %>%
  tidyr::pivot_wider(
    names_from = Atlas_Cluster,
    values_from = prop,
    values_fill = 0,
    names_prefix = "AtlasProp_"
  )

# ============================================================
# FINAL DATASET (patients in rows)
# ============================================================

yost_patient_dataset <- patient_response %>%
  dplyr::left_join(props_yost,  by = "SampleID") %>%
  dplyr::left_join(props_atlas, by = "SampleID") %>%
  dplyr::arrange(SampleID)

# View dataset
print(yost_patient_dataset)

# Dimensions
cat("Patients:", nrow(yost_patient_dataset), "\n")
cat("Features:", ncol(yost_patient_dataset)-3, "\n")

write.csv(
  yost_patient_dataset,
  file = file.path(out_dir,"Yost_patient_proportion_dataset.csv"),
  row.names = FALSE
)


