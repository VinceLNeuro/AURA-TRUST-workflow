#!/usr/bin/env Rscript

# Harmonize every available single-cell cohort used in Fig. 4 through one
# locked atlas-mapping pipeline: balanced reference, fixed mapping genes,
# Seurat anchor transfer, k=10 PCA-neighbor voting, >=5 agreeing neighbors,
# pretreatment-only patient aggregation, and common sample-level QC.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(FNN)
  library(dplyr)
  library(tidyr)
  library(readxl)
})

options(stringsAsFactors = FALSE,
        future.globals.maxSize = 30 * 1024^3)
if (requireNamespace("future", quietly = TRUE)) future::plan("sequential")
set.seed(20260720)


# ########## Prepare Liu and Yost unprocessed ##########
# 
# # Save four raw-count Seurat objects for harmonized atlas mapping.
# figures_dir <- "figures"
# data_dir <- file.path(figures_dir, "data")
# nsclc_dir <- file.path(data_dir, "nsclc")
# bcc_dir <- file.path(data_dir, "bcc")
# 
# unprocessed_dir <- file.path(
#   figures_dir, "prepare_cd8_cohorts",
#   "harmonized_single_cell_mapping", "unprocessed_ref"
# )
# dir.create(unprocessed_dir, recursive = TRUE, showWarnings = FALSE)
# 
# # Prepare Liu CD4 and CD8 --------------------------------------------------
# 
# liu_counts <- readRDS(file.path(nsclc_dir, "GSE179994_all.Tcell.rawCounts.rds"))
# liu_metadata <- readr::read_tsv(
#   file.path(nsclc_dir, "GSE179994_Tcell.metadata.tsv"),
#   show_col_types = FALSE
# )
# stopifnot(all(c("cellid", "celltype", "patient", "sample") %in% names(liu_metadata)))
# 
# for (lineage in c("CD4", "CD8")) {
#   lineage_metadata <- as.data.frame(filter(liu_metadata, celltype == lineage))
#   cell_ids <- as.character(lineage_metadata$cellid)
#   stopifnot(length(cell_ids) > 0, !anyNA(cell_ids), !anyDuplicated(cell_ids))
#   stopifnot(all(cell_ids %in% colnames(liu_counts)))
#   
#   # Seurat matches metadata to matrix columns by cell ID.
#   rownames(lineage_metadata) <- cell_ids
#   liu_query <- CreateSeuratObject(
#     counts = liu_counts[, cell_ids, drop = FALSE],
#     meta.data = lineage_metadata,
#     assay = "RNA"
#   )
#   saveRDS(liu_query, file.path(unprocessed_dir, paste0("Liu_", lineage, "_unprocessed.rds")))
# }
# rm(liu_counts, liu_query)
# invisible(gc())
# 
# 
# # Prepare Yost CD4 and CD8 ------------------------------------------------
# 
# yost_metadata <- data.table::fread(
#   file.path(bcc_dir, "GSE123813_bcc_tcell_metadata.txt.gz")
# )
# yost_clinical <- readxl::read_excel(
#   file.path(bcc_dir, "41591_2019_522_MOESM2_ESM.xlsx"),
#   skip = 2
# ) %>%
#   filter(!is.na(Patient), `Tumor Type` == "BCC") %>%
#   transmute(
#     patient = Patient,
#     response_raw = Response,
#     response_binary = case_when(
#       Response %in% c("Yes", "Yes (CR)") ~ "Responder",
#       Response == "No" ~ "NonResponder",
#       TRUE ~ NA_character_
#     )
#   )
# stopifnot(!anyDuplicated(yost_clinical$patient))
# 
# yost_metadata <- as.data.frame(left_join(yost_metadata, yost_clinical, by = "patient"))
# stopifnot(all(c("cell.id", "patient", "treatment", "cluster", "UMAP1", "UMAP2") %in%
#                 names(yost_metadata)))
# stopifnot(!anyNA(yost_metadata$cell.id), !anyDuplicated(yost_metadata$cell.id))
# rownames(yost_metadata) <- yost_metadata$cell.id
# 
# yost_counts_file <- file.path(bcc_dir, "GSE123813_bcc_scRNA_counts.txt.gz")
# count_columns <- names(data.table::fread(yost_counts_file, nrows = 0))
# gene_column <- count_columns[1]
# 
# yost_clusters <- list(
#   CD4 = c("Tfh", "Tregs"),
#   CD8 = c("CD8_act", "CD8_eff", "CD8_ex", "CD8_ex_act", "CD8_mem")
# )
# 
# for (lineage in names(yost_clusters)) {
#   # Follow the original count-column order, keeping cells that have metadata.
#   lineage_ids <- rownames(yost_metadata)[yost_metadata$cluster %in% yost_clusters[[lineage]]]
#   cell_ids <- intersect(count_columns[-1], lineage_ids)
#   stopifnot(length(cell_ids) > 0)
#   
#   # Read only the gene column and this lineage's matching cells.
#   counts_table <- data.table::fread(yost_counts_file, select = c(gene_column, cell_ids))
#   counts <- as.matrix(counts_table[, cell_ids, with = FALSE])
#   rownames(counts) <- counts_table[[gene_column]]
#   
#   yost_query <- CreateSeuratObject(
#     counts = Matrix::Matrix(counts, sparse = TRUE),
#     meta.data = yost_metadata[cell_ids, , drop = FALSE],
#     assay = "RNA"
#   )
#   
#   # Preserve the author UMAP from the original files. Mapping uses RNA counts.
#   author_umap <- as.matrix(yost_metadata[colnames(yost_query), c("UMAP1", "UMAP2")])
#   colnames(author_umap) <- c("UMAP_1", "UMAP_2")
#   yost_query[["umap"]] <- CreateDimReducObject(
#     embeddings = author_umap, key = "UMAP_", assay = "RNA"
#   )
#   saveRDS(yost_query, file.path(unprocessed_dir, paste0("Yost_", lineage, "_unprocessed.rds")))
#   rm(counts_table, counts, yost_query)
#   invisible(gc())
# }


########## Setup directory ##########

ref_dir <- file.path("figures","data","reference")
out_dir <- file.path("figures","prepare_cd8_cohorts","harmonized_single_cell_mapping")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

atlas_files <- c(
  CD8 = file.path(ref_dir,"CD8.rds"),
  CD4 = file.path(ref_dir,"CD4.rds")
)
reference_cache <- c(
  CD8 = file.path(out_dir,"CD8_balanced_locked_reference.rds"),
  CD4 = file.path(out_dir,"CD4_atlas_balanced_mapping_reference.rds")
)
input_files <- list(
  CD8 = c(
    Liu = file.path(out_dir, "unprocessed_ref", "Liu_CD8_unprocessed.rds"),
    Yost = file.path(out_dir, "unprocessed_ref", "Yost_CD8_unprocessed.rds"),
    `17169-sc` = file.path("figures", "data", "17169.rds"),
    VIG = file.path("figures", "data", "vig.rds"),
    Sade = file.path("figures", "data", "sade.rds"),
    Huuhtanen = file.path("figures", "data", "huuh.rds")
  ),
  CD4 = c(
    Liu = file.path(out_dir, "unprocessed_ref", "Liu_CD4_unprocessed.rds"),
    Yost = file.path(out_dir, "unprocessed_ref", "Yost_CD4_unprocessed.rds")
  )
)


clean_liu_sample <- function(x) {
  x <- sub("^P0*", "P", x)
  x <- gsub("[.](pre|post)[.]0*([0-9]+)$", ".\\1.\\2", x,
            ignore.case = TRUE)
  x
}

# Clean response data
liu_response <- read_excel(
  file.path("figures", "data", "nsclc", "response_info.xlsx")
) %>%
  transmute(
    analysis_id = clean_liu_sample(`Sample Name`),
    response_binary = ifelse(Response == "Yes", 1,
                             ifelse(Response == "No", 0, NA_real_))
  ) %>%
  filter(!is.na(response_binary)) %>%
  distinct(analysis_id, response_binary)


prepare_reference <- function(lineage) {
  cache <- reference_cache[[lineage]]
  if (file.exists(cache)) return(readRDS(cache))
  
  ## If not exists
  message("Preparing locked balanced ", lineage, " reference...")
  ref <- readRDS(atlas_files[[lineage]])
  md <- ref[[]]
  
  ## Chose at most 2500 cells from each cell states
  # Start CD4 sampling at the same seed as map_17169_sc_cd4.R.
  if (lineage == "CD4") {
    set.seed(20260720)
  }
  chosen <- unlist(lapply(split(rownames(md), md[["cell.type"]]),
                          function(z) sample(z, min(length(z), 2500))))
  ref <- subset(ref, cells = chosen)
  
  ## Normalize and Dim-Reduction (3000 mapping genes)
  ref <- NormalizeData(ref, verbose = FALSE)
  ref <- FindVariableFeatures(ref, nfeatures = 3000, verbose = FALSE)
  ref <- ScaleData(ref, features = VariableFeatures(ref), verbose = FALSE)
  ref <- RunPCA(ref, features = VariableFeatures(ref), npcs = 30, verbose = FALSE)
  ## A UMAP model is retained for audit/visualization compatibility, although harmonized state calling uses only the projected PCA neighbors.
  ref <- RunUMAP(ref, reduction = "pca", dims = 1:20,
                 return.model = TRUE, verbose = FALSE)
  
  saveRDS(ref, cache, compress = FALSE)
  inv <- as.data.frame(table(ref[["cell.type"]][, 1]))
  names(inv) <- c("state", "n_reference_cells")
  inv$lineage <- lineage
  write.csv(inv, file.path(out_dir,
                           paste0(lineage, "_reference_inventory.csv")),
            row.names = FALSE)
  ref
}


standardize_metadata <- function(md, cohort) {
  if (cohort == "Liu") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$patient),
      analysis_id = clean_liu_sample(as.character(md$sample)),
      time = ifelse(grepl("[.]pre", md$sample,
                           ignore.case = TRUE), "pre", "post")
    )
    z <- left_join(z, liu_response, by = "analysis_id")
  } else if (cohort == "Yost") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$patient),
      analysis_id = as.character(md$patient),
      time = tolower(as.character(md$treatment)),
      response_binary = ifelse(md$response_binary == "Responder", 1,
                               ifelse(md$response_binary == "NonResponder", 0,
                                      NA_real_))
    )
  } else if (cohort == "17169-sc") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$ID),
      analysis_id = as.character(md$ID),
      time = tolower(as.character(md$Time)),
      response_binary = ifelse(md$Response == "R", 1,
                               ifelse(md$Response == "NR", 0, NA_real_))
    )
  } else if (cohort == "VIG") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$patient),
      analysis_id = as.character(md$patient),
      time = tolower(as.character(md$Time)),
      response_binary = ifelse(md$Response == "R", 1,
                               ifelse(md$Response == "NR", 0, NA_real_))
    )
  } else if (cohort == "Sade") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$patientID),
      analysis_id = as.character(md$patientID),
      time = tolower(as.character(md$Time)),
      response_binary = ifelse(md$Response == "R", 1,
                               ifelse(md$Response == "NR", 0, NA_real_))
    )
  } else if (cohort == "Huuhtanen") {
    z <- data.frame(
      cell = rownames(md), patient = as.character(md$patient),
      analysis_id = as.character(md$patient),
      time = tolower(as.character(md$Time)),
      response_binary = ifelse(md$Response == "R", 1,
                               ifelse(md$Response == "NR", 0, NA_real_))
    )
  } else stop("Unknown cohort: ", cohort)
  z
}


make_locked_query <- function(obj, mapping_genes) {
  assay <- obj[["RNA"]]
  count_layers <- grep("^counts([.]|$)", Layers(assay), value = TRUE)
  if (!length(count_layers)) stop("No RNA count layer")
  
  mats <- lapply(count_layers, function(ly) {
    m <- LayerData(assay, layer = ly)
    present <- intersect(mapping_genes, rownames(m))
    out <- Matrix(0, nrow = length(mapping_genes), ncol = ncol(m),
                  sparse = TRUE,
                  dimnames = list(mapping_genes, colnames(m)))
    out[present, ] <- m[present, , drop = FALSE]
    out
  })
  counts <- do.call(cbind, mats)
  counts <- counts[, colnames(obj)[colnames(obj) %in% colnames(counts)],
                   drop = FALSE]
  CreateSeuratObject(counts = counts,
                     meta.data = obj[[]][colnames(counts), , drop = FALSE])
}


map_one <- function(lineage, cohort, input_file, ref) {
  label_cache <- file.path(
    out_dir, paste0(gsub("[^A-Za-z0-9]+", "_", cohort), "_", lineage,
                    "_locked_cell_labels.rds")
  )
  if (file.exists(label_cache)) {
    ans <- readRDS(label_cache)
    if (!"analysis_id" %in% names(ans)) {
      obj <- readRDS(input_file)
      std <- standardize_metadata(obj[[]], cohort)
      std <- std[match(ans$cell, std$cell), , drop = FALSE]
      ans$patient <- std$patient
      ans$analysis_id <- std$analysis_id
      ans$time <- std$time
      ans$response_binary <- std$response_binary
      saveRDS(ans, label_cache, compress = FALSE)
    }
    return(ans)
  }

  message("Mapping ", cohort, " ", lineage, " with locked settings...")
  obj <- readRDS(input_file)
  std <- standardize_metadata(obj[[]], cohort)
  mapping_genes <- VariableFeatures(ref)
  query <- make_locked_query(obj, mapping_genes)
  std <- std[match(colnames(query), std$cell), , drop = FALSE]
  rm(obj); invisible(gc())

  query <- NormalizeData(query, verbose = FALSE)
  query <- ScaleData(query, features = mapping_genes, verbose = FALSE)
  query <- RunPCA(query, features = mapping_genes, npcs = 30,
                  verbose = FALSE)
  anchors <- FindTransferAnchors(
    reference = ref, query = query, dims = 1:20,
    features = mapping_genes, reference.reduction = "pca",
    verbose = FALSE
  )
  mapped <- MapQuery(
    anchorset = anchors, query = query, reference = ref,
    refdata = list(predicted.celltype = "cell.type"),
    reference.reduction = "pca", reduction.model = NULL,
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
  support <- vapply(seq_len(nrow(nn)), function(i) {
    if (is.na(majority[i])) return(NA_integer_)
    sum(ref_labels[nn[i, ]] == majority[i])
  }, integer(1))

  ans <- std
  ans$state <- majority
  ans$same_state_neighbors_k10 <- support
  ans$cohort <- cohort
  ans$lineage <- lineage
  saveRDS(ans, label_cache, compress = FALSE)
  rm(query, mapped, anchors); invisible(gc())
  ans
}


# Input: per-cell KNN results from map_one
# Out: state composition profile per eligible sample or patient
aggregate_patients <- function(labels, lineage, cohort, states) {
  analysis_cells <- labels %>%
    filter(!is.na(response_binary))
  if (cohort != "Liu") analysis_cells <- filter(analysis_cells, time == "pre")
  
  ### QC table ###
  pqc <- analysis_cells %>%
    group_by(analysis_id, patient, response_binary) %>%
    summarise(
      n_lineage_cells = n(), n_assigned = sum(!is.na(state)),
      assigned_fraction = n_assigned / n_lineage_cells,
      median_same_state_neighbors = median(same_state_neighbors_k10,
                                            na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(eligible = n_lineage_cells >= 50 & n_assigned >= 20)

  eligible <- pqc %>% filter(eligible) %>%
    select(analysis_id, response_binary)
  
  ### eligible proportion table (long format) ###
  counts <- analysis_cells %>%
    semi_join(eligible, by = c("analysis_id", "response_binary")) %>%
    filter(!is.na(state), state %in% states) %>%
    count(analysis_id, patient, response_binary, state, name = "n") %>%
    group_by(analysis_id, patient, response_binary) %>%
    complete(state = states, fill = list(n = 0)) %>%
    mutate(proportion = n / sum(n)) %>%
    ungroup()

  ### Wide format (cell state in the colname, state as element) along with pqc ###
  wide <- counts %>%
    select(analysis_id, patient, response_binary, state, proportion) %>%
    pivot_wider(names_from = state, values_from = proportion,
                values_fill = 0) %>%
    left_join(pqc, by = c("analysis_id", "patient", "response_binary")) %>%
    mutate(sample_id = paste(cohort, analysis_id, sep = "::"),
           cohort = cohort, modality = "single_cell") %>%
    select(sample_id, cohort, modality, response_binary, all_of(states), #save prop in wide form
           n_lineage_cells, n_assigned, assigned_fraction,
           median_same_state_neighbors)
  stem <- paste0(gsub("[^A-Za-z0-9]+", "_", cohort), "_", lineage)
  
  ### SAVE ###
  write.csv(pqc, file.path(out_dir, paste0(stem, "_patient_QC.csv")),
            row.names = FALSE)
  write.csv(wide, file.path(out_dir, paste0(stem, "_baseline_proportions.csv")),
            row.names = FALSE)
  wide
}


########## Harmonize ##########

all_outputs <- list()
for (lineage in names(input_files)) {
  ref <- prepare_reference(lineage)
  states <- sort(unique(as.character(ref[["cell.type"]][, 1])))
  # per cohort
  for (cohort in names(input_files[[lineage]])) {
    labels <- map_one(lineage, cohort, input_files[[lineage]][[cohort]], ref)
    key <- paste(lineage, cohort, sep = "::")
    all_outputs[[key]] <- aggregate_patients(labels, lineage, cohort, states)
  }
  rm(ref); invisible(gc())
}



########## Add in 17169-sc CD4 mapping ########## 

# The 17169-sc CD4 mapping used these exact locked settings. 
cd4_17169 <- read.csv(
  file.path("figures/prepare_cd8_cohorts/17169-sc_CD4_state_proportions_response.csv"),
  check.names = FALSE
)
names(cd4_17169)[names(cd4_17169) == "n_cd4_cells"] <- "n_lineage_cells"
write.csv(cd4_17169,
          file.path(out_dir, "17169_sc_CD4_baseline_proportions.csv"),
          row.names = FALSE)
all_outputs[["CD4::17169-sc"]] <- cd4_17169



########## Concatenate into one file ########## 

names(all_outputs)
inventory <- bind_rows(
  lapply(names(all_outputs), function(k) {
    z <- all_outputs[[k]]
    data.frame(
      lineage = sub("::.*$", "", k), 
      cohort = sub("^.*::", "", k),
      n_patients = nrow(z), 
      n_response = sum(z$response_binary == 1),
      n_nonresponse = sum(z$response_binary == 0),
      median_assigned_fraction = median(z$assigned_fraction, na.rm = TRUE)
    )
  })
)
write.csv(inventory, file.path(out_dir, "harmonized_mapping_inventory.csv"),
          row.names = FALSE)
message("Completed locked single-cell mapping: ", out_dir)

