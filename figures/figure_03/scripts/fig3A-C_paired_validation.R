suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(cellGeometry)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
})

set.seed(20260728)

########## Define PATH and PARAMS ##########

label_dir <- file.path("figures", "prepare_cd8_cohorts", "harmonized_single_cell_mapping")
raw_dir   <- file.path(label_dir, "unprocessed_ref")
sim_dir   <- file.path("figures", "figure_02", "scripts", "fig2_pseudobulk_simulation")
out_dir   <- file.path("figures", "figure_03", "output")
cache_dir <- file.path(out_dir, "cache")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

state_levels <- list(
  CD4 = c(
    "CD4_c0_Tcm", "CD4_c1_Treg", "CD4_c2_Tn", "CD4_c3_Tfh",
    "CD4_c4_Tstr", "CD4_c5_Tctl", "CD4_c6_Tn_FHIT",
    "CD4_c7_Tn_TCEA3", "CD4_c8_Th17",
    "CD4_c9_Tn_TCF7_SLC40A1", "CD4_c10_Tn_LEF1_ANKRD55",
    "CD4_c11_Tisg"
  ),
  CD8 = c(
    "CD8_c0_t-Teff", "CD8_c1_Tex", "CD8_c2_Teff", "CD8_c3_Tn",
    "CD8_c4_Tstr", "CD8_c5_Tisg", "CD8_c6_Tcm", "CD8_c7_p-Tex",
    "CD8_c8_Teff_KLRG1", "CD8_c9_Tsen", "CD8_c10_Teff_CD244",
    "CD8_c11_Teff_SEMA4A", "CD8_c12_Trm", "CD8_c13_Tn_TCF7"
  )
)
all_states <- unlist(state_levels, use.names = FALSE)

raw_files <- list(
  Liu = c(
    CD4 = file.path(raw_dir, "Liu_CD4_unprocessed.rds"),
    CD8 = file.path(raw_dir, "Liu_CD8_unprocessed.rds")
  ),
  Yost = c(
    CD4 = file.path(raw_dir, "Yost_CD4_unprocessed.rds"),
    CD8 = file.path(raw_dir, "Yost_CD8_unprocessed.rds")
  )
)


########## 1. Get assigned/mapped only cell's pseudobulk counts & proprtion of assigned atlas state ##########

label_file <- function(cohort, lineage) { #cohort locked
  file.path(label_dir, paste0(cohort, "_", lineage, "_locked_cell_labels.rds"))
}

get_counts <- function(object) {
  ans <- tryCatch(
    LayerData(object, assay = "RNA", layer = "counts"),
    error = function(e) NULL
  )
  if (is.null(ans)) {
    ans <- GetAssayData(object, assay = "RNA", slot = "counts")
  }
  as(ans, "dgCMatrix")
}

make_unit_id <- function(labels, cohort) {
  if (cohort == "Liu") {
    as.character(labels$analysis_id)
  } else {
    paste(labels$patient, labels$time, sep = ".")
  }
}

safe_first <- function(x) { #return the first nonNA element
  x <- x[!is.na(x)]
  if (length(x)) x[1] else NA
}

aggregate_sparse_counts <- function(counts, groups, units) {
  # groups = sample id for each cell vector
  # units  = unique sample vector
  membership <- sparseMatrix( # put x=1 at the specified rows
    i = seq_along(groups),    # cell rows
    j = match(groups, units), # indicator for which sample the cell (group) belongs to
    x = 1,
    dims = c(length(groups), length(units)), #cell-by-sample matrix
    dimnames = list(NULL, units)
  )
  counts %*% membership #gene-by-sample
}


### Obtain assigned-cell only pseudobulk counts & proportion of assigned atlas state ###
build_assigned_lineage <- function(cohort, lineage) {
  cache_file <- file.path(
    cache_dir, paste0(cohort, "_", lineage, "_assigned_only_input.rds")
  )
  if (file.exists(cache_file)) return(readRDS(cache_file))

  message("Building assigned-cell-only input: ", cohort, " ", lineage)
  labels_all <- readRDS(label_file(cohort, lineage))
  labels_all$unit_id <- make_unit_id(labels_all, cohort)
  
  # Per sample metadata (P1.pre)
  metadata <- labels_all %>%
    group_by(unit_id) %>%
    summarise(
      cohort = safe_first(cohort),
      patient = safe_first(patient),
      time = safe_first(time),
      response_binary = safe_first(response_binary),
      n_lineage_cells = n(), #all current lineage cells (including unassigned)
      n_assigned = sum(!is.na(state)), #from the atlas mapping
      assigned_fraction = mean(!is.na(state)),
      .groups = "drop"
    ) %>%
    mutate(lineage = lineage)
  
  # **Assigned-cell-only
  labels <- labels_all %>% filter(!is.na(state))
  if (!nrow(labels)) stop("No assigned cells for ", cohort, " ", lineage)
  units <- sort(unique(labels$unit_id)) #sample number

  # Extract pseudobulk from original data (Assigned-cell-only)
  object <- readRDS(raw_files[[cohort]][[lineage]])
  counts <- get_counts(object)
  idx <- match(labels$cell, colnames(counts))
  if (anyNA(idx)) {
    stop(
      cohort, " ", lineage, ": ", sum(is.na(idx)),
      " assigned cells are absent from the raw object."
    )
  }
  counts <- counts[, idx, drop = FALSE]
  pseudobulk <- aggregate_sparse_counts(counts, labels$unit_id, units)

  observed_counts <- unclass(table(
    factor(labels$unit_id, levels = units),
    factor(labels$state, levels = state_levels[[lineage]])
  ))
  # divide by row sum -> sample-statefraction
  observed <- sweep(
    observed_counts, 1, pmax(rowSums(observed_counts), 1), "/"
  )
  metadata <- metadata %>% filter(unit_id %in% units) %>% arrange(unit_id)

  ans <- list(
    cohort = cohort,
    lineage = lineage,
    pseudobulk_counts = pseudobulk,
    observed = observed,
    metadata = metadata
  )
  saveRDS(ans, cache_file, compress = FALSE)
  rm(object, counts, labels, labels_all)
  invisible(gc())
  ans
}


##### RUN ####
inputs <- list()
for (cohort in c("Liu", "Yost")) {
  for (lineage in c("CD4", "CD8")) {
    inputs[[paste(cohort, lineage, sep = "_")]] <-
      build_assigned_lineage(cohort, lineage)
  }
}


########## 2. Deconvolute assigned-only cells generated pseudobulk ##########

markers <- lapply(c("CD4", "CD8"), function(lineage) {
  simulation <- readRDS(file.path(
    sim_dir, lineage, "sigNATURE_simulation_results.rds"
  ))
  simulation$mk_d1
})
names(markers) <- c("CD4", "CD8")


deconvolve_input <- function(x) {
  cache_file <- file.path(
    cache_dir,
    paste0(x$cohort, "_", x$lineage, "_assigned_only_deconvolution.rds")
  )
  if (file.exists(cache_file)) return(readRDS(cache_file))
  
  # obtain the cd4/8 mk file
  mk <- markers[[x$lineage]]
  
  missing <- setdiff(mk$geneset, rownames(x$pseudobulk_counts)) #which genes are marker but missing in pseudobulk
  coverage <- data.frame(
    cohort = x$cohort,
    lineage = x$lineage,
    signature_gene = mk$geneset,
    present = mk$geneset %in% rownames(x$pseudobulk_counts)
  )
  # write.csv(
  #   coverage,
  #   file.path(
  #     out_dir,
  #     paste0(x$cohort, "_", x$lineage, "_signature_gene_coverage.csv")
  #   ),
  #   row.names = FALSE
  # )
  message(
    x$cohort, " ", x$lineage, ": ", length(missing), " of ",
    length(mk$geneset), " signature genes absent."
  )
  test <- fix_bulk(x$pseudobulk_counts, mk)

  # These are the exact settings used in the original lineage-specific
  # cellGeometry simulation.
  fit <- deconvolute(
    mk,
    test = test,
    count_space = TRUE,
    weight_method = "equal",
    use_filter = FALSE,
    arith_mean = TRUE,
    check_comp = TRUE,
    verbose = TRUE
  )
  predicted <- fit$subclass$percent / 100
  predicted <- predicted[, state_levels[[x$lineage]], drop = FALSE]

  ans <- list(
    predicted = predicted,
    missing_signature_genes = missing,
    call = fit$call
  )
  saveRDS(ans, cache_file, compress = FALSE)
  ans
}

##### RUN ####
fits <- lapply(inputs, deconvolve_input)

lineage_matrices <- lapply(c("CD4", "CD8"), function(lineage) {
  keys <- paste(c("Liu", "Yost"), lineage, sep = "_")
  
  # collapse all cohorts rows together for one lineage
  observed <- do.call(rbind, lapply(keys, function(key) {
    #obs_prop matrix
    x <- inputs[[key]]$observed
    #append cohort name to it
    rownames(x) <- paste(inputs[[key]]$cohort, rownames(x), sep = "::")
    x
  }))
  
  predicted <- do.call(rbind, lapply(keys, function(key) {
    x <- fits[[key]]$predicted
    rownames(x) <- paste(inputs[[key]]$cohort, rownames(x), sep = "::")
    x
  }))
  
  ids <- intersect(rownames(observed), rownames(predicted))
  list(
    observed = observed[ids, state_levels[[lineage]], drop = FALSE],
    predicted = predicted[ids, state_levels[[lineage]], drop = FALSE]
  )
})
names(lineage_matrices) <- c("CD4", "CD8")

### create shared cohort sample by all lineage prop matrix for obs and pred ###
common_ids <- intersect(
  rownames(lineage_matrices$CD4$observed),
  rownames(lineage_matrices$CD8$observed)
)
observed <- cbind(
  lineage_matrices$CD4$observed[common_ids, , drop = FALSE],
  lineage_matrices$CD8$observed[common_ids, , drop = FALSE]
)
predicted <- cbind(
  lineage_matrices$CD4$predicted[common_ids, , drop = FALSE],
  lineage_matrices$CD8$predicted[common_ids, , drop = FALSE]
)
observed <- observed[, all_states, drop = FALSE]
predicted <- predicted[, all_states, drop = FALSE]
# [1] 69 26


metadata <- bind_rows(lapply(inputs, `[[`, "metadata")) %>%
  mutate(sample_id = paste(cohort, unit_id, sep = "::")) %>%
  filter(sample_id %in% common_ids) %>%
  select(
    sample_id, cohort, unit_id, patient, time, response_binary,
    lineage, n_lineage_cells, n_assigned, assigned_fraction
  ) %>%
  pivot_wider(
    names_from = lineage,
    values_from = c(n_lineage_cells, n_assigned, assigned_fraction)
  ) %>%
  arrange(match(sample_id, common_ids))

stopifnot(
  identical(metadata$sample_id, common_ids),
  max(abs(rowSums(observed[, state_levels$CD4, drop = FALSE]) - 1)) < 1e-8,
  max(abs(rowSums(observed[, state_levels$CD8, drop = FALSE]) - 1)) < 1e-8,
  max(abs(rowSums(predicted[, state_levels$CD4, drop = FALSE]) - 1)) < 1e-8,
  max(abs(rowSums(predicted[, state_levels$CD8, drop = FALSE]) - 1)) < 1e-8
)


########## 3. Normalizes the paired observed and predicted matrices (Figure 3A–C) ##########

### AURA ###
apply_half_shift <- function(observed_test, predicted_test, beta) {
  list(
    observed = sweep(observed_test, 2, beta / 2, "+"), #margin=2 colwise, stats=beta/2, FUN=+
    predicted = sweep(predicted_test, 2, beta / 2, "-")
  )
}

close_within_lineage <- function(x) {
  ans <- x
  ### within-lineage compositional normalization ###
  for (lineage in names(state_levels)) {
    states_now <- state_levels[[lineage]]
    # sum for one sample across all lineage states
    totals <- rowSums(ans[, states_now, drop = FALSE])
    # prop within lineage
    ans[, states_now] <- sweep(
      ans[, states_now, drop = FALSE],
      1, pmax(totals, .Machine$double.eps), "/"
    )
  }
  ans
}

##### RUN ####

closure <- list(
  observed = close_within_lineage(observed),
  predicted = close_within_lineage(predicted)
)
closure_audit <- data.frame(
  representation = c("Direct single-cell", "Pseudobulk-derived"),
  maximum_absolute_change = c(
    max(abs(closure$observed - observed)), max(abs(closure$predicted - predicted))
  )
)
# write.csv(
#   closure_audit,
#   file.path(out_dir, "Fig2_closure_identity_audit.csv"),
#   row.names = FALSE
# )


# The original AURA modality correction (fitted on all paired profiles; Liu and Yost).
beta_full <- colMeans(closure$predicted) - colMeans(closure$observed)
aura_full <- apply_half_shift(
  closure$observed, closure$predicted, beta_full
)

#### Primary leakage-resistant analysis ####
# Learn state-wise modality shifts in the other cohort, and apply them unchanged to the held-out cohort.
aura_holdout <- list(
  observed = observed * NA_real_,
  predicted = predicted * NA_real_
)
for (heldout in unique(metadata$cohort)) {
  test_idx <- metadata$cohort == heldout
  train_idx <- !test_idx
  # calculate train_beta in one cohort
  beta <- colMeans(closure$predicted[train_idx, , drop = FALSE]) -
    colMeans(closure$observed[train_idx, , drop = FALSE])
  corrected <- apply_half_shift(
    closure$observed[test_idx, , drop = FALSE],
    closure$predicted[test_idx, , drop = FALSE],
    beta
  )
  aura_holdout$observed[test_idx, ] <- corrected$observed
  aura_holdout$predicted[test_idx, ] <- corrected$predicted
}

stages <- list(
  `Raw cellGeometry` = list(
    observed = observed, predicted = predicted
  ),
  `Within-lineage closure` = closure,
  `AURA (full-data sensitivity)` = aura_full,
  `AURA (cohort holdout)` = aura_holdout
)
primary_stages <- c(
  "Raw cellGeometry",
  "Within-lineage closure",
  "AURA (cohort holdout)"
)

profile_table <- bind_rows(lapply(names(stages), function(stage) {
  bind_rows(
    data.frame(
      sample_id = rownames(stages[[stage]]$observed),
      representation = "Direct single-cell",
      normalization_stage = stage,
      stages[[stage]]$observed,
      check.names = FALSE
    ),
    data.frame(
      sample_id = rownames(stages[[stage]]$predicted),
      representation = "Pseudobulk-derived",
      normalization_stage = stage,
      stages[[stage]]$predicted,
      check.names = FALSE
    )
  )
})) %>%
  left_join(metadata, by = "sample_id")

write.csv(
  profile_table,
  file.path(out_dir, "fig3ABC_matched_profiles_norm.csv"),
  row.names = FALSE
)
write.csv(
  metadata,
  file.path(out_dir, "fig3ABC_sample_metadata.csv"),
  row.names = FALSE
)



########## 4. Plot ##########

paired_panels <- function(path, out_dir) {
  data <- read.csv(path, check.names = FALSE)
  
  # Normalization state in profile_table
  stages <- c(Raw = "Raw cellGeometry", Closure = "Within-lineage closure",
              AURA = "AURA (cohort holdout)")
  
  states <- grep("^CD[48]_c[0-9]+_", names(data), value = TRUE)
  stopifnot(length(states) == 26)
  
  colors <- c(Liu = "#7B61A8", Yost = "#008C95")
  
  measurements <- lapply(stages, function(stage) {
    # obtain data from one normalization_stage
    z <- data[data$normalization_stage == stage, ]
    direct <- z[z$representation == "Direct single-cell", ]
    predicted <- z[z$representation == "Pseudobulk-derived", ]
    stopifnot(nrow(direct) > 0, !anyDuplicated(direct$sample_id),
              !anyDuplicated(predicted$sample_id), setequal(direct$sample_id, predicted$sample_id))
    
    # extract the obs and pred
    x <- as.matrix(direct[, states])
    y <- as.matrix(predicted[match(direct$sample_id, predicted$sample_id), states])
    stopifnot(all(is.finite(x)), all(is.finite(y)), all(rowSums(x^2) > 0), all(rowSums(y^2) > 0))
    
    # per-sample R vec
    pearson <- vapply(seq_len(nrow(x)), 
                      function(i) cor(x[i, ], y[i, ]), numeric(1))
    # L2-norm euc dist
    unit_distance <- sqrt(rowSums( 
      ( x / sqrt(rowSums(x^2)) - y / sqrt(rowSums(y^2)) )^2 
    ))
    
    ### matched-sample retrieval rank ###
    ranks <- numeric(nrow(x))
    for (cohort in names(colors)) {
      idx <- which(direct$cohort == cohort)
      
      ranks[idx] <- vapply(seq_along(idx), function(i) {
        # For each pseudobulk sample (pred/y[i]) within its cohort --> calculate distance with 
        # observed single cell samples
        distance <- sqrt(rowSums( sweep(x[idx, , drop = FALSE], 2, y[idx[i], ], "-")^2 ))
        
        # rank the distance -> select the rank of the true match
        rank(distance, ties.method = "min")[i]
      }, numeric(1))
    }
    data.frame(id = direct$sample_id, cohort = direct$cohort,
               pearson, unit_distance, rank = ranks)
  })
  
  
  ids <- measurements$Raw$id
  measurements <- lapply(measurements, function(z) {
    stopifnot(setequal(z$id, ids))
    z[match(ids, z$id), ]
  })
  cohort <- measurements$Raw$cohort
  stopifnot(setequal(cohort, names(colors)))
  
  
  ### Plotting with ggplot2 --------------------------------------------------
  
  # 1. Stack the three stages into one table
  # Each row represents one sample at one normalization stage
  plot_data <- dplyr::bind_rows(measurements, .id = "stage")
  plot_data$stage <- factor(plot_data$stage, levels = c("Raw", "Closure", "AURA"))
  
  ### SAVE ###
  write.csv(
    plot_data[, c("id", "cohort", "stage", "pearson", "unit_distance", "rank")],
    file.path(out_dir, "fig3AB_per_sample_metrics.csv"),
    row.names = FALSE
  )
  
  
  cohort_colors <- c(Liu = "#7B61A8", Yost = "#008C95")
  stage_colors <- c(Closure = "#7B61A8", AURA = "#D55E00")
  
  # 2. Panels A and B share the same design.
  # metric selects a numeric column from plot_data. Each line follows one
  # sample across stages, and each diamond is a cohort median at that stage.
  # Returns a ggplot object.
  paired_plot <- function(metric, title, y_label) {
    ggplot(plot_data, aes(x = stage, y = .data[[metric]], color = cohort)) +
      geom_line(aes(group = id), alpha = 0.23, linewidth = 0.4) +
      geom_point(alpha = 0.66, size = 1.5) +
      stat_summary(
        aes(group = cohort),
        fun = median, geom = "point", shape = 18, size = 4,
        position = position_dodge(width = 0.26)
      ) +
      scale_color_manual(values = cohort_colors) +
      labs(title = title, x = NULL, y = y_label, color = "Cohort") +
      theme_classic(base_size = 11) +
      theme(legend.position = "top")
  }
  
  plot_a <- paired_plot(
    "pearson", "A. Per-sample profile agreement", "Pearson correlation"
  )
  plot_b <- paired_plot(
    "unit_distance", "B. Paired representation distance",
    "Unit-normalized Euclidean distance"
  )
  
  # 3. Panel C. Calculate retrieval rates separately for each cohort and stage.
  # At threshold k, a hit means the correct sample ranked among the top k.
  retrieval_rows <- list()
  for (cohort_name in names(cohort_colors)) {
    for (stage_name in names(stage_colors)) {
      ranks <- measurements[[stage_name]]$rank[cohort == cohort_name]
      
      # setup topk (at most 20) threshold --> count hits at different threshold
      n <- length(ranks)
      k <- seq_len(min(20, n))
      
      hits <- vapply(k, function(limit) sum(ranks <= limit), integer(1))
      ## find binomial interval
      ci <- vapply(hits, function(h) binom.test(h, n)$conf.int, numeric(2))
      
      key <- paste(cohort_name, stage_name, sep = "_")
      retrieval_rows[[key]] <- data.frame(
        cohort = cohort_name, stage = stage_name, k = k,
        n_sampes = n, hits = hits, 
        rate = hits / n, lower = ci[1, ], upper = ci[2, ], chance = k / n
      )
    }
  }
  
  retrieval <- dplyr::bind_rows(retrieval_rows)
  ### SAVE ###
  write.csv(
    retrieval,
    file.path(out_dir, "fig3C_topk_retrieval.csv"),
    row.names = FALSE
  )
  
  retrieval$stage <- factor(retrieval$stage, levels = names(stage_colors))
  chance_line <- unique(retrieval[c("cohort", "k", "chance")])
  selected_k <- c(1, 3, 5, 10, 20)
  
  plot_c <- ggplot(retrieval, aes(x = k, y = rate)) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper, fill = stage),
      alpha = 0.13, show.legend = FALSE
    ) +
    geom_line(
      data = chance_line, aes(x = k, y = chance),
      inherit.aes = FALSE, linetype = "dotted"
    ) +
    geom_line(aes(color = stage), linewidth = 0.8) +
    geom_point(
      data = subset(retrieval, k %in% selected_k),
      aes(color = stage), size = 1.6
    ) +
    facet_wrap(~cohort, nrow = 1) +
    scale_color_manual(values = stage_colors) +
    scale_fill_manual(values = stage_colors) +
    scale_x_continuous(breaks = selected_k) +
    scale_y_continuous(
      limits = c(0, 1), breaks = seq(0, 1, 0.2),
      labels = scales::label_percent(accuracy = 1)
    ) +
    labs(
      title = "C. Matched-sample retrieval within cohort",
      x = "Top-k rank threshold", y = "Cumulative retrieval rate",
      color = "Normalization"
    ) +
    theme_bw(base_size = 11) +
    theme(legend.position = "top")
  
  list(A = plot_a, B = plot_b, C = plot_c)
}

#### SAVE ####
plots <- paired_panels(file.path(out_dir, "fig3ABC_matched_profiles_norm.csv"), out_dir = out_dir)

for (panel in names(plots)) {
  ggsave(
    filename = file.path(out_dir, paste0("Fig3", panel, ".png")),
    plot = plots[[panel]], width = 7, height = 4.5, units = "in", dpi = 300
  )
}


