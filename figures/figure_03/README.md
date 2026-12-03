# Figure 3 — AURA enables comparable atlas-state measurements across single-cell and bulk transcriptomic platforms

Figure 3 tests whether held-out AURA normalization improves agreement between T-cell state profiles measured directly by single-cell RNA-seq and profiles estimated from bulk-like expression data. Panels A–C use matched single-cell and pseudobulk profiles from _47 Liu samples and 22 Yost samples_. Panels D and F visualize sample profiles across six cohorts before and after normalization. Panel E compares baseline CD8⁺ T-cell composition across 14 cohorts


## Inputs

```sh
# A-C
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping
├── unprocessed_ref
│   ├── Liu_CD4_unprocessed.rds
│   ├── Liu_CD8_unprocessed.rds
│   ├── Yost_CD4_unprocessed.rds
│   └── Yost_CD8_unprocessed.rds
└── {Liu,Yost}_{CD4,CD8}_locked_cell_labels.rds

figures/figure_02/scripts/fig2_pseudobulk_simulation/
└── {CD4,CD8}/sigNATURE_simulation_results.rds

# A–C: direct plotting input produced from the files above
figures/figure_03/output/fig3ABC_matched_profiles_norm.csv

##########  D-F  ##########
# The deconvolution was completed using R/cellGeometry (please see the Rmarkdown script in `figures/figure_03/data/projection_inputs/deconv_results_07_06_2026/deconv_results.html`).

# NOTE: The deconv count matrices are provided for replication
figures/figure_03/data/projection_inputs/deconv_results_07_06_2026/
├── 17_169_deconv.csv
├── Aust_deconv.csv
├── deconv_results.html
├── Gide_deconv.csv
└── Riaz_deconv.csv
```


## Codes

```sh
# A-C
Rscript figures/figure_03/scripts/fig3A-C_paired_validation.R

# D-F

```


## Main outputs






<!-- ## TMP
```
# D and F: inputs for regenerating the UMAP coordinates
VS/data/processed/response_prediction_state_matrix.csv
VS/data/processed/response_prediction_metadata.csv

# D and F: direct plotting inputs
VS/output/tables/fig5_pre_normalization_single_cell_bulk_projection_coordinates.csv
VS/output/tables/fig5_normalized_single_cell_bulk_projection_coordinates.csv

# E: six single-cell CD8 baseline profiles already generated on CRC
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/
└── {Liu,Yost,17169_sc,VIG,Sade,Huuhtanen}_CD8_baseline_proportions.csv

# E: four previously analyzed bulk cohorts and four public bulk cohorts
VS/data/public_ici/harmonized_previous_bulk/
└── {17_169,Aust,Gide,Riaz}_deconv_harmonized_percent.csv

VS/data/public_ici/harmonized/
├── {IMvigor210,GSE135222,GSE176307,GSE202069}_CD8_state_proportions.csv
└── IMvigor210_metadata.csv
```

| Panel | Original code | Role |
|---|---|---|
| **D, F** | `VS/analysis/signature_bulk_extension/scripts/00_inventory_inputs.R` | Builds the combined state matrix and response metadata from the bulk deconvolution files and the Liu/Yost single-cell proportion tables. |
| **D** | `VS/analysis/signature_bulk_extension/scripts/16_fig5_pre_normalization_response_projection.R` | Writes the pre-normalization coordinates. |
| **E** | `VS/analysis/public_ici_extension/05_deconvolve_public_bulk.R`, `05b_deconvolve_previous_bulk_harmonized.R`, and `09_harmonize_imvigor210.R` | Produce the bulk proportion tables and IMvigor210 metadata. The Figure 3 redraw combines these with the six single-cell profiles and computes the heatmap. |
| **F** | `VS/analysis/signature_bulk_extension/scripts/10_fig5_normalized_single_cell_bulk_projection.R` | Normalizes profiles within lineage, adjusts for modality, and writes the normalized matrix and projection coordinates. |
| **A–F** | `SanikaPaper/data/rebuild_fig3.R` and `SanikaPaper/data/fig3_panels.R` | The first script reads the inputs and writes the figures. The second defines the panel calculations and plotting functions. | -->