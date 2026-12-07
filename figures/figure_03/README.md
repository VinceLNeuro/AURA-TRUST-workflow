# Figure 3 — AURA enables comparable atlas-state measurements across single-cell and bulk transcriptomic platforms

Figure 3 tests whether held-out AURA normalization improves agreement between T-cell state profiles measured directly by single-cell RNA-seq and profiles estimated from bulk-like expression data. Panels A–C use matched single-cell and pseudobulk profiles from _47 Liu samples and 22 Yost samples_. Panels D and F visualize sample profiles across six cohorts before and after normalization. Panel E compares baseline CD8⁺ T-cell composition across 14 cohorts.


## AURA normalization

AURA adjusts each T-cell state for the average difference __between two ways of measuring__ its abundance. The adjustment is additive and is applied separately to each state after calculating proportions within the CD4 and CD8 lineages. With equal group sizes and means estimated on the same data, the regression adjustment (bulk) and the half-shift (pseudobulk) give identical values.

- Figure 3A–C — AURA between __pseudobulk__ and single-cell profiles

    - Each sample provides two estimates of T-cell state proportions, one from counting atlas-assigned single cells and one from deconvolving pseudobulk RNA-seq generated from those same cells.

    - AURA learns the average difference for each state in one cohort (i.e., training cohort) and applies the correction (beta/2) to the other cohort (i.e., held-out cohort) to test whether the paired profiles agree more closely.

- Figure 3D and 3F - AURA between __bulk RNA-seq__ and single-cell profiles

    - The bulk and single-cell samples come from different cohorts and are unpaired.

    - For each T-cell state, cross-platform AURA regressed its proportion on measurement modality and added the pooled mean to the residuals. This aligned the bulk and single-cell means while preserving differences among samples within each modality. Because modality and cohort overlap, the adjustment can also remove cohort-related differences.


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


##########  D & F  ##########
# The deconvolution was completed using cellGeometry (please see the Rmarkdown script in `figures/figure_03/data/projection_inputs/deconv_results_07_06_2026/deconv_results.html`).

# NOTE: The deconv count matrices are provided for replication of UMAP (will redo deconv for E)
figures/figure_03/data/projection_inputs/deconv_results_07_06_2026/
├── 17_169_deconv.csv
├── Aust_deconv.csv
├── deconv_results.html
├── Gide_deconv.csv
└── Riaz_deconv.csv

# The Liu CD4/8 atlas mapped proportion tables are derived from figures/figure_02/scripts/fig2C_knn.R outputs (if run through the pipeline, you should expect a figures/figure_02/output/Liu_CD8_KNN_Mapped_uncorrected.rds file)

# The Yost CD4/8 atlas mapped proportion tables are derived from figures/figure_01/scripts/fig1G-H_atlasMapping_majVote_alluvial.R (expect a figures/figure_01/output/Yost_CD8_Mapped_Final.rds)

# NOTE: For ease of replication, the pooled cell state proportion table are provided
figures/figure_03/data/projection_inputs/
├── deconv_results_07_06_2026
├── Liu_Yost_pooled_atlas_proportions_table.csv         # CD8
└── Liu_Yost_pooled_CD4_atlas_proportions_table.csv     # CD4

# D, F: direct plotting input produced from the files above
figures/figure_03/output/projection/tables
├── fig3D_pre_normalization_single_cell_bulk_projection_coordinates.csv
└── fig3F_normalized_single_cell_bulk_projection_coordinates.csv


##########  E  ##########
# 14 cohorts (6 single-cell + 4 original bulk + 4 public bulk)
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/{Liu,Yost,17169_sc,VIG,Sade,Huuhtanen}_CD8_baseline_proportions.csv
figures/data/bulk_val
├── gene_counts_17-169.csv
├── Gide
│   ├── count.table_Gide.csv
│   ├── Gide_moduleScores_ctrlSub_4groups.csv
│   └── Metadata_gide.csv
├── Lee
│   ├── Australian_sampleTableScored.csv
│   └── count.table_Aust.csv
├── Metadata_17_169.csv
├── public_ici
│   ├── GSE135222_expression.tsv.gz
│   ├── GSE135222_series_matrix.txt.gz
│   ├── GSE176307_sample_key.csv.gz
│   ├── GSE176307_series_matrix.txt.gz
│   ├── GSE176307_tpm.tsv.gz
│   ├── GSE202069_series_matrix.txt.gz
│   ├── GSE202069_tpm.txt.gz
│   └── SOURCES.md
└── Riaz
    ├── count.table_Riaz.csv
    ├── Riaz_sampleTableScored.csv
    └── Riaz_sampleTableScored.xlsx

# E: direct inputs for correlation calculation (produced from the files above)
figures/figure_03/output/bulk/harmonized_previous_bulk/
└── {17_169,Aust,Gide,Riaz}_deconv_harmonized_percent.csv

figures/figure_03/output/bulk/harmonized
├── {IMvigor210,GSE135222,GSE176307,GSE202069}_CD8_state_proportions.csv
└── IMvigor210_metadata.csv

# E: direct plotting input produced from the files above
figures/figure_03/output/projection/tables/fig3E_cohort_cd8_composition_similarity.csv
```


## Codes

```sh
# A-C
Rscript figures/figure_03/scripts/fig3A-C_paired_validation.R

# D-F
Rscript figures/figure_03/scripts/fig3D-F/00_inventory_inputs.R
# figures/figure_03/output/projection/processed/
# ├── response_prediction_metadata.csv
# └── response_prediction_state_matrix.csv
Rscript figures/figure_03/scripts/fig3D-F/01_pre_normalization_response_projection.R
Rscript figures/figure_03/scripts/fig3D-F/02_normalized_single_cell_bulk_projection.R

# E
## Original bulk cohorts
Rscript figures/figure_03/scripts/bulk/00_export_sample_manifests.R
Rscript figures/figure_03/scripts/bulk/01_build_markers.R
Rscript figures/figure_03/scripts/bulk/02_deconvolve_four_cohorts.R
#   out: figures/figure_03/output/bulk/harmonized_previous_bulk/

## Pubic bulk cohorts
Rscript figures/figure_03/scripts/bulk/03_prepare_three_GEO_cohorts.R
Rscript figures/figure_03/scripts/bulk/04_prepare_IMvigor210.R
Rscript figures/figure_03/scripts/bulk/05_deconvolve_public_cohorts.R
#   out: figures/figure_03/output/bulk/harmonized

## Plot
Rscript figures/figure_03/scripts/fig3E_cohort_cd8_composition_similarity.R
```


## Logs

- Check original bulk cohorts deconvolution logs, marker gene coverage (cell sampling: [here](output/bulk/harmonized/balanced_marker_sampling.csv)), and settings: [here](output/bulk/harmonized_previous_bulk/previous_bulk_deconvolution_qc.csv)
- Check public bulk cohorts clinical manifestation: [here](output/bulk/harmonized/public_ici_bulk_manifest.csv)
- Check public bulk cohorts deconvolution logs and settings: [here](output/bulk/harmonized/public_bulk_deconvolution_qc.csv)


## Main output for downstream analyses

- State proportion similarity matrix:
    - `figures/figure_03/output/projection/tables/fig3E_cohort_cd8_composition_similarity.csv`
- State proportion matrix for later calculating cohort-specific response effects:
    - `figures/figure_03/output/bulk/harmonized_previous_bulk/{17_169,Aust,Gide,Riaz}_deconv_harmonized_percent.csv`
    - `figures/figure_03/output/bulk/harmonized/IMvigor210_CD8_state_proportions.csv` + metadata
    - `figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/{Liu,Yost,17169_sc,VIG,Sade,Huuhtanen}_CD8_baseline_proportions.csv`
