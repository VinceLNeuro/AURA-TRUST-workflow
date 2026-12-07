# AURA/TRUST workflow and manuscript figures

This directory contains the workflows for "An Atlas-Guided Framework Distinguishes Biological Recurrence from Predictive Reproducibility in Immunotherapy Biomarkers". The figures follow a T-cell biomarker from its biological interpretation in a reference atlas to its ability to predict immunotherapy response in an independent cohort.

## Reproducible R environment setup instruction

Run under the repository root `AURA-TRUST-workflow/`

```sh
module load r/4.6.0 #if on cluster

# Confirm which project and library R will use.
Rscript -e 'print(renv::project()); print(.libPaths()[1])'

# Install the locked package versions and check the environment.
Rscript -e 'renv::restore(prompt = FALSE)'
Rscript -e 'renv::status()'
```

### RAM requirement

- Fig1: 64G
- Fig2: 64G (200G for 2E-H)
- Fig3: 16G
- Fig4: 8G
- Fig5: 16G


## Prepare cohort inputs

Please check full cohort information in [STable1](figures/prepare_cd8_cohorts/Supplementary_Table_1.csv).

### Single-cell RNA-seq

In addition to Liu and Yost, the multi-cohort single-cell analyses use four prepared CD8 Seurat objects from Huuhtanen, Sade-Feldman, VIG, and trial 17-169. If these files are already present in `figures/data/`, proceed to atlas mapping when needed (`figures/prepare_cd8_cohorts/harmonize_single_cell_atlas_mapping.R`). To generate them from the study inputs, see `figures/prepare_cd8_cohorts/map_0423.R`.

- The 17-169 cohort also contributes to single-cell CD4 response analysis, the preparation script can be seen [here](figures/prepare_cd8_cohorts/map_17169_sc_cd4.R), using the same preparation and mapping workflow as the CD8 cohorts. For easiness in reproducibility, the wide-format patient profile is provided: `figures/prepare_cd8_cohorts/17169-sc_CD4_state_proportions_response.csv`

### Bulk RNA-seq

The workflow uses eight bulk RNA-seq cohorts. Four cohorts contribute to both the cross-platform projection (Fig 3D and 3F) and the cohort composition analysis (Fig 3E): Davar trial 17-169 (17_169), Lee (Aust), Gide, and Riaz. Four additional cohorts contribute to the composition analysis: GSE135222, GSE176307, GSE202069, and IMvigor210. Detailed preparation steps and scripts can be seen in [figures/figure_03/README.md](figures/figure_03/README.md).


## Figure index

| Figure | Scientific question | Main analyses | Supplementary figure |
|---|---|---|---|
| [Figure 1 — Biological correspondence](figures/figure_01/README.md) | Do published biomarkers and study-specific cell labels identify the same CD8⁺ T-cell populations? | Localization of published signatures on the reference atlas, projection of Yost cells, comparison of original and atlas labels, and patient-level state composition | S1 |
| [Figure 2 — State identifiability and recovery](figures/figure_02/README.md) | Are T-cell states with stronger local neighbour support (higher TRUST) more accurately recovered from pseudobulk mixtures and more clearly separated in held-out single cells? | Pseudobulk deconvolution, state-specific recovery, ten-neighbour support, and independent HCC validation of TRUST | S2 |
| [Figure 3 — Cross-resolution agreement](figures/figure_03/README.md) | Does AURA normalization improve agreement between directly counted and pseudobulk-estimated state profiles from the same sample? How do single-cell and bulk cohort profiles compare after normalization? | Matched-profile agreement, specimen retrieval, cross-cohort embeddings, and baseline composition similarity | S3 |
| [Figure 4 — Cross-cohort response associations](figures/figure_04/README.md) | Are the same T-cell states enriched in immunotherapy responders across cohorts? | Cohort-specific response effects, random-effects meta-analysis, precision, and variation across clinical contexts | S4 |
| [Figure 5 — External predictive transfer](figures/figure_05/README.md) | Does a predictor trained on atlas-state profiles retain discrimination in an independent cohort? | Within-cohort cross-validation, leave-one-cohort-out prediction, and transfer between treatment settings | — |

