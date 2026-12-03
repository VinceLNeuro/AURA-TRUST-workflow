# Figure 2 — Atlas-state identifiability, pseudobulk recovery, and state separability

Figure 2 tests whether T-cell states with stronger local neighbourhood support can be recovered more accurately from bulk-like transcriptomic mixtures. TRUST quantifies local support for a cell’s assigned state using its ten nearest reference neighbours. The analysis relates state-level TRUST to two outcomes: recovery of known state proportions in simulated pseudobulk mixtures and separation of deposited T-cell states in held-out single cells.

Panels A–B compare known and estimated CD8⁺ state proportions. Panel C describes neighbour support for mapped Liu CD8⁺ cells. Panel D relates TRUST to recovery across states. Panels E–H evaluate TRUST in an independent hepatocellular carcinoma cohort, GSE206325.


## Inputs

```sh
#### Simulation input (need to update the data_dir in the script) ####
figures/data/reference/
├── CD4.rds
└── CD8.rds

#### Plotting input ####
# A-B
figures/figure_02/scripts/fig2_pseudobulk_simulation/{CD4,CD8}/sigNATURE_simulation_results.rds

# C: require Liu's data if start from scratch
figures/data/nsclc
├── GSE179994_all.Tcell.rawCounts.rds
├── GSE179994_Tcell.metadata.tsv
└── response_info.xlsx
## or, use intermediate files
figures/figure_02/output/fig2C_Liu_CD8_neighbor_support.csv

# D: Need to run  cohort harmonization  before drawing 2D
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/Liu_{CD4,CD8}_locked_cell_labels.rds

# E-H
figures/data/GSE206325/
├── GSE206325_data_SingleCellExperiment_object.Rda
├── GSE206325_data_SingleCellExperiment_object.Rda.gz
├── GSE206325_full_HCC_cluster_annotation.csv.gz
├── GSE206325_revised_processed_TCR.csv.gz
├── GSE206325_sample_annots_Liver_Treated_patients.csv.gz
└── sample_annotations_uncompressed.csv
```


## Codes

```sh
# NOTE: check paths before run

Rscript figures/figure_02/scripts/fig2_pseudobulk_simulation/run_sigNATURE_simulation.R
# sbatch figures/figure_02/scripts/fig2_pseudobulk_simulation/run.sh

Rscript figures/figure_02/scripts/fig2_pseudobulk_simulation/fig2AB.R
Rscript figures/figure_02/scripts/fig2C_knn.R
Rscript figures/prepare_cd8_cohorts/harmonize_single_cell_atlas_mapping.R #comment out other cohorts
Rscript figures/figure_02/scripts/fig2D_TRUST_assoc.R

sbatch figures/figure_02/scripts/fig2E-H_run.sh
```


## Main data output (for downstream analysis)

- Simulation data and results: `figures/figure_02/scripts/fig2_pseudobulk_simulation/{CD8,CD4}/sigNATURE_simulation_results.rds`

- Harmonized mapped cohort: `figures/prepare_cd8_cohorts/harmonized_single_cell_mapping`
