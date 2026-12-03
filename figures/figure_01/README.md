# Figure 1 — Biological correspondence of published CD8⁺ T-cell biomarkers

Figure 1 examines whether published immunotherapy-response signatures and study-specific CD8⁺ T-cell labels describe similar populations when placed on a common reference atlas. Panels B–F use the reference atlas alone. Panels G–I introduce the _Yost (basal cell carcinoma; BCC) and Liu (non-small-cell lung cancer; NSCLC) cohorts_.

## Inputs

Large inputs should be obtained through the [documented data-preparation workflow](https://github.com/Sanikak24/sigNATURE-Framework/tree/main).

```
figures/data/reference/
├── CD4.rds
└── CD8.rds
figures/data/bcc/
├── 41591_2019_522_MOESM2_ESM.xlsx
├── GSE123813_bcc_scRNA_counts.txt.gz
└── GSE123813_bcc_tcell_metadata.txt.gz
figures/data/nsclc
├── GSE179994_all.Tcell.rawCounts.rds
├── GSE179994_Tcell.metadata.tsv
└── response_info.xlsx
```

## Codes

```sh
# Interactive session
srun -M htc -p htc -c8 --mem=64 -t4:00:00 --pty bash
module load r/4.6.0 #if on cluster

# Analyze
Rscript figures/figure_01/scripts/fig1B-F.R
Rscript figures/figure_01/scripts/fig1G-H_atlasMapping_majVote_alluvial.R
## Also process supplementary fig data
Rscript figures/figure_01/scripts/sfig_01/sfig1_process_Liu.R
## fig1I
Rscript figures/figure_01/scripts/fig1I.R
```

## Main data output (for downstream analysis)

1. `figures/figure_01/output/Yost_CD8_Mapped_Final.rds`
2. `figures/figure_01/output/Liu_CD8_KNN_Mapped.rds`
3. `figures/figure_01/output/cd8_atlas_state_proportions.csv` (prop table)
4. `figures/figure_01/output/liu_yost_cd8_state_proportions_all_patients_long.csv` (prop table)


