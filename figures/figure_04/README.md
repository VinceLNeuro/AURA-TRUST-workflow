# Figure 4 — T-cell state composition and response effects across cohorts

Figure 4 asks whether cohorts with similar CD8 T-cell composition also show similar associations with immunotherapy response, and whether adding independent bulk cohorts improves the precision of those associations. 

## Cohen's d

Within each cohort and lineage, a positive __Cohen's d__ (i.e., response effect in paper) indicates that the state occupies a larger __mean proportion of the lineage in responders__. A zero pooled standard deviation gives an undefined effect.

## Pooling cohort effects (Hedges' g)

For each CD8 T-cell state and prespecified cohort set, `meta_one()` (`figures/figure_04/R/fig4_methods.R`) uses each cohort's responder and nonresponder sample sizes to convert Cohen's d to the small-sample-corrected Hedges' g. It then pools those estimates using a **DerSimonian–Laird random-effects meta-analysis**. Each cohort's weight is the inverse of its sampling variance plus the estimated between-cohort variance.

Panel C compares the *standard error* of the pooled effect __before and after adding three independent bulk cohorts__. Panel E displays *Hedges' g and its 95% confidence interval* for each __treatment-defined cohort set__. For the Davar single-cell group, only one cohort contributes, so the function sets $\tau^2$ to zero and reports that cohort's estimate and interval.


## Inputs

Figure 4 starts from the saved sample profiles generated for earlier figures. The two small study-level annotation tables are included in `figures/figure_04/data/`, which can be derived from [Supplementary_Table_1.csv](../prepare_cd8_cohorts/Supplementary_Table_1.csv).

```sh
# To calculate cohort's cohen's d (01_build_cohort_effects.R)
figures/figure_03/output/projection/processed/response_prediction_*
figures/figure_03/output/bulk/harmonized/IMvigor210_*
figures/figure_03/output/bulk/harmonized_previous_bulk/{17_169,Aust,Gide,Riaz}_deconv_harmonized_percent.csv
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/{Liu,Yost,17169_sc,VIG,Sade,Huuhtanen}_CD8_baseline_proportions.csv`

# Calculate plotting stats (02_compute_panel_tables.R)
figures/figure_04/output/tables/fig4_cohort_state_effects.csv
figures/figure_03/output/projection/tables/fig3E_cohort_cd8_composition_similarity.csv
figures/figure_04/data/cohort_metadata_used.csv

# **Inputs for plotting function (outputs from function 01/02)
figures/figure_04/output/tables
├── fig4A_cohort_pairs.csv
├── fig4A_inference.csv
├── fig4CE_pooled_effects.csv
├── fig4_cohort_state_effects.csv
└── fig4D_permanova.csv
figures/figure_04/data/Fig4B_cohort_annotations.csv
```


## Codes

```sh
cd /ix/hpark/tvl/AURA-TRUST-workflow

Rscript figures/figure_04/scripts/01_build_cohort_effects.R
Rscript figures/figure_04/scripts/02_compute_panel_tables.R
Rscript figures/figure_04/scripts/03_draw_figure_04.R
```

[Reviewers] To redraw from saved results, start at step 03 with the five CSVs in `output/tables/` and the panel B annotation table.

