# Figure 5 — Within-cohort prediction and cross-cohort transfer of immunotherapy response

Figure 5 asks whether a response model trained on atlas-defined CD8 T-cell proportions predicts response in an independent cohort. Panel A measures within-cohort discrimination, B tests transfer to unseen cohorts, and C compares the two for ridge logistic regression. Panels D and E repeat the transfer experiment among melanoma cohorts, first within anti-PD-1 monotherapy and then across regimen groups. AUC is the area under the receiver operating characteristic curve. An AUC of 0.5 indicates chance ranking.


## Inputs

Figure 5 starts from the saved sample profiles generated for earlier figures. One small study-level annotation tables is included in `figures/figure_05/data/`, which can be derived from [Supplementary_Table_1.csv](../prepare_cd8_cohorts/Supplementary_Table_1.csv).

```sh
# Create shared matrix (01_build_prediction_matrix.R)
figures/figure_03/output/projection/processed/response_prediction_*
figures/figure_03/output/bulk/harmonized/IMvigor210_*
figures/prepare_cd8_cohorts/harmonized_single_cell_mapping/{Liu,Yost,17169_sc,VIG,Sade,Huuhtanen}_CD8_baseline_proportions.csv
```

The shared CD8 prediction matrix per-cohort summary of responders vs non-responders can be checked [here](output/tables/expanded_cohort_inventory.csv).

```sh
# Inputs for model training, prediction, and evaluation
figures/figure_05/output/tables/expanded_CD8_prediction_matrix.csv
```


## Codes

### Refit from the cohort profiles

Step 01 creates the shared matrix. Steps 02, 03 and 04 can then run independently, each in its own R session. Run step 05 after all three finish. The model scripts use `glmnet`, `MASS`, `class`, `rpart`, `nnet`, `ranger` and `e1071`.

```sh
Rscript figures/figure_05/scripts/01_build_prediction_matrix.R
Rscript figures/figure_05/scripts/02_within_cohort_cv.R
Rscript figures/figure_05/scripts/03_zero_shot_transfer.R         # ~3mins (8 cores)
Rscript figures/figure_05/scripts/04_melanoma_regimen_transfer.R  # ~2mins (8 cores)
Rscript figures/figure_05/scripts/05_draw_figure_05.R
```

#### Main Outputs and Logs

1. __Within-cohort__ predictions, model failure logs, and evaluation results
    - Predictions: `figures/figure_05/output/tables/expanded_cv_predictions.csv`
    - Averaged performance aross repeated folds: `figures/figure_05/output/tables/expanded_method_performance.csv` 
    - Failure logs with error specified: `figures/figure_05/output/tables/expanded_model_failures.csv` (QDA and LDA enriched)

2. __Zero-shot transfer__ (by different featurization, _modality_ regime, and ML models)
    - Predictions: `figures/figure_05/output/tables/Fig5BC_zero_shot_predictions.csv`
    - Performance: `figures/figure_05/output/tables/Fig5BC_zero_shot_metrics.csv`

3. __Melanoma transfer__ (by different featurization, _treatment_ regime, and ML models)
    - Cohorts: `figures/figure_05/output/tables/melanoma_treatment_cohort_audit.csv`
    - Predictions: `figures/figure_05/output/tables/melanoma_treatment_transfer_predictions.csv`
    - Performance: `figures/figure_05/output/tables/melanoma_treatment_transfer_metrics.csv`


### Redraw for reviewers

This command writes the five panels and the composite from the included summaries. It uses `pheatmap`, `ggplot2`, `grid`, and `gridExtra`.

```sh
Rscript figures/figure_05/scripts/05_draw_figure_05.R
```

To display a single panel on the current R graphics device:

```r
source("figures/figure_05/R/figure_05_plots.R")
draw_figure_05("E")
```

