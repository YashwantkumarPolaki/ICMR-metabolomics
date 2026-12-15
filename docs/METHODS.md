# Methods

## Data
| Study | Matrix and method | Groups | Use |
|---|---|---|---|
| ST003390 | serum, targeted LC-MS, six panels | 100 newly diagnosed T2DM, 200 healthy | four panels modelled; AN005562/63 deposit T2DM samples only |
| ST000816 | plasma, LC-MS lipidomics | 10 DKD progressors, 10 non-progressors (baseline) | exploratory |
| ST003274 / ST003275 | human left ventricle, metabolites / lipids | ischaemic cardiomyopathy with (14) and without (16) diabetes, donors | tissue study |

## Preprocessing
Values are used as deposited. Non-numeric, non-finite and negative cells become missing and are counted. Extreme
values (robust z > 5 on the log scale) are flagged and kept. Inside each training fold: median imputation,
zero-variance filter, log10, standardisation. Per-sample median normalisation is a sensitivity analysis only,
because targeted panels report absolute concentrations.

## Statistics and feature selection
Two-sided Mann-Whitney U per feature; Benjamini-Hochberg across all tested features of a contrast; rank-biserial
correlation and log2 median ratio as effect sizes. PLS-DA with components chosen by inner CV, a label permutation
test and VIP scores (VIP from the full fit is descriptive). LASSO selection frequency is counted across outer folds.

## Models and evaluation
Logistic regression, LASSO, SVM, random forest, XGBoost, LightGBM with balanced class weights and small grids.
ST003390: 5-fold x 5-repeat nested stratified CV. Small cohorts (n = 20, n = 30): leave-one-out with fixed
hyperparameters and a label permutation test. AUC intervals are a bootstrap over subjects of out-of-fold scores
and ignore refitting variability. Calibration: Brier score and quantile reliability curve of out-of-fold
probabilities.

## Explainability and pathways
Out-of-fold TreeExplainer SHAP on XGBoost, only where the lower AUC bound is at least 0.70, with fold-to-fold rank
agreement. KEGG over-representation with the mapped measured panel as background.

## Not implemented
Raw LC-MS processing (peak picking, alignment, identification), drift correction from QC samples, deep learning,
clinical or imaging fusion, external validation.
