# AI-driven metabolomics for diabetes complications: technical report

Generated 2026-12-14 by `run_pipeline.py`. All numbers come from the tables in `outputs/tables`.

## Summary
- ST003390 (serum, targeted LC-MS): newly diagnosed T2DM vs healthy control. Four of six analyses have both groups (200 controls, 100 T2DM); two have T2DM only and were not modelled.
- Internal cross-validated ROC-AUC, best model per analysis: AN005559 0.985 (SVM); AN005560 0.987 (LogisticRegression); AN005561 0.999 (SVM); AN005564 1.000 (SVM).
- **AN005564 is excluded from biological interpretation:** unresolved technical confound (outputs/investigations/AN005564/REPORT.md).
- These AUCs are **internal** estimates from one centre and one study. They are not external validation, do not concern any diabetic complication, and do not indicate clinical readiness.
- ST003390 contains no DKD or cardiovascular outcome. The DKD evidence in this project is still ST000816 (n=20), where performance is not distinguishable from chance.
- Diabetic cardiomyopathy was examined only in **end-stage heart tissue** (exploratory, 14 vs 16 patients): no feature differs after correction and no model holds up after correcting for the number of models tried. These are not blood biomarkers; blood-based work is blocked.

## Why the high ST003390 performance needs caution
1. Cases and controls differ in glycaemia by definition; glucose and related sugars are diagnostic proxies, not discoveries.
2. No per-sample age, sex or BMI is deposited, so confounding by these cannot be measured or adjusted. Controls came from a physical examination centre and patients from an endocrinology department.
3. No run order, batch or QC-sample information is deposited. If cases and controls were run in separate blocks, technical differences would be indistinguishable from disease.
4. Choosing the best of six models after the fact is optimistic; the full table is given below.

## Global shift between groups
A shift of the whole panel is a warning sign for dilution, batch or processing differences. It is large in AN005564: the typical lipid species is roughly halved in T2DM while the summed signal is higher. See the technical-confounding investigation below.

| analysis_id | median_feature_ratio_T2DM_to_control | percent_features_lower_in_T2DM | auc_of_sample_median_alone |
|---|---|---|---|
| AN005559 | 1.054 | 36.893 | 0.604 |
| AN005560 | 0.973 | 55.102 | 0.376 |
| AN005561 | 1.137 | 32.394 | 0.747 |
| AN005564 | 0.470 | 72.618 | 0.056 |

## Methods
- Values used as deposited (absolute concentrations); no sample normalisation in the primary analysis.
- Inside each training fold: median imputation, zero-variance filter, log10, standardisation.
- Repeated nested stratified CV (5 outer folds x 5 repeats, 3 inner folds for hyperparameters). Class weights handle the 2:1 imbalance. Seed in `config/pipeline.yaml`.
- AUC is the mean over repeats. The 95% CI is a bootstrap over subjects of the rank-averaged out-of-fold score; it ignores refitting variability and is therefore optimistic. Confusion matrices use the majority vote over repeats.
- No samples or features were removed. Extreme values are flagged only.

## Model comparison (ST003390)

| analysis_id | model | n_samples | n_features | roc_auc | auc_ci_low | auc_ci_high | accuracy | precision | recall | f1 | sensitivity | specificity | tn | fp | fn | tp |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| AN005559 | LogisticRegression | 300 | 103 | 0.978 | 0.967 | 0.994 | 0.953 | 0.922 | 0.940 | 0.931 | 0.940 | 0.960 | 192 | 8 | 6 | 94 |
| AN005559 | LASSO | 300 | 103 | 0.981 | 0.973 | 0.995 | 0.943 | 0.903 | 0.930 | 0.916 | 0.930 | 0.950 | 190 | 10 | 7 | 93 |
| AN005559 | SVM | 300 | 103 | 0.985 | 0.974 | 0.996 | 0.953 | 0.939 | 0.920 | 0.929 | 0.920 | 0.970 | 194 | 6 | 8 | 92 |
| AN005559 | RandomForest | 300 | 103 | 0.974 | 0.954 | 0.991 | 0.937 | 0.918 | 0.890 | 0.904 | 0.890 | 0.960 | 192 | 8 | 11 | 89 |
| AN005559 | XGBoost | 300 | 103 | 0.971 | 0.946 | 0.992 | 0.940 | 0.910 | 0.910 | 0.910 | 0.910 | 0.955 | 191 | 9 | 9 | 91 |
| AN005559 | LightGBM | 300 | 103 | 0.971 | 0.955 | 0.993 | 0.943 | 0.919 | 0.910 | 0.915 | 0.910 | 0.960 | 192 | 8 | 9 | 91 |
| AN005560 | LogisticRegression | 300 | 98 | 0.987 | 0.981 | 0.997 | 0.947 | 0.938 | 0.900 | 0.918 | 0.900 | 0.970 | 194 | 6 | 10 | 90 |
| AN005560 | LASSO | 300 | 98 | 0.985 | 0.979 | 0.995 | 0.940 | 0.910 | 0.910 | 0.910 | 0.910 | 0.955 | 191 | 9 | 9 | 91 |
| AN005560 | SVM | 300 | 98 | 0.982 | 0.979 | 0.996 | 0.933 | 0.908 | 0.890 | 0.899 | 0.890 | 0.955 | 191 | 9 | 11 | 89 |
| AN005560 | RandomForest | 300 | 98 | 0.960 | 0.938 | 0.984 | 0.940 | 0.988 | 0.830 | 0.902 | 0.830 | 0.995 | 199 | 1 | 17 | 83 |
| AN005560 | XGBoost | 300 | 98 | 0.981 | 0.969 | 0.995 | 0.937 | 0.955 | 0.850 | 0.899 | 0.850 | 0.980 | 196 | 4 | 15 | 85 |
| AN005560 | LightGBM | 300 | 98 | 0.968 | 0.959 | 0.994 | 0.933 | 0.965 | 0.830 | 0.892 | 0.830 | 0.985 | 197 | 3 | 17 | 83 |
| AN005561 | LogisticRegression | 300 | 71 | 0.997 | 0.995 | 1.000 | 0.980 | 0.980 | 0.960 | 0.970 | 0.960 | 0.990 | 198 | 2 | 4 | 96 |
| AN005561 | LASSO | 300 | 71 | 0.990 | 0.966 | 1.000 | 0.987 | 0.990 | 0.970 | 0.980 | 0.970 | 0.995 | 199 | 1 | 3 | 97 |
| AN005561 | SVM | 300 | 71 | 0.999 | 0.997 | 1.000 | 0.990 | 1.000 | 0.970 | 0.985 | 0.970 | 1.000 | 200 | 0 | 3 | 97 |
| AN005561 | RandomForest | 300 | 71 | 0.998 | 0.996 | 1.000 | 0.987 | 0.990 | 0.970 | 0.980 | 0.970 | 0.995 | 199 | 1 | 3 | 97 |
| AN005561 | XGBoost | 300 | 71 | 0.995 | 0.990 | 1.000 | 0.983 | 0.990 | 0.960 | 0.975 | 0.960 | 0.995 | 199 | 1 | 4 | 96 |
| AN005561 | LightGBM | 300 | 71 | 0.992 | 0.989 | 1.000 | 0.983 | 0.990 | 0.960 | 0.975 | 0.960 | 0.995 | 199 | 1 | 4 | 96 |
| AN005564 | LogisticRegression | 300 | 829 | 1.000 | 1.000 | 1.000 | 0.993 | 1.000 | 0.980 | 0.990 | 0.980 | 1.000 | 200 | 0 | 2 | 98 |
| AN005564 | LASSO | 300 | 829 | 0.998 | 0.998 | 1.000 | 0.987 | 0.971 | 0.990 | 0.980 | 0.990 | 0.985 | 197 | 3 | 1 | 99 |
| AN005564 | SVM | 300 | 829 | 1.000 | 0.999 | 1.000 | 0.993 | 1.000 | 0.980 | 0.990 | 0.980 | 1.000 | 200 | 0 | 2 | 98 |
| AN005564 | RandomForest | 300 | 829 | 0.999 | 0.998 | 1.000 | 0.987 | 0.990 | 0.970 | 0.980 | 0.970 | 0.995 | 199 | 1 | 3 | 97 |
| AN005564 | XGBoost | 300 | 829 | 0.999 | 0.998 | 1.000 | 0.987 | 0.971 | 0.990 | 0.980 | 0.990 | 0.985 | 197 | 3 | 1 | 99 |
| AN005564 | LightGBM | 300 | 829 | 0.998 | 0.998 | 1.000 | 0.983 | 0.980 | 0.970 | 0.975 | 0.970 | 0.990 | 198 | 2 | 3 | 97 |

## Sensitivity analyses

| analysis_id | variant | model | n_features | roc_auc | primary_roc_auc |
|---|---|---|---|---|---|
| AN005559 | sample median normalised | LogisticRegression | 103 | 0.972 | 0.978 |
| AN005559 | sample median normalised | XGBoost | 103 | 0.971 | 0.971 |
| AN005560 | sample median normalised | LogisticRegression | 98 | 0.987 | 0.987 |
| AN005560 | sample median normalised | XGBoost | 98 | 0.963 | 0.981 |
| AN005561 | sample median normalised | LogisticRegression | 71 | 0.996 | 0.997 |
| AN005561 | sample median normalised | XGBoost | 71 | 0.999 | 0.995 |
| AN005561 | without glucose (1 removed) | LogisticRegression | 70 | 0.996 | 0.997 |
| AN005561 | without glucose (1 removed) | XGBoost | 70 | 0.995 | 0.995 |
| AN005561 | without all sugars (12 removed) | LogisticRegression | 59 | 0.991 | 0.997 |
| AN005561 | without all sugars (12 removed) | XGBoost | 59 | 0.992 | 0.995 |
| AN005564 | sample median normalised | LogisticRegression | 829 | 0.999 | 1.000 |
| AN005564 | sample median normalised | XGBoost | 829 | 0.998 | 0.999 |

## PLS-DA

| analysis_id | nested_cv_auc | fixed_2comp_auc | permutation_p | n_permutations | null_auc_mean |
|---|---|---|---|---|---|
| AN005559 | 0.983 | 0.967 | 0.005 | 200 | 0.503 |
| AN005560 | 0.980 | 0.972 | 0.005 | 200 | 0.495 |
| AN005561 | 0.994 | 0.996 | 0.005 | 200 | 0.503 |
| AN005564 | 0.999 | 0.999 | 0.005 | 200 | 0.502 |

## Univariate results
878 of 1101 tested features have BH q < 0.05 (correction across all four case-control analyses together). This is a large fraction and could reflect real metabolic differences, unmeasured confounding or technical differences; the data cannot separate these.
Leaving out the excluded analyses: 158 of 272 features have q < 0.05.

### Largest effects among significant features (ranked by |rank-biserial|; excluded analyses omitted)

| analysis_id | feature | log2_fc_median | single_feature_auc | q_bh_all | lasso_selection_freq | category |
|---|---|---|---|---|---|---|
| AN005561 | D-Glucose | 1.114 | 0.986 | 9.28e-41 | 1.000 | diagnostic proxy (not a biomarker) |
| AN005561 | D-Mannose | 0.941 | 0.945 | 6.11e-35 | 0.280 | statistically significant only |
| AN005560 | FFA(21:0) | -2.349 | 0.067 | 2.09e-33 | 1.000 | exploratory candidate |
| AN005560 | FFA(24:1n9) | -0.723 | 0.093 | 8.37e-30 | 1.000 | exploratory candidate |
| AN005559 | S-Adenosylhomocysteine | 0.821 | 0.906 | 1.11e-29 | 1.000 | exploratory candidate |
| AN005560 | FFA(19:0) | -1.665 | 0.103 | 1.85e-28 | 1.000 | exploratory candidate |
| AN005561 | Fumaric acid | 2.278 | 0.893 | 5.75e-28 | 1.000 | exploratory candidate |
| AN005561 | 2-Hydroxybutyric acid | 0.847 | 0.891 | 1.14e-27 | 1.000 | exploratory candidate |
| AN005561 | (R)-3-Hydroxyisobutyric acid | 0.625 | 0.866 | 1.50e-24 | 0.480 | statistically significant only |
| AN005561 | D-Gluconic acid | 1.071 | 0.864 | 3.25e-24 | 0.240 | statistically significant only |
| AN005559 | Valine | 0.494 | 0.863 | 4.18e-24 | 1.000 | exploratory candidate |
| AN005560 | FFA(22:0) | -1.410 | 0.140 | 8.26e-24 | 0.640 | statistically significant only |
| AN005559 | Homo-L-Arg | 0.717 | 0.851 | 1.14e-22 | 0.880 | exploratory candidate |
| AN005559 | Cysteic acid | 1.033 | 0.832 | 1.74e-20 | 1.000 | exploratory candidate |
| AN005560 | FFA(22:3)-isomer-2 | 0.929 | 0.820 | 4.28e-19 | 0.200 | statistically significant only |
| AN005561 | Shikimic acid | -1.910 | 0.188 | 3.40e-18 | 0.720 | statistically significant only |
| AN005560 | FFA(22:1n9) | -0.892 | 0.189 | 4.45e-18 | 0.000 | statistically significant only |
| AN005561 | Ketoleucine | 0.496 | 0.808 | 8.96e-18 | 0.200 | statistically significant only |
| AN005560 | FFA(23:0) | -1.027 | 0.205 | 2.09e-16 | 0.040 | statistically significant only |
| AN005559 | Cystine | 0.604 | 0.791 | 5.39e-16 | 1.000 | exploratory candidate |
| AN005561 | Valeric acid | -0.996 | 0.213 | 1.32e-15 | 0.320 | statistically significant only |
| AN005559 | Aminoadipic acid | 0.535 | 0.785 | 2.26e-15 | 0.640 | statistically significant only |
| AN005560 | FFA(23:0)-isomer | -1.248 | 0.220 | 6.42e-15 | 0.200 | statistically significant only |
| AN005561 | 2-Hydroxyadipic acid | 0.396 | 0.779 | 8.51e-15 | 0.920 | exploratory candidate |
| AN005559 | Leucine | 0.320 | 0.778 | 1.04e-14 | 0.000 | statistically significant only |

### Previously reported metabolites (literature), as observed here

| feature | analysis_id | log2_fc_median | q_bh_all | direction_agrees_with_literature | note | previously_reported |
|---|---|---|---|---|---|---|
| 2-Hydroxybutyric acid | AN005561 | 0.847 | 1.14e-27 | yes |  | Gall WE et al. PLoS One 2010;5:e10883. doi:10.1371/journal.pone.0010883 |
| Valine | AN005559 | 0.494 | 4.18e-24 | yes |  | Wang TJ et al. Nat Med 2011;17:448-453. doi:10.1038/nm.2307 |
| Aminoadipic acid | AN005559 | 0.535 | 2.26e-15 | yes |  | Wang TJ et al. J Clin Invest 2013;123:4309-4317. doi:10.1172/JCI64801 |
| Leucine | AN005559 | 0.320 | 1.04e-14 | yes |  | Wang TJ et al. Nat Med 2011;17:448-453. doi:10.1038/nm.2307 |
| Isoleucine | AN005559 | 0.358 | 4.71e-11 | yes |  | Wang TJ et al. Nat Med 2011;17:448-453. doi:10.1038/nm.2307 |
| Phenylalanine | AN005559 | 0.204 | 1.64e-10 | yes |  | Wang TJ et al. Nat Med 2011;17:448-453. doi:10.1038/nm.2307 |
| LysoPC (18:2) | AN005564 | -0.297 | 1.14e-09 | yes | excluded (technical confound) | Floegel A et al. Diabetes 2013;62:639-648. doi:10.2337/db12-0495 |
| Tyrosine | AN005559 | 0.147 | 3.75e-06 | yes |  | Wang TJ et al. Nat Med 2011;17:448-453. doi:10.1038/nm.2307 |

No metabolite in this project is an **independently validated** biomarker.

## Explainability (SHAP)
Out-of-fold TreeExplainer values for XGBoost with fixed settings. They describe what the model used, not causes. Correlated metabolites share or swap credit.

| analysis_id | mean_spearman_between_folds | mean_top10_jaccard |
|---|---|---|
| AN005559 | 0.657 | 0.643 |
| AN005560 | 0.691 | 0.574 |
| AN005561 | 0.663 | 0.675 |
| AN005564 | 0.324 | 0.516 |

## Pathway analysis (KEGG over-representation)
Background: the measured compounds that could be mapped to KEGG, from the three small-molecule case-control analyses. Significant input: q < 0.05 and |rank-biserial| >= 0.3. Targeted panels were chosen by the investigators, so enrichment is relative to the panel only.

| pathway | measured_in_pathway | significant_in_pathway | expected | p_value | q_bh |
|---|---|---|---|---|---|
| Butanoate metabolism | 7 | 6 | 2.263 | 0.005 | 0.127 |
| 2-Oxocarboxylic acid metabolism | 13 | 9 | 4.203 | 0.005 | 0.127 |
| Biosynthesis of amino acids | 18 | 11 | 5.820 | 0.007 | 0.127 |
| HIF-1 signaling pathway | 4 | 4 | 1.293 | 0.010 | 0.127 |
| Lipoic acid metabolism | 4 | 4 | 1.293 | 0.010 | 0.127 |
| Glucagon signaling pathway | 8 | 6 | 2.586 | 0.014 | 0.150 |
| Insulin resistance | 3 | 3 | 0.970 | 0.032 | 0.210 |
| Diabetic cardiomyopathy | 3 | 3 | 0.970 | 0.032 | 0.210 |
| Alanine, aspartate and glutamate metabolism | 7 | 5 | 2.263 | 0.036 | 0.210 |
| Valine, leucine and isoleucine biosynthesis | 5 | 4 | 1.617 | 0.038 | 0.210 |

Pathways with q < 0.05: **0**.

### Lipid classes (AN005564: excluded from biological interpretation)

Shown for completeness of the technical record only.

| lipid_class | n_species | n_significant_medium_effect | n_higher_in_T2DM | median_log2_fc | fisher_p | q_bh |
|---|---|---|---|---|---|---|
| TAG | 407 | 382 | 17 | -5.014 | 6.56e-43 | 1.12e-41 |
| PE | 107 | 28 | 39 | -0.122 | 2.89e-28 | 2.46e-27 |
| LysoPE | 21 | 1 | 7 | -0.063 | 2.74e-11 | 1.55e-10 |
| LysoPC | 31 | 11 | 3 | -0.246 | 7.37e-06 | 3.13e-05 |
| CE | 16 | 16 | 0 | -2.467 | 0.009 | 0.031 |
| DCER | 6 | 3 | 2 | -0.271 | 0.196 | 0.425 |
| PG | 6 | 3 | 5 | 0.279 | 0.196 | 0.425 |
| PC | 20 | 12 | 5 | -1.751 | 0.200 | 0.425 |
| CER | 23 | 14 | 9 | -0.224 | 0.229 | 0.433 |
| PI | 9 | 5 | 3 | -0.500 | 0.257 | 0.438 |
| HCER | 10 | 9 | 0 | -1.059 | 0.305 | 0.456 |
| LCER | 5 | 5 | 0 | -1.711 | 0.332 | 0.456 |
| DAG | 56 | 38 | 48 | 0.604 | 0.349 | 0.456 |
| LysoPC-O | 5 | 3 | 1 | -0.264 | 0.613 | 0.745 |
| FFA | 31 | 22 | 30 | 0.937 | 0.836 | 0.948 |
| PS | 7 | 5 | 1 | -0.542 | 1.000 | 1.000 |
| SM | 55 | 41 | 50 | 0.437 | 1.000 | 1.000 |

## Comparison with the earlier MetaBol analysis
Earlier 'strong candidates': 22. Found here: 22; same direction: 22; q < 0.05 here: 22; 'exploratory candidate' here: 12. Both use the same samples, so agreement is a consistency check and **not** replication.
The earlier held-out AUC of 1.000 (merged AN005559-61) is in line with the internal estimates above; its preprocessing scripts are missing, so it could not be re-run.

## ST000816 (M4, plasma, DKD progression): secondary exploratory run
Read-only use of the existing clean matrix. The original M4 results are unchanged and remain the primary record. LOOCV with fixed hyperparameters; permutation p-values are not corrected for trying six models and two scalings.

| model | preprocessing | roc_auc | auc_ci_low | auc_ci_high | sensitivity | specificity | permutation_p |
|---|---|---|---|---|---|---|---|
| LogisticRegression | raw | 0.460 | 0.190 | 0.745 | 0.400 | 0.400 | 0.475 |
| LogisticRegression | log10 | 0.410 | 0.151 | 0.698 | 0.300 | 0.400 | 0.590 |
| LASSO | raw | 0.420 | 0.176 | 0.714 | 0.500 | 0.500 | 0.642 |
| LASSO | log10 | 0.440 | 0.188 | 0.733 | 0.500 | 0.600 | 0.586 |
| SVM | raw | 0.420 | 0.160 | 0.707 | 0.400 | 0.500 | 0.428 |
| SVM | log10 | 0.260 | 0.061 | 0.525 | 0.400 | 0.200 | 0.742 |
| RandomForest | raw | 0.345 | 0.110 | 0.616 | 0.500 | 0.400 | 0.713 |
| RandomForest | log10 | 0.325 | 0.100 | 0.604 | 0.400 | 0.400 | 0.752 |
| XGBoost | raw | 0.270 | 0.044 | 0.535 | 0.200 | 0.300 | 0.782 |
| XGBoost | log10 | 0.270 | 0.044 | 0.535 | 0.200 | 0.300 | 0.782 |
| LightGBM | raw | 0.150 | 0.000 | 0.375 | 0.100 | 0.300 | 0.921 |
| LightGBM | log10 | 0.150 | 0.000 | 0.357 | 0.000 | 0.400 | 0.921 |

## Permutation tests
Logistic regression with fixed settings; labels shuffled and the whole cross-validation repeated.

| analysis_id | model | observed_auc | null_auc_mean | null_auc_max | n_permutations | permutation_p |
|---|---|---|---|---|---|---|
| AN005559 | LogisticRegression | 0.977 | 0.499 | 0.606 | 200 | 0.005 |
| AN005560 | LogisticRegression | 0.987 | 0.501 | 0.614 | 200 | 0.005 |
| AN005561 | LogisticRegression | 0.998 | 0.498 | 0.646 | 200 | 0.005 |
| AN005564 | LogisticRegression | 1.000 | 0.501 | 0.649 | 200 | 0.005 |

## Calibration
Brier score of out-of-fold probabilities. Class weighting shifts probabilities towards 0.5, so they are not usable as risk estimates without recalibration on a representative cohort.

| analysis_id | model | brier_score |
|---|---|---|
| AN005559 | LogisticRegression | 0.043 |
| AN005559 | LASSO | 0.042 |
| AN005559 | RandomForest | 0.080 |
| AN005559 | XGBoost | 0.045 |
| AN005559 | LightGBM | 0.043 |
| AN005560 | LogisticRegression | 0.039 |
| AN005560 | LASSO | 0.041 |
| AN005560 | RandomForest | 0.067 |
| AN005560 | XGBoost | 0.041 |
| AN005560 | LightGBM | 0.042 |
| AN005561 | LogisticRegression | 0.019 |
| AN005561 | LASSO | 0.014 |
| AN005561 | RandomForest | 0.030 |
| AN005561 | XGBoost | 0.015 |
| AN005561 | LightGBM | 0.016 |
| AN005564 | LogisticRegression | 0.009 |
| AN005564 | LASSO | 0.010 |
| AN005564 | RandomForest | 0.014 |
| AN005564 | XGBoost | 0.010 |
| AN005564 | LightGBM | 0.013 |

## Correlation structure
Spearman, after centring each group. Highly correlated features share model credit; correlation is not causation.

| analysis_id | pairs_abs_rho_ge_0.9 |
|---|---|
| AN005559 | 1 |
| AN005560 | 5 |
| AN005561 | 1 |
| AN005562 | 4 |
| AN005563 | 33 |
| AN005564 | 186 |

## Batch assessment
No batch or run-order field is deposited. Sample number is only a weak stand-in for processing order; a non-zero correlation is a reason to ask the authors for run order.

| analysis_id | group | n | median_log10_abundance | corr_sample_number_vs_abundance | batch_field | run_order_field |
|---|---|---|---|---|---|---|
| AN005559 | Healthy Control | 200 | 2.369 | -0.177 | none deposited | none deposited |
| AN005559 | T2DM | 100 | 2.423 | 0.120 | none deposited | none deposited |
| AN005560 | Healthy Control | 200 | 1.660 | -0.097 | none deposited | none deposited |
| AN005560 | T2DM | 100 | 1.630 | 0.460 | none deposited | none deposited |
| AN005561 | Healthy Control | 200 | 2.225 | 0.273 | none deposited | none deposited |
| AN005561 | T2DM | 100 | 2.294 | 0.015 | none deposited | none deposited |
| AN005562 | T2DM | 100 | 1.086 | 0.034 | none deposited | none deposited |
| AN005563 | T2DM | 100 | 1.971 | -0.115 | none deposited | none deposited |
| AN005564 | Healthy Control | 200 | -0.466 | 0.450 | none deposited | none deposited |
| AN005564 | T2DM | 100 | -1.214 | 0.550 | none deposited | none deposited |

## EXPLORATORY heart-tissue analysis: diabetic ischaemic cardiomyopathy
ST003274 (metabolites) and ST003275 (lipids). Primary contrast: diabetic vs non-diabetic ischaemic cardiomyopathy. End-stage tissue, so it says nothing about early detection or blood biomarkers. The sexes are unbalanced, so a male-only analysis is shown too.

| analysis_id | contrast | group | male | female | analysis_label |
|---|---|---|---|---|---|
| AN005362 | diabetes_within_ICM | case | 13 | 1 | exploratory heart-tissue analysis |
| AN005362 | diabetes_within_ICM | control | 9 | 7 | exploratory heart-tissue analysis |
| AN005362 | diabetic_ICM_vs_donor | case | 13 | 1 | exploratory heart-tissue analysis |
| AN005362 | diabetic_ICM_vs_donor | control | 10 | 9 | exploratory heart-tissue analysis |

| contrast | sex_subset | features | nominal_p | q_lt_0_05 |
|---|---|---|---|---|
| diabetes_within_ICM | all | 454 | 34 | 0 |
| diabetes_within_ICM | male only | 449 | 79 | 0 |
| diabetic_ICM_vs_donor | all | 453 | 76 | 20 |
| diabetic_ICM_vs_donor | male only | 446 | 63 | 1 |

| dataset | model | n_samples | roc_auc | auc_ci_low | auc_ci_high | sensitivity | specificity | permutation_p | n_permutations |
|---|---|---|---|---|---|---|---|---|---|
| ST003274 | LogisticRegression | 30 | 0.491 | 0.278 | 0.711 | 0.429 | 0.688 | 0.445 | 1000 |
| ST003274 | LASSO | 30 | 0.625 | 0.421 | 0.833 | 0.500 | 0.812 | 0.256 | 1000 |
| ST003274 | SVM | 30 | 0.549 | 0.340 | 0.755 | 0.429 | 0.750 | 0.158 | 1000 |
| ST003274 | RandomForest | 30 | 0.480 | 0.282 | 0.705 | 0.571 | 0.625 | 0.455 | 100 |
| ST003274 | XGBoost | 30 | 0.362 | 0.161 | 0.573 | 0.500 | 0.312 | 0.653 | 100 |
| ST003274 | LightGBM | 30 | 0.415 | 0.208 | 0.636 | 0.429 | 0.438 | 0.604 | 100 |
| ST003275 | LogisticRegression | 30 | 0.723 | 0.524 | 0.899 | 0.643 | 0.750 | 0.047 | 1000 |
| ST003275 | LASSO | 30 | 0.527 | 0.307 | 0.741 | 0.429 | 0.625 | 0.426 | 1000 |
| ST003275 | SVM | 30 | 0.683 | 0.473 | 0.871 | 0.643 | 0.562 | 0.061 | 1000 |
| ST003275 | RandomForest | 30 | 0.656 | 0.435 | 0.862 | 0.571 | 0.750 | 0.069 | 100 |
| ST003275 | XGBoost | 30 | 0.701 | 0.507 | 0.888 | 0.571 | 0.750 | 0.050 | 100 |
| ST003275 | LightGBM | 30 | 0.487 | 0.259 | 0.719 | 0.571 | 0.500 | 0.426 | 100 |

Ten smallest p-values, primary contrast (q values show what survives correction). `n_control` and `n_case` count the hearts with a measured value: lipids have many missing cells, and an extreme AUC based on a handful of values is not informative.

| analysis_id | feature | n_control | n_case | log2_fc_median | single_feature_auc | p_value | q_bh |
|---|---|---|---|---|---|---|---|
| AN005361 | Oxidized glutathione | 16 | 14 | 0.031 | 0.799 | 0.006 | 0.504 |
| AN005361 | Lactate | 16 | 14 | 0.014 | 0.795 | 0.006 | 0.504 |
| AN005362 | DG(18:0_18:1)+NH4 | 16 | 13 | -0.229 | 0.202 | 0.007 | 0.504 |
| AN005363 | PE(18:0_18:1)-H | 16 | 14 | 0.184 | 0.786 | 0.008 | 0.504 |
| AN005362 | DG(18:1_18:2)+NH4 | 16 | 14 | -0.140 | 0.237 | 0.015 | 0.504 |
| AN005362 | Cer(d18:1_18:0)+HCOO | 7 | 3 | 2.147 | 1.000 | 0.017 | 0.504 |
| AN005361 | Oxaloacetate | 16 | 14 | -0.039 | 0.246 | 0.019 | 0.504 |
| AN005363 | PE(18:0_22:4)-H | 16 | 14 | 0.305 | 0.754 | 0.019 | 0.504 |
| AN005363 | PI(16:0_18:2)-H | 16 | 14 | -0.462 | 0.246 | 0.019 | 0.504 |
| AN005362 | LPC(16:1)+H | 16 | 14 | -0.323 | 0.250 | 0.021 | 0.504 |

### Heart-tissue result validation
63 checks passed, 5 scientific caveats, 0 failures (`DCD_RESULT_VALIDATION.csv`). Permutation p-values in the table above are not corrected for trying several models.

| area | check | result | detail |
|---|---|---|---|
| differential | diabetes_within_ICM (all): any feature survives correction | FLAG | 0 of 454, smallest q 0.504 |
| differential | diabetes_within_ICM (male only): any feature survives correction | FLAG | 0 of 449, smallest q 0.232 |
| permutation | a model stays below 0.05 after correcting for all heart-tissue models | FLAG | smallest p 0.047 (ST003275 LogisticRegression), q 0.208 over 12 models |
| confounding | sexes are balanced between groups | FLAG | case: 13 M / 1 F; control: 9 M / 7 F |
| scope | results apply to blood-based or early detection | FLAG | end-stage myocardial tissue only; no blood samples analysed |

### Heart tissue is not a blood test
These are differences in diseased myocardium between patients who already had end-stage ischaemic cardiomyopathy. They are **not** blood-based diabetic cardiovascular biomarkers, cannot be used to detect or predict disease, and have not been shown to appear in serum or plasma. **Blood-based diabetic cardiovascular biomarker work is blocked:** no suitable per-sample blood dataset is available in this project.

## Result validation (ST003390 and M4)
39 checks passed, 8 scientific caveats, 0 failures (`RESULT_VALIDATION.csv`). Leakage was tested by corrupting held-out rows and confirming that the fitted model did not change (AN005561, one fold, all six models). Passing means the numbers are internally consistent, not that they are biologically or clinically valid.

Caveats:

| area | check | result | detail |
|---|---|---|---|
| leakage | subject identifiers available to rule out repeated subjects | FLAG | not deposited; independence of samples is assumed |
| shap | AN005564: feature ranking stable between folds (Spearman >= 0.5) | FLAG | 0.32 |
| pathways | each KEGG compound is mapped from one feature name | FLAG | 1-Methylhistidine=C01152; 3-Methylhistidine=C01152 |
| pathways | all mappings are exact-name matches | FLAG | 19 of 134 use an alias or an L-/D- prefix; not manually curated |
| pathways | at least one pathway is significant (q < 0.05) | FLAG | smallest q 0.127 |
| confounding | AN005561: overall abundance does not separate the groups | FLAG | AUC of sample median abundance 0.747 |
| confounding | AN005564: overall abundance does not separate the groups | FLAG | AUC of sample median abundance 0.056 |
| M4 | any model beats chance (permutation p < 0.05) | FLAG | AUC 0.150 to 0.460; smallest p 0.428 |

## AN005564 (lipid panel): technical-confounding investigation

2026-12-14. Diagnostic analyses only; no primary result, feature set or measurement was changed.
Scripts: `investigate_an005564.py`, `investigate_an005564_blocks.py`.

### Verdict
**Unresolved. AN005564 is excluded from biological interpretation.** Its classification results remain in the model
tables as computed, but must be read with this qualification. No confirmed cause was established, and no batch effect
is claimed.

### Observed (in the deposited data and metadata)

#### 1. The triglyceride difference
- Median per-species log2 ratio (T2DM/control) over 407 TAG species: -5.01 (about 32-fold lower).
- Ratio of the per-sample TAG **totals** is smaller: log2 -1.55 (95% CI -2.02 to -1.10), about 3-fold.
  "30-fold" describes the typical species, not the total triglyceride signal.
- 65% of TAG values in T2DM lie within 3-fold of the smallest value reported for that species, against 4% in controls.
- Not every class moves the same way: PA, FFA and SM totals are higher in T2DM; CE, PC, ceramide classes and TAG are
  lower. A single dilution factor therefore does not describe the difference.

#### 2. Two T2DM populations (noticed in the plots, post hoc)
- 87 of 100 T2DM samples have a panel median far below controls (subset median 0.057 vs 0.342 uM).
- 13 are at control level (0.323 uM). Their sample numbers are all between 97 and 126; the low group spans 1-111.
- In AN005559, AN005560 and AN005561 the same two subsets have broadly similar median abundance.

#### 3. Disagreement between two methods on the same molecules and samples
- 24 free fatty acids were measured by both AN005564 and AN005560.
- The direction of the group difference agrees for 10 and disagrees for 14.
- Examples (log2 T2DM/control, AN005564 vs AN005560): FFA 24:0 9.00 vs -0.63; FFA 15:0 4.36 vs -0.07;
  FFA 12:0 4.01 vs -1.14.
- Per-sample correlation between the methods, within a group, is weak or negative (Spearman -0.43 to 0.55).

#### 4. Gaps and inconsistencies in the record
| Item | AN005559-61 | AN005564 |
|---|---|---|
| Units | ng/mL | uM |
| Ten-level calibration described | yes | not described (comment field is "-") |
| Isotope-labelled internal-standard correction | described | not described in the analysis record (project summary says it applies to all methods) |
| Run order, batch design, QC samples | not deposited | not deposited |

Within the AN005564 record: the solvent fields say ammonium formate but the chromatography summary says ammonium
acetate; the instrument name is "new"; the column is HSS C18 in the JSON and HSS T3 in the text export.

#### 5. Contribution to classification performance
Logistic regression, fixed C=1, 5x5 cross-validation, subject-bootstrap intervals. Full table: `AUC_DECOMPOSITION.csv`.

| Variant | AUC (95% CI) | Change from all features (95% CI) |
|---|---|---|
| All 829 features | 1.000 (0.999 to 1.000) | reference |
| One number per sample (median abundance) | 0.942 (0.908 to 0.972) | -0.058 (-0.092 to -0.028) |
| Within-sample ranks | 1.000 (0.999 to 1.000) | 0.000 (-0.000 to 0.000) |
| Triglycerides excluded | 1.000 (0.998 to 1.000) | -0.000 (-0.001 to 0.000) |
| Triglycerides only | 0.999 (0.996 to 1.000) | -0.001 (-0.003 to 0.000) |

- **Neither the rank transform nor excluding triglycerides changes performance.** The separation does not depend on
  per-sample scaling or on triglycerides; many lipid classes carry it on their own (for example 5 LCER species: 0.991).
- A single number with no lipid identity already reaches 0.94.
- AN005564 does not feed the other analyses' models, which were fitted separately (best AUC 0.985 to 0.999).

### Possible explanations (not testable with what is deposited)
- Cases and controls, or part of the cases, processed or acquired under different conditions.
- A quantification or calibration problem in the lipid method, with many low signals in most T2DM samples.
- A real difference between earlier and later enrolled patients, such as treatment before sampling. No per-sample
  clinical data exist to check this.

### Confirmed causes
None.

### What this does not establish about the other panels
AN005559-61 show no comparable global shift (AN005561 has a moderate one: sample-median AUC 0.75). That does not
clear them: without run order or batch records, confounding of group with processing cannot be excluded for any
panel. The fatty-acid panel alone separates the groups at AUC 0.99, which is itself unusually high.

### To resolve it, ask the study authors for
Injection order and batch of every sample; QC and blank injections; calibration curves and internal-standard responses
for the lipid method; limits of quantification and how values below them were filled; sampling and storage dates;
per-sample treatment status.

The published data descriptor (doi:10.1038/s41597-025-04652-2) could not be read by automated tools, so what it says
about any of these points is not covered here.

### Limits of these diagnostics
The bootstrap intervals reflect which subjects were sampled, not technical error. The two-population split and the
cut used to describe it were chosen after looking at the data.

## DKD: blocked
No additional DKD dataset is available in this project (`External_Datasets/DKD` is empty), and ST003390 records no kidney outcome. DKD work beyond the n=20 M4 study is **blocked**, not completed.

## Data still needed
- DKD: diabetic participants with eGFR, albuminuria (UACR) and follow-up, ideally at least 100 progression events, in a compatible platform, with a second cohort for validation.
- DCD: blood samples from diabetic participants before cardiovascular events, with follow-up and covariates. MTBLS14087 (T2DM with vs without acute coronary syndrome, serum, 38 vs 38) deposits raw spectra but no per-sample abundance table.
- All: batch, run-order and QC information and per-sample clinical variables.

## Multimodal analysis
Not performed: ST003390 deposits no per-sample clinical variables. Requesting them from the study authors would allow clinical-only, metabolomics-only and combined models to be compared.

## Objective status

| Objective | Status | Basis |
|---|---|---|
| 1. Profile T2DM and diabetic complications | Partial | T2DM vs control profiled; complications only in n=20 M4 |
| 2. AI/ML signatures | Partial | Signatures for T2DM status with internal validation only |
| 3. DKD and DCD biomarkers | Partial | DKD n=20 at chance; DCD small end-stage tissue study only |
| 4. Reusable pipeline | Completed for mwTab targeted data | Config-driven code with tests; other formats need a new parser |
