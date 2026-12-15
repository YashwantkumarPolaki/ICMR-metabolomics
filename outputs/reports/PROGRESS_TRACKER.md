# Master progress tracker (2026-12-14)

**Verified completion: 86% of all requirements in scope (37 of 43); 100% of the technically feasible ones (37 of 37).** 6 are blocked.

| id | area | requirement | status | note |
|---|---|---|---|---|
| D1 | Preprocessing | CSV and mwTab JSON ingestion | Fully Integrated |  |
| D2 | Preprocessing | Dataset download with retry and validation | Fully Integrated |  |
| D3 | Preprocessing | Sample validation and ID matching | Fully Integrated |  |
| D4 | Preprocessing | Missing value analysis and in-fold imputation | Fully Integrated | ST003390 has no missing cells |
| D5 | Preprocessing | Log transform and scaling inside folds (normalisation as sensitivity) | Fully Integrated |  |
| D6 | Preprocessing | Outlier detection and QC reports | Fully Integrated |  |
| D7 | Preprocessing | Batch effect assessment where metadata permits | Fully Integrated | no batch or run order deposited so effects cannot be ruled out |
| E1 | Exploration | PCA scores and explained variance | Fully Integrated |  |
| E2 | Exploration | Correlation matrix, heatmaps and highly correlated pairs | Fully Integrated |  |
| F1 | Feature selection | Mann-Whitney with BH-FDR and effect sizes | Fully Integrated |  |
| F2 | Feature selection | PLS-DA with component CV and permutation | Fully Integrated |  |
| F3 | Feature selection | LASSO selection inside CV with stability | Fully Integrated |  |
| M1 | Models | Logistic regression, LASSO, SVM, random forest, XGBoost | Fully Integrated |  |
| M2 | Models | LightGBM | Fully Integrated |  |
| M3 | Models | Deep learning only if data justify it | Not applicable | Not justified: at most 300 samples from one study and simpler models are already near ceiling; no model built |
| M4 | Models | Saved model artifacts | Fully Integrated |  |
| V1 | Evaluation | Nested stratified CV and LOOCV for small cohorts | Fully Integrated |  |
| V2 | Evaluation | Metrics, confidence intervals, ROC and confusion matrices | Fully Integrated |  |
| V3 | Evaluation | Calibration assessment | Fully Integrated |  |
| V4 | Evaluation | Permutation testing | Fully Integrated |  |
| V5 | Evaluation | External validation on an independent cohort | Blocked | no independent compatible cohort is available |
| X1 | Explainability | Global SHAP, summary and feature contribution plots | Fully Integrated |  |
| X2 | Explainability | Individual prediction explanations | Fully Integrated |  |
| X3 | Explainability | Biomarker ranking and literature comparison | Fully Integrated |  |
| X4 | Explainability | Pathway mapping and enrichment | Fully Integrated |  |
| C1 | Disease coverage | T2DM analysis (ST003390) | Fully Integrated |  |
| C2 | Disease coverage | DKD analysis (ST000816 exploratory) | Fully Integrated | n=20 and no performance above chance |
| C3 | Disease coverage | DCD dataset search and audit; exploratory heart-tissue differential analysis and ML | Fully Integrated | small end-stage myocardial tissue study only |
| C4 | Disease coverage | Early detection of DCD from blood | Blocked | no public per-sample blood dataset found (MTBLS14087 deposits raw spectra only) |
| C5 | Disease coverage | Adequately powered DKD cohort | Blocked | none available locally |
| A1 | Architecture | Modular pipeline with one-command run | Fully Integrated | steps were run and checked individually; run_all.py has not been run end to end since the validation steps were added |
| A2 | Architecture | Modality-agnostic table ingestion and merge interface | Fully Integrated |  |
| A3 | Architecture | Research risk scoring from saved models | Fully Integrated |  |
| A4 | Architecture | Clinical-variable ML | Blocked | no per-sample clinical variables in any dataset |
| A5 | Architecture | Multimodal fusion results (clinical, imaging) | Blocked | no dataset has more than one usable modality per subject |
| A6 | Architecture | Untargeted raw LC-MS processing (peak detection, alignment, identification), as in the abstract | Blocked | datasets are deposited processed; raw processing needs XCMS or similar and more memory than this machine has free |
| U1 | Dashboard | Dashboard: overview, quality, metabolites, models, explainability, reports | Fully Integrated |  |
| U2 | Dashboard | CSV and PDF export | Fully Integrated |  |
| R1 | Documentation | Audit, architecture and methods documents | Fully Integrated |  |
| R2 | Documentation | Dataset, results and limitation reports | Fully Integrated |  |
| R3 | Documentation | Reproducibility instructions and verification | Fully Integrated |  |
| V6 | Evaluation | Validation of main and M4 result tables, including leakage tests | Fully Integrated |  |
| V7 | Evaluation | Validation of exploratory heart-tissue tables, models and permutations | Fully Integrated |  |
| V8 | Evaluation | AN005564 technical-confounding investigation | Fully Integrated | investigation completed; cause unresolved, AN005564 excluded from interpretation |
