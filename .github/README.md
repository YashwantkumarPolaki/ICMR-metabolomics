# ICMR metabolomics pipeline

AI-driven metabolomics analysis of type 2 diabetes (T2DM), diabetic kidney disease (DKD) and diabetic
cardiomyopathy (DCD) data. **Research use only. Not a clinical or diagnostic tool.**

## Team
- Yashwant ([@YashwantkumarPolaki](https://github.com/YashwantkumarPolaki))
- Alekhya Korupolu ([@Alekhya848](https://github.com/Alekhya848))
- M Venkata Jayadeep ([@mvjayadeep16](https://github.com/mvjayadeep16))

## Status (15 December 2026)
- 37 of 37 feasible technical requirements are integrated (37 of 43 in scope, 86%). This measures software
  completion only.
- **Six requirements remain blocked:** V5 external validation, C4 early detection of DCD from blood, C5 adequately
  powered DKD cohort, A4 clinical-variable ML, A5 multimodal fusion, A6 untargeted raw LC-MS processing.
- 58 automated test cases passed on 15 December 2026 (`docs/final_20261215/junit_20261215.xml`). The file
  `outputs/reports/TEST_RESULTS.md` is the earlier 14 December summary (47 test functions).
- **The isolated end-to-end replay was not performed. End-to-end reproducibility is not verified.**
- **Clinical validation has not been completed, and there is no external validation.** All performance figures are
  internal cross-validation on single public studies.

## Contents
1. [Architecture](#architecture) 2. [Datasets](#datasets) 3. [Preprocessing and QC](#preprocessing-and-qc)
4. [Statistics and feature selection](#statistics-and-feature-selection) 5. [Models and evaluation](#models-and-evaluation)
6. [Results summary](#results-summary) 7. [Explainability and pathways](#explainability-and-pathways)
8. [AN005564 investigation](#an005564-investigation) 9. [Heart-tissue analysis](#heart-tissue-analysis)
10. [Scoring tool and dashboard](#scoring-tool-and-dashboard) 11. [Verification and tests](#verification-and-tests)
12. [Reproducibility and setup](#reproducibility-and-setup) 13. [Repository layout](#repository-layout)
14. [Blocked requirements and limitations](#blocked-requirements-and-limitations)

## Architecture
```
Data acquisition   src/ingestion/download.py, mwtab.py, generic.py
 -> Harmonisation  src/preprocessing/clean.py, qc.py            (flag, never delete)
 -> Feature sel.   src/feature_selection/, src/biomarkers/       (inside CV for any performance claim)
 -> Models         src/models/zoo.py                             (six sklearn-compatible pipelines)
 -> Evaluation     src/evaluation/nested_cv.py, metrics.py
 -> Explainability src/explainability/shap_analysis.py, src/pathways/kegg.py
 -> Risk scoring   predict.py                                    (research only)
 -> Dashboard      dashboard.py                                  (Streamlit; reads saved outputs, recomputes nothing)
```
| Entry point | Role |
|---|---|
| `run_all.py` | runs, one at a time: `run_pipeline`, `run_dcd`, `validate_results`, `validate_dcd`, `make_report`, pytest, `verify`, `finalize` |
| `run_pipeline.py` | ST003390 (24 models) and the ST000816 (M4) secondary run (12 models) |
| `run_dcd.py` | heart-tissue analysis (12 models) |
| `validate_results.py`, `validate_dcd.py` | recompute and check saved tables, models and permutation results |
| `verify.py`, `verify_checkpoints.py` | originals unchanged, refits match, models load, checkpoints intact |
| `investigate_an005564*.py` | AN005564 technical-confounding investigation |
| `make_report.py`, `finalize.py` | technical report; requirement tracker, test summary, implementation report |
| `predict.py`, `dashboard.py` | scoring tool and research dashboard |

Design choices: imputation, variance filter, log transform and scaling live inside each sklearn pipeline, so they
are fitted on training folds only (no leakage); hyperparameters are tuned by an inner CV; each analytical panel keeps
its own matrix, units and results; expensive steps are checkpointed in `data/cache/` (keyed by inputs and the SHA256
of the model code); one process by default with memory-floor checks (exit code 5 if free memory is too low); outputs
are copied to `outputs_backup/` before each run and original data is read only.

## Datasets
| Study | Matrix and method | Groups | Use |
|---|---|---|---|
| ST003390 | serum, **targeted** LC-MS, six panels AN005559-64 | 100 newly diagnosed T2DM, 200 healthy | four panels modelled; AN005562/63 deposit T2DM samples only |
| ST000816 (M4) | **plasma**, LC-MS lipidomics | 10 DKD progressors, 10 non-progressors (baseline) | exploratory, n = 20 |
| ST003274 / ST003275 | human left ventricle tissue, metabolites / lipids | ischaemic cardiomyopathy with (14) and without (16) diabetes, plus donors | exploratory tissue study |

Serum and plasma are never pooled; targeted and untargeted data are kept separate. ST003390 panels: AN005559 amino
acids and nucleosides, AN005560 bile acids and fatty acids, AN005561 organic acids and carbohydrates, AN005562
bacteria-derived metabolites, AN005563 acylcarnitines and lysophospholipids, AN005564 other lipids. No per-sample
age, sex, BMI, batch or run order is available for ST003390. Heart tissue: 13 men and 1 woman (with diabetes) versus
9 men and 7 women (without), so sex is imbalanced. Datasets are public Metabolomics Workbench deposits and are not
included in this repository (check each study's licence; ST003390 is listed as CC BY-NC-ND 4.0).

## Preprocessing and QC
Values are used as deposited. Non-numeric, non-finite and negative cells become missing and are counted. Extreme
values (robust z > 5 on the log scale) are flagged and kept. Inside each training fold: median imputation,
zero-variance filter, log10(x + 1e-6), standard scaling. Per-sample median normalisation is a sensitivity analysis
only, because targeted panels report absolute concentrations. Every exclusion is documented
(`outputs/reports/FINAL_TECHNICAL_REPORT.md`, `DATASET_VALIDATION_REPORT.csv`).

## Statistics and feature selection
Two-sided Mann-Whitney U per feature; Benjamini-Hochberg FDR across all tested features of a contrast; rank-biserial
correlation and log2 median ratio as effect sizes. PLS-DA with components chosen by inner CV, a label permutation
test and VIP scores (VIP from the full fit is descriptive). LASSO selection frequency across outer folds.
Configuration is in `config/pipeline.yaml` (seed 20260916, 2000 bootstrap resamples, 200 permutations for
ST003390, 1000 for linear and 100 for ensemble M4 models).

## Models and evaluation
Logistic regression, LASSO, SVM, random forest, XGBoost and LightGBM, with balanced class weights and small grids.
- ST003390: repeated nested stratified CV, 5 outer folds x 5 repeats, 3 inner folds.
- Small cohorts (n = 20 and n = 30): leave-one-out with fixed hyperparameters, plus a label permutation test.
- AUC intervals: bootstrap over subjects of out-of-fold scores; they ignore refitting variability.
- Calibration: Brier score and a quantile reliability curve of out-of-fold probabilities.
- Sensitivity analyses: alternative preprocessing, glucose and sugar removal, per-sample normalisation.
- Model probabilities are uncalibrated and must not be read as individual risk.

## Results summary
Best nested-CV AUC per panel (`outputs/tables/MODEL_COMPARISON.csv`; internal validation only):
| Panel | Model | n | Features | AUC |
|---|---|---|---|---|
| AN005559 | SVM | 300 | 103 | 0.985 |
| AN005560 | logistic regression | 300 | 98 | 0.987 |
| AN005561 | SVM | 300 | 71 | 0.999 |
| AN005564 | SVM | 300 | 829 | 1.000 (**excluded from interpretation**) |
| ST000816 (DKD, M4) | logistic regression | 20 | 556 | 0.46 (no model distinguishable from chance) |

Very high AUCs in newly diagnosed T2DM versus healthy controls come from one study, with no per-sample confounder data
and no external cohort. They do not show clinical performance. Other tables: biomarker ranking, PLS-DA, permutation
tests, calibration, sensitivity analyses, batch assessment (`outputs/tables/`).

## Explainability and pathways
- **SHAP:** out-of-fold TreeExplainer on XGBoost, computed only where the lower AUC bound is at least 0.70, with
  fold-to-fold rank agreement (`SHAP_STABILITY.csv`). Additivity and recomputation are checked. SHAP describes the
  model, not biology, and is unstable for AN005564.
- **Pathways:** KEGG over-representation with the mapped measured panel as background (`PATHWAY_ANALYSIS.csv`).
  **No pathway is significant after multiple-testing correction**; mappings are not manually curated.

## AN005564 investigation
The "other lipids" panel separates the groups almost perfectly but shows a large, broad shift in most lipid species,
which points to a technical confound. Tests: shift by panel and lipid class, free-fatty-acid cross-method check,
effect sizes, AUC decomposition, sample-level medians and block structure. **The cause remains unresolved, so the
panel is excluded from biological interpretation**
(`outputs/investigations/AN005564/REPORT.md`). 11 dedicated test cases (`tests/test_investigation.py`) show that its
numbers reproduce, not what caused the discrepancy.

## Heart-tissue analysis
ST003274/ST003275 are end-stage ischaemic cardiomyopathy **tissue**, not blood. They are **not** blood-based diabetic
cardiovascular biomarkers. 12 leave-one-out models (AUC 0.36-0.72). Diabetes within ischaemic cardiomyopathy: 0 of 454
features at q < 0.05. Versus donor: 20 of 453 features (1 of 446 in men only). Lipid results rest on many missing
cells. Validation record: `outputs/reports/DCD_RESULT_VALIDATION.csv` (63 pass, 5 flags, 0 fail; the flags are sex
imbalance and the no-blood scope).

## Scoring tool and dashboard
- `predict.py <model.joblib> <samples.csv>`: scores samples with a saved model, rejects input missing model features
  and adds a warning column for excluded analyses. Tested against every saved model and a hand-calculated logistic
  score. Research only; it cannot check units.
- `dashboard.py` (Streamlit): shows saved tables and figures, with warnings for AN005564 and for heart tissue. It
  recomputes nothing. It is a research display, not a diagnostic system.

## Verification and tests
- Tests (`tests/`): `test_pipeline.py`, `test_extensions.py`, `test_outputs.py`, `test_investigation.py`,
  `conftest.py`. 58 cases passed on 15 December 2026.
- `validate_results.py`: 39 pass, 8 flags, 0 fail. `verify.py`: 6 of 6 checks passed on 14 December 2026 (130 original
  files unchanged, refits identical, 24 saved models load, 1101 of 1101 p/FDR values match).
- Version 1.0 archive and 719 baseline files were hash-checked on 15 December 2026
  (`releases/v1.0/MANIFEST.sha256`, `E2E_REPLAY/PRE_REPLAY.sha256`; the archive itself is not in this repository).
- Full report: `docs/FINAL_VERIFICATION_REPORT_20261215.md`.

## Reproducibility and setup
**Not verified end to end.** The isolated replay (`E2E_REPLAY/` scripts) was not performed, so a clean full run from
checkpoints and from scratch has not been compared with the archived outputs.
```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt     # exact versions: requirements-lock.txt
.venv\Scripts\python run_all.py --verify-remote             # everything, one step at a time
.venv\Scripts\streamlit run dashboard.py
```
Python 3.13; numpy 2.5.5, pandas 3.1.2, scikit-learn 1.10.0, xgboost 3.4.1, lightgbm 4.7.0, shap 0.54.1,
streamlit 1.68.0. A full run takes well over an hour in one process. Datasets, saved models, checkpoints and KEGG
reference files are **not** in the repository, so tests that need them fail until the data are re-downloaded
(`src/ingestion`; Metabolomics Workbench `.../rest/study/analysis_id/<AN>/mwtab/json`) and the pipeline is run again.
Do not edit `zoo.py`, `nested_cv.py`, `plsda.py` or `shap_analysis.py` if you want existing checkpoints to stay valid.

## Repository layout
| Path | Contents |
|---|---|
| `src/` | ingestion, preprocessing, feature selection, models, evaluation, explainability, pathways, reporting |
| `tests/` | automated tests |
| `config/` | `pipeline.yaml`, `requirements_tracker.yaml`, `literature.yaml` |
| `docs/` | architecture, methods, implementation notes, closure plan, Version 2 roadmap, final verification report, final tracker |
| `outputs/tables`, `figures`, `reports`, `investigations` | aggregate results (per-sample files excluded) |
| `releases/` | archive and comparison scripts, Version 1.0 hash manifest |
| `PROJECT_STATUS.md` | short status summary |

## Blocked requirements and limitations
- **Blocked:** V5 external validation on an independent cohort; C4 early detection of DCD from blood (no public
  per-sample blood dataset found); C5 adequately powered DKD cohort; A4 clinical-variable ML (no per-sample clinical
  variables); A5 multimodal fusion (no dataset has two usable modalities per subject); A6 untargeted raw LC-MS
  processing.
- **Not validated scientifically:** every AUC, biomarker list and SHAP ranking is from one study each.
- AN005564 is excluded; DKD (n = 20) shows no signal above chance; heart-tissue findings are exploratory with
  unbalanced sexes; group differences in ST003390 may include confounding.
- Plan for the blocked items: `docs/V2_ROADMAP.md`.
