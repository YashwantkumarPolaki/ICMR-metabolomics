# ICMR pipeline: final verification report (15 December 2026)

Status: **technically verified except one step: the isolated end-to-end replay has NOT run** (blocker in section 10).
Nothing here is scientific or clinical validation.

## 1. Architecture and modules
Modular pipeline in `src/` (data loading, cleaning, models, nested CV, PLS-DA, SHAP, pathways, reporting) driven by
`run_pipeline.py`, `run_dcd.py`, `validate_results.py`, `validate_dcd.py`, `make_report.py`, `verify.py`, `finalize.py`,
`run_all.py`; `predict.py` (scoring), `dashboard.py`, `investigate_an005564*.py`. See `docs/IMPLEMENTATION_NOTES.md`.

## 2. Datasets and limitations
ST003390 serum targeted LC-MS (AN005559-64, one public study); ST000816 (M4) plasma lipidomics, n=20;
ST003274/ST003275 myocardial tissue (30 patients, 13M/1F vs 9M/7F in the two groups). No per-sample age, sex, BMI,
batch or run order for ST003390. Details: `outputs/reports/DATASET_METADATA_REPORT.md`.

## 3. Preprocessing and QC
Per-fold median impute, variance filter, log10(x+1e-6), standard scaling, all fitted inside folds. Exclusions are
documented in `outputs/reports/FINAL_TECHNICAL_REPORT.md`.

## 4. Statistics and ML
Repeated nested stratified 5x5 CV, LOOCV for small cohorts, permutation tests, BH-FDR, PLS-DA/VIP. 24 ST003390
models and 12 M4 secondary models, plus 12 heart-tissue LOOCV models.

## 5. Evaluation and validation limits
Internal cross-validation only. No independent cohort. Probabilities uncalibrated. DKD (n=20): no model
distinguishable from chance. Heart tissue: AUC 0.36-0.72; 0 of 454 features at q<0.05 in diabetes within ICM.

## 6. SHAP
Out-of-fold TreeExplainer; additivity and recomputation checked. Describes the model, not biology; unstable for AN005564.

## 7. Pathways
KEGG over-representation: no pathway significant after multiple-testing correction; mappings not manually curated.

## 8. Dashboard and scoring tool
Research display only. Dashboard tables compared with source files and the app rendered (tests). Scoring output
compared with every saved model and a hand-calculated logistic score (tests). Not a diagnostic system.

## 9. AN005564
Excluded from biological interpretation; cause of the anomaly unresolved. 11 dedicated test cases pass
(`tests/test_investigation.py`). Report: `outputs/investigations/AN005564/REPORT.md`.

## 10. Reproducibility and replay
**Replay status: not run.** The preflight on 15 Dec 2026 found:
- free RAM 3.55 GB (needs 2.0), **free commit 2.28 GB by performance counter (needs 3.0)**; the launcher's own
  reading was 2.87 GB earlier. Both are below the threshold, so the launcher correctly refused. The threshold was not lowered.
- Windows reports one page file (C:, 6 GB allocated) and a commit limit of 21.25 GB, down from ~27.6 GB noted
  earlier. I did not change Windows settings; the cause is not established.
- Largest commit users are Edge and VS Code (about 1.3 and 1.3 GB private); none were closed.
- No replay log exists and no replay process ran. Replay isolation was checked by reading: `ROOT` is derived from the
  file location and `config/pipeline.yaml` uses `../External_Datasets` and `../M4_ST000816`, which resolve inside `E2E_REPLAY`.
- Compare step (`E2E_REPLAY/compare_replay.py`) reads v1.0 from the zip. Not executed, so no output comparison exists.
Earlier non-replay reproducibility evidence (before today): `VERIFICATION.csv` 6/6 PASS (130 originals unchanged,
three refits identical, 24 models load, 1101/1101 p/FDR match).

## 11. Automated tests (run today, 15 Dec 2026)
`pytest tests/test_investigation.py tests/test_extensions.py tests/test_outputs.py tests/test_pipeline.py`:
**58 passed in 133 s**, results in `docs/final_20261215/junit_20261215.xml`. Investigation tests were run first,
as the memory guard needs at least 1.0 GB free commit.

## 12. Blocked requirements (6 of 43)
V5 external validation on an independent cohort; C4 early detection of DCD from blood; C5 adequately powered DKD
cohort; A4 clinical-variable ML; A5 multimodal fusion; A6 untargeted raw LC-MS processing. Each lacks data or
resources that are not available. Plan: `docs/V2_ROADMAP.md`.

## 13. Scientific limitations and future work
See `docs/IMPLEMENTATION_NOTES.md` ("Scientifically unvalidated") and `docs/V2_ROADMAP.md`. Heart-tissue findings are
not blood biomarkers.

## 14. Integrity (checked 15 Dec 2026, after the test run)
- v1.0 zip SHA256 `8f86a222...a0912` matches the recorded value.
- All 719 live files match `E2E_REPLAY/PRE_REPLAY.sha256` (exit 0).
- No live outputs, checkpoints or source data were modified today; the v1.0 archive was not touched.

## Completion
Technical: 37 of 37 feasible requirements (tracker); 37 of 43 in scope (86%). Replay verification outstanding.
Scientific and clinical validation: not met.
