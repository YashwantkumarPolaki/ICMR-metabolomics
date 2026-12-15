# ICMR final implementation report (2026-12-14)

Research software prototype. Not clinically validated.

**Verified completion: 86% of all requirements in scope (37 of 43); 100% of the technically feasible ones (37 of 37).** 6 are blocked.

## Technical, scientific and clinical status

| Level | Question | State |
|---|---|---|
| Technical completion | Does the code run, pass its tests and give recomputable numbers? | The tracker above measures this, and only this |
| Scientific validation | Would the findings hold in other people, another laboratory, another time? | **Not met**: no independent cohort |
| Clinical validation | Does using it improve a decision or outcome for patients? | **Not started** |

The AN005564 investigation is technically complete and covered by 11 automated test cases
(`tests/test_investigation.py`). Its scientific conclusion is still **unresolved**: the tests show that its
numbers reproduce, not what caused the discrepancy.

## Component status in plain terms

"Verified" means the software did what it claims and the numbers can be recomputed. It does not mean a finding
is true in patients.

| Component | Executed | Verified how | Scientific standing |
|---|---|---|---|
| ST003390 serum pipeline (four case-control panels) | yes | `RESULT_VALIDATION.csv`, `VERIFICATION.csv`, tests | internal cross-validation only; **not externally validated** |
| AN005564 lipid panel | yes | same, plus investigation | **excluded from interpretation**: technical confound unresolved |
| ST000816 (M4) plasma, DKD progression | yes | `RESULT_VALIDATION.csv` | n=20; no model distinguishable from chance |
| ST003274 / ST003275 heart tissue | yes | `DCD_RESULT_VALIDATION.csv` | **exploratory**; end-stage tissue; nothing survives correction in the primary contrast |
| SHAP explanations | yes | additivity and recomputation checks | describe the model, not biology; unstable for AN005564 |
| KEGG pathway analysis | yes | p and q recomputed | **no pathway significant**; mappings not manually curated |
| Scoring tool (`predict.py`) | yes | compared with saved models and a hand calculation | research only; uncalibrated; cannot check input units |
| Dashboard (`dashboard.py`) | yes | tables compared with source files; server health check | research display, not a diagnostic system |

No metabolite, pathway or model in this project is independently validated, and nothing here supports clinical use.

## Scientifically unvalidated
The completion figure above counts software requirements with working code, outputs and passing tests. It says
nothing about whether any result is true.

- Every AUC, biomarker list and SHAP ranking: one study each, no external cohort.
- ST003390 group differences may include confounding: no per-sample age, sex, BMI, batch or run order.
- AN005564: excluded; the cause of the discrepancy is not confirmed.
- DKD: no signal above chance in 20 patients; larger-cohort work is blocked.
- Heart tissue: 30 patients, unbalanced sexes; no result survives correction in the primary contrast.
- Model probabilities are uncalibrated and must not be read as individual risk.

## Heart tissue versus blood
The only cardiovascular data analysed are myocardial tissue from patients with end-stage ischaemic
cardiomyopathy. They are **not** blood-based diabetic cardiovascular biomarkers. Blood-based and early-detection
work for diabetic cardiovascular disease is **blocked** for lack of a suitable dataset.

## Already present before this work
The ST000816 (M4) exploratory analysis and report, the separate ST003390 differential analysis, the extraction
scripts and the `MetaBol` pilot. These were read and compared, not modified (`ICMR_PROJECT_AUDIT.md`;
file hashes in `VERIFICATION.csv`).

## Added by this work
The modular pipeline (`src/`, `run_pipeline.py`, `run_dcd.py`, `make_report.py`), saved models, `predict.py`,
`dashboard.py`, `validate_results.py`, `validate_dcd.py`, `investigate_an005564*.py`, `verify.py`, `finalize.py`,
tests and documentation.

## Error log
| What happened | Effect | Resolution |
|---|---|---|
| First full run: parallel workers killed for lack of memory | run stopped | one process |
| Second run stopped when the session closed | unsaved results lost | every stage checkpointed |
| Memory error at the sensitivity stage (commit limit) | run stopped | memory floors added; page file on D:; resumed from checkpoints |
| Resume refused at 0.79 GB free commit | run did not start | intended behaviour; started after restart |
| First result validation reported SHAP additivity failures | false alarm in the check, not in the pipeline | check fixed; first output kept as `RESULT_VALIDATION_first_run_check_bug.csv` |
| A tracker edit command hung waiting for input | no file changed | process stopped; edit redone |

## Where things are
| Output | Location |
|---|---|
| Technical report | `outputs/reports/FINAL_TECHNICAL_REPORT.md` |
| This report, tracker, test results | `outputs/reports/` (`ICMR_FINAL_IMPLEMENTATION_REPORT.md`, `PROGRESS_TRACKER.*`, `TEST_RESULTS.md`, `junit.xml`) |
| Validation records | `outputs/reports/` (`RESULT_VALIDATION.csv`, `DCD_RESULT_VALIDATION.csv`, `VERIFICATION.csv`, `CHECKPOINT_VERIFICATION.csv`) |
| Result tables and figures | `outputs/tables/`, `outputs/figures/` (heart tissue in the `dcd/` subfolders) |
| AN005564 investigation | `outputs/investigations/AN005564/` |
| Saved models and checkpoints | `outputs/models/`, `data/cache/` |
| Earlier versions of outputs | `outputs_backup/<timestamp>/` |


## Best cross-validated model per analysis (chosen after the fact, so optimistic)

| dataset | analysis_id | model | n_samples | n_features | roc_auc | auc_ci_low | auc_ci_high | standing |
|---|---|---|---|---|---|---|---|---|
| ST000816 | M4 baseline | LogisticRegression | 20 | 556 | 0.460 | 0.190 | 0.745 | chance level |
| ST003390 | AN005559 | SVM | 300 | 103 | 0.985 | 0.974 | 0.996 | internal CV only |
| ST003390 | AN005560 | LogisticRegression | 300 | 98 | 0.987 | 0.981 | 0.997 | internal CV only |
| ST003390 | AN005561 | SVM | 300 | 71 | 0.999 | 0.997 | 1.000 | internal CV only |
| ST003390 | AN005564 | SVM | 300 | 829 | 1.000 | 0.999 | 1.000 | EXCLUDED: technical confound |

Full results: `FINAL_TECHNICAL_REPORT.md`. Tracker: `PROGRESS_TRACKER.md`.

## Verification

| check | result | detail |
|---|---|---|
| original and earlier files unchanged | PASS | 130 files; changed: none |
| refit AN005561 LogisticRegression | PASS | saved 0.997210, refit 0.997210 |
| refit AN005561 XGBoost | PASS | saved 0.995430, refit 0.995430 |
| refit AN005561 LightGBM | PASS | saved 0.992370, refit 0.992370 |
| saved models load and score | PASS | 24 models; failures: none |
| p and global FDR agree with separate script | PASS | 1101 of 1101 matched; q<0.05: 878 vs 878 |

Tests: 47 of 47 test functions passed (parametrised cases grouped).

## Blocked requirements

| requirement | note |
|---|---|
| External validation on an independent cohort | no independent compatible cohort is available |
| Early detection of DCD from blood | no public per-sample blood dataset found (MTBLS14087 deposits raw spectra only) |
| Adequately powered DKD cohort | none available locally |
| Clinical-variable ML | no per-sample clinical variables in any dataset |
| Multimodal fusion results (clinical, imaging) | no dataset has more than one usable modality per subject |
| Untargeted raw LC-MS processing (peak detection, alignment, identification), as in the abstract | datasets are deposited processed; raw processing needs XCMS or similar and more memory than this machine has free |

## Not yet fully integrated

| requirement | status | note |
|---|---|---|

