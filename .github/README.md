# ICMR metabolomics pipeline

AI-driven metabolomics analysis of type 2 diabetes (T2DM), diabetic kidney disease (DKD) and diabetic
cardiomyopathy (DCD) data. **Research use only. Not a clinical or diagnostic tool.**

## Status (15 December 2026)
- 37 of 37 feasible technical requirements are integrated (37 of 43 in scope, 86%).
- **Six requirements remain blocked:** V5 external validation, C4 early detection of DCD from blood, C5 adequately
  powered DKD cohort, A4 clinical-variable ML, A5 multimodal fusion, A6 untargeted raw LC-MS processing.
- 58 automated tests passed.
- **The isolated end-to-end replay was not performed. End-to-end reproducibility is not verified.**
- **Clinical validation has not been completed, and there is no external validation.** All performance figures are
  internal cross-validation on single public studies.

## Scientific caveats
- AN005564 (lipid panel) is excluded from biological interpretation: the cause of its anomaly is unresolved.
- DKD results (n=20) are weak and exploratory.
- Heart-tissue results are tissue findings from end-stage disease, not blood-based diabetic cardiovascular biomarkers.
- No pathway is significant after multiple-testing correction.
- Model probabilities are uncalibrated and must not be read as individual risk.

## What is in this repository
Source code (`src/`), run and validation scripts, tests (`tests/`), configuration (`config/`), documentation (`docs/`),
and aggregate result tables, figures and reports (`outputs/`). **Not included:** datasets, per-sample data, saved
models and checkpoints, KEGG reference files, earlier output copies, the Version 1.0 archive. Tests that need them fail
until the data are re-downloaded and the pipeline is run again.

## Where to start
| File | Contents |
|---|---|
| `PROJECT_STATUS.md` | status summary |
| `docs/FINAL_VERIFICATION_REPORT_20261215.md` | final verification report |
| `docs/IMPLEMENTATION_NOTES.md` | technical, scientific and clinical status; error log |
| `docs/ARCHITECTURE.md`, `docs/METHODS.md` | design and methods |
| `outputs/reports/FINAL_TECHNICAL_REPORT.md` | results and limitations |
| `outputs/investigations/AN005564/REPORT.md` | AN005564 investigation |
| `docs/V2_ROADMAP.md` | plan for the blocked requirements |

## Setup
Python 3.13, then `pip install -r requirements.txt` (exact versions in `requirements-lock.txt`). See `README.md` for
run commands. Data sources: Metabolomics Workbench studies ST003390, ST000816, ST003274, ST003275 (check each
study's licence before sharing derived files).
