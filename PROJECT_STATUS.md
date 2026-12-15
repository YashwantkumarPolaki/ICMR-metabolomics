# Project status (15 December 2026)

Research use only. Not a clinical tool. No clinical validation has been done.

- 37 of 37 feasible technical requirements are integrated (37 of 43 in scope, 86%). Six requirements remain blocked:
  V5 external validation, C4 early detection of DCD from blood, C5 adequately powered DKD cohort,
  A4 clinical-variable ML, A5 multimodal fusion, A6 untargeted raw LC-MS processing.
- 58 automated tests passed (run 15 December 2026; `docs/final_20261215/junit_20261215.xml`).
- The isolated end-to-end replay was **not performed**. End-to-end reproducibility is **not verified**.
- Results are internal cross-validation on single public studies. No external validation.
- AN005564 is excluded from biological interpretation (anomaly cause unresolved). DKD results are weak and
  exploratory. Heart-tissue findings are not blood-based diabetic cardiovascular biomarkers. No pathway is
  significant after multiple-testing correction.

## What this repository does not contain
Datasets (public Metabolomics Workbench studies ST003390, ST000816, ST003274, ST003275: re-download with
`src/ingestion`), per-sample matrices and predictions, saved models and checkpoints, KEGG reference files
(KEGG licence), earlier output copies, the Version 1.0 zip. Tests that need those files will fail until the
pipeline has been run again.

## Read first
`docs/FINAL_VERIFICATION_REPORT_20261215.md`, `docs/IMPLEMENTATION_NOTES.md`, `docs/ARCHITECTURE.md`,
`docs/METHODS.md`, `outputs/reports/FINAL_TECHNICAL_REPORT.md`, `outputs/investigations/AN005564/REPORT.md`,
`docs/V2_ROADMAP.md`.
