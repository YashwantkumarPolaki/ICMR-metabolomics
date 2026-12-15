# ICMR project audit (2026-12-14)

Covers `D:\ICMR`. It supersedes `PROJECT_AUDIT.md`, which was written before several files existed and wrongly
said the MetaBol input tables were absent.

## Existing files and completed work
| Location | Content | Verified how |
|---|---|---|
| `M4_ST000816/m4_*.py`, report, results | DKD exploratory analysis: AUC 0.460 / 0.410, 0 features at q<0.05 | code and outputs read; raw matrix matches instrument files |
| `M4_ST000816/st003390_differential_analysis.py` | Mann-Whitney + panel and global BH for four panels | code read; numbers re-derived independently (`VERIFICATION.csv`) |
| `M4_ST000816/st003390_effect_size.py`, `st003390_batch_check.py` | effect sizes; sample id and raw file listing | code read |
| `External_Datasets/T2DM/ST003390/extract_st003390.py`, `extracted/` | matrices, metadata, extraction audit | code read |
| `External_Datasets/T2DM/ST003390/differential_analysis/` | differential result tables | compared in `VERIFICATION.csv` |
| `MetaBol/` | ST000816 pilot (five models, 573 columns incl. internal standards); ST003390 merged AN005559-61 split, nested CV, glucose ablation, candidates | code and results read |

## Partially completed before this work
- ST003390 modelling: three of four case-control panels, and the merge, split and 59-feature selection scripts are
  missing (input CSVs are present, `ST003390_selected_features_lasso_extended.csv` is not found), so the held-out
  AUC of 1.000 cannot be re-run from the folder.
- Effect sizes: script written; no `*_effect_sizes.csv` output existed at audit time.

## Missing before this work
Reusable pipeline, tests, LightGBM, calibration, correlation analysis, batch assessment, saved models with a
scoring tool, pathway analysis, any diabetic cardiovascular data (`External_Datasets/DCD`, `DKD` and
`Dataset_Audits` were empty folders), dashboard, architecture and methods documents.

## Execution errors seen
- First full run: parallel workers killed (8 workers, about 2 GB free). Now one process.
- Second run stopped when the session closed, before results were saved. Steps are now checkpointed.

## Dataset availability
| Dataset | State |
|---|---|
| ST003390 | six local JSON files valid and identical to the server; AN005562/63 lack controls at source |
| ST000816 | local, complete for baseline |
| MTBLS14087 | downloaded metadata; no per-sample abundances deposited, so not analysable without raw processing |
| ST003274 / ST003275 | downloaded to `External_Datasets/DCD/ST00327x`; complete per-sample values |

## Execution order
`run_all.py`: pipeline -> cardiomyopathy -> report -> tests -> verification -> tracker.
