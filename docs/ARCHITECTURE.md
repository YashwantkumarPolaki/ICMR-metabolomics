# Software architecture

## Flow
```
Data acquisition        src/ingestion/download.py, mwtab.py, generic.py
  -> Harmonisation      src/preprocessing/clean.py, qc.py          (flag, never delete)
  -> Feature selection  src/feature_selection/, src/biomarkers/    (inside CV for any performance claim)
  -> Models             src/models/zoo.py                          (six sklearn-compatible pipelines)
  -> Evaluation         src/evaluation/nested_cv.py, metrics.py
  -> Explainability     src/explainability/shap_analysis.py, src/pathways/kegg.py
  -> Risk scoring       predict.py                                 (research only)
  -> Decision support   dashboard.py                               (reads saved outputs, recomputes nothing)
```

## Entry points
| Script | Role |
|---|---|
| `run_all.py` | every step below, one at a time |
| `run_pipeline.py` | ST003390 and the M4 secondary run |
| `run_dcd.py` | cardiomyopathy tissue analysis |
| `make_report.py` | technical report from saved tables |
| `verify.py` | originals unchanged, refit matches, models load, agreement with separate analysis |
| `finalize.py` | tracker, test summary, final implementation report |
| `predict.py` | score a CSV with a saved model |

## Design choices
- **Leakage:** imputation, variance filter, log and scaling live inside each sklearn pipeline, so they are fitted on
  training folds only. Hyperparameters are tuned by an inner CV.
- **Panels stay separate:** each analytical method keeps its own matrix, units and results. The one exception is
  stated: the tissue study's two analyses of the same hearts are placed side by side for its models.
- **Resumable:** expensive steps are checkpointed under `data/cache/`, keyed by inputs and model code.
- **Memory:** one process by default.
- **Safety:** outputs are copied or moved to `outputs_backup/` before each run; original data is read only.

## Modalities
`generic.load_table` reads any wide numeric CSV and `generic.merge_modalities` joins modality tables by sample id.
That is the whole of the multimodal support: **no fusion analysis has been run**, because no dataset here has two
modalities for the same people. Imaging would enter as a table of pre-extracted features; no image model exists.
