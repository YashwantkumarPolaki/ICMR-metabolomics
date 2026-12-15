# ICMR metabolomics research prototype

Analysis of diabetes and diabetes-complication metabolomics data. **Research use only; not a clinical tool.**

## Run (PowerShell, from this folder)
```powershell
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
.venv\Scripts\python run_all.py --verify-remote     # everything, one step at a time
.venv\Scripts\streamlit run dashboard.py            # dashboard over the saved results
.venv\Scripts\python validate_results.py                 # recheck saved results (also validate_dcd.py, verify.py)
.venv\Scripts\python predict.py outputs\models\AN005561_LogisticRegression.joblib samples.csv
```
A full run takes well over an hour in one process. It checkpoints expensive steps in `data/cache/`, so an
interrupted run resumes; delete that folder to recompute everything. Raise `n_jobs` in `config/pipeline.yaml` only
if each extra worker has about 300 MB of free RAM.

## Where things are
| Path | Contents |
|---|---|
| `outputs/reports/ICMR_FINAL_IMPLEMENTATION_REPORT.md` | start here |
| `outputs/reports/FINAL_TECHNICAL_REPORT.md` | full results and limitations |
| `outputs/investigations/AN005564/REPORT.md` | why the AN005564 lipid panel is excluded |
| `outputs/reports/PROGRESS_TRACKER.md` | requirement status |
| `outputs/tables`, `outputs/figures`, `outputs/models` | results, plots, saved models |
| `data/processed/` | cleaned matrices and metadata |
| `outputs_backup/<timestamp>/` | earlier outputs, kept automatically |
| `docs/` | architecture and methods |

## Data needed outside this folder
`../External_Datasets/T2DM/ST003390`, `../External_Datasets/DCD/ST00327x`, `../M4_ST000816`.
The cardiomyopathy files come from
`https://www.metabolomicsworkbench.org/rest/study/analysis_id/AN005360/mwtab/json` (also 5361-5363).

## Other datasets
A new mwTab targeted study needs a config (folder, analyses, group labels); any wide CSV can be read with
`src/ingestion/generic.py`. Glucose lists, the lipid-class step and the literature file are study-specific.

## Licences
ST003390 is listed as CC BY-NC-ND 4.0: check the terms before sharing derived files. KEGG REST is free for
academic use.
