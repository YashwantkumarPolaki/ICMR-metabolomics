# Resume note (updated 2026-12-14, evening)

## State
- Main pipeline, M4 secondary models and the exploratory heart-tissue analysis have all finished.
  Nothing is waiting to be resumed.
- Status and results: `outputs/reports/ICMR_FINAL_IMPLEMENTATION_REPORT.md`, `PROGRESS_TRACKER.md`.
- AN005564 is excluded from biological interpretation (`outputs/investigations/AN005564/REPORT.md`).
- `run_all.py` has not been run end to end since the two validation steps were added to it.

## Rules
- Research files, checkpoints and outputs stay on D:. TEMP/TMP go to `D:\ICMR_TEMP`.
- One process, one thread, sequential. No overwriting or deleting verified results.
- Completed models are loaded from checkpoints, not refitted.
- Changing `zoo.py`, `nested_cv.py`, `plsda.py` or `shap_analysis.py` invalidates the checkpoints.

## If a run is interrupted
`powershell -ExecutionPolicy Bypass -File D:\ICMR\ICMR_PIPELINE\run_resume.ps1 -CheckOnly`, then the same without
`-CheckOnly` if it passes (3 GB free commit, 2 GB free RAM).
