# Version 1 closure (2026-12-14)

Research software prototype. **Not scientifically validated against independent data. Not clinically validated.**

## 1. Three separate kinds of "done"

| Level | Question it answers | Version 1 state |
|---|---|---|
| **S. Software** | Does the code run, and can its numbers be recomputed? | Largely complete: one tracker item and one replay outstanding |
| **R. Scientific** | Would the findings hold in other people, another lab, another time? | **Not met.** No independent cohort; one excluded panel |
| **C. Clinical** | Does using it improve a decision or outcome for patients? | **Not started.** Needs R first, then prospective studies and regulatory review |

A passing test or a high cross-validated AUC is evidence for S only.

## 2. The one feasible requirement not fully integrated

**V8, "AN005564 technical-confounding investigation"**, status *Execution Verified*, reason "no dedicated test".
The other six requirements short of 100% are blocked (`V2_ROADMAP.md`).

> **Update, 2026-12-14 (approved closure step run):** 58 of 58 tests passed and the tracker was regenerated:
> V8 is *Fully Integrated*, 37 of 37 feasible requirements, 37 of 43 in scope, 6 blocked. The previous reports are in
> `outputs_backup/20261214_230444_pre_tracker_update/`. This is technical completion only. The live reports, tracker
> file and notes now differ from the v1.0 manifest for that reason; the v1.0 zip is unchanged. No v1.0.1 archive has
> been made. The text below describes the state before this step.

- A dedicated test now exists: `tests/test_investigation.py`, **11 of 11 passed** on 2026-12-14 (16 s). It
  recomputes the panel-shift, lipid-class, cross-method, class effect-size and two-population figures and five
  headline AUCs, checks the written report against its tables, confirms the primary results are unaltered and
  confirms both scripts refuse to overwrite. It does not recompute the per-species effect sizes, the other AUC
  variants, the metadata table or the figures.
- The tracker **has not been regenerated**, because that would rewrite verified Version 1 reports. V8 therefore
  still reads *Execution Verified*.

### Closure step that needs approval
It rewrites `junit.xml`, `TEST_RESULTS.md`, `PROGRESS_TRACKER.*` and `ICMR_FINAL_IMPLEMENTATION_REPORT.md`.
Earlier copies of the reports go to `outputs_backup/`, and all are in the v1.0 archive.

1. In `config/requirements_tracker.yaml`, add to item `V8`:
   `tests: [test_investigation_fatty_acid_names, test_investigation_ratio_and_interval, test_investigation_shift_tables_reproduce, test_investigation_cross_method_reproduces, test_investigation_class_effect_sizes_reproduce, test_investigation_key_aucs_reproduce, test_investigation_two_populations_reproduce, test_investigation_report_matches_its_tables, test_investigation_leaves_primary_results_unchanged, test_investigation_scripts_refuse_to_overwrite]`
2. `python -m pytest tests -p no:warnings --junitxml=outputs/reports/junit.xml` (expect 58 passed).
3. `python finalize.py` (expect 37 of 37 feasible, 37 of 43 in scope; the 6 blocked remain).
4. `python releases/make_archive.py v1.0.1`.

100% of *feasible software requirements* is not 100% of the project and says nothing about R or C.

## 3. Version 1 archive

| Item | Value |
|---|---|
| Archive | `releases/v1.0/ICMR_PIPELINE_v1.0.zip` (524 files, 32 MB, read-only) |
| SHA256 | `8f86a222919df746cdda19a7db56111f25599b414ad469cf5e54f3f2ef0a0912` |
| Contents | code, config, tests, docs, outputs, earlier output backups, processed data, checkpoints |
| Not included | `.venv` (see `requirements-lock.txt`) and the source datasets outside this folder |

Check it (Git Bash; this manifest has Windows line endings):
`tr -d '\r' < releases/v1.0/MANIFEST.sha256 | sha256sum --quiet -c -`

Added after the snapshot, so not inside it: `tests/test_investigation.py`, `releases/compare_runs.py`, this file
and `V2_ROADMAP.md`.

The archive is on the same disk as the project, so it does not protect against disk failure. It contains data
derived from ST003390 (listed as CC BY-NC-ND 4.0): keep it private until the terms are checked.

## 4. Known issues carried by Version 1

- Three oxysterol names are split at the wrong place by the class rule and appear as classes `24`, `25`, `7α` in the
  investigation's lipid-class tables. One species each; no conclusion depends on them.
- `run_all.py` has not been run end to end since the validation steps were added.
- `finalize.py` was last changed after the final test run; it has no test and was run successfully.
- The limitations in `FINAL_TECHNICAL_REPORT.md` all still apply.

## 5. `run_all.py`: review and safe execution plan

Order: `run_pipeline` → `run_dcd` → `validate_results` → `validate_dcd` → `make_report` → tests → `verify` →
`finalize`.

### Risks found on review (plan written, **not executed**)

| Risk | Consequence in the original folder | Control |
|---|---|---|
| `run_pipeline.py` **moves** `outputs/tables`, `figures`, `models`, `data/processed` to `outputs_backup/` | verified V1 outputs replaced by new ones | run in a copy only |
| Tests, verification and tracker rewrite reports | V1 audit records change | run in a copy only |
| No memory check before starting | crash part-way on this machine | check first |
| `test_validation_record…[VERIFICATION]` runs before `verify.py` | it reads the previous record, or skips on a fresh folder | read the new `VERIFICATION.csv` afterwards |
| The report is built once before the heart-tissue step | temporarily says "not analysed" | rebuilt by the later `make_report` step |
| With checkpoints present, models are loaded, not refitted | a replay does not prove a from-scratch rebuild | treat "cold run" as separate |

### Level 1: replay with checkpoints (roughly 30 to 60 minutes, estimate)
The copy sits **beside** the project so that `../External_Datasets` and `../M4_ST000816` still resolve. That is
outside `ICMR_PIPELINE`, so it needs an exception to the storage rule. It stays on D:.

```powershell
# 1. Restart, close other programs; need 3 GB free commit, 2 GB free RAM, no other python process
robocopy D:\ICMR\ICMR_PIPELINE D:\ICMR\ICMR_PIPELINE_E2E /E /XD .venv outputs_backup releases __pycache__ .pytest_cache
Set-Location D:\ICMR\ICMR_PIPELINE_E2E
$env:TEMP='D:\ICMR_TEMP'; $env:TMP='D:\ICMR_TEMP'; $env:PYTHONUTF8='1'
# 2. Original environment, code from the copy
cmd /c "D:\ICMR\ICMR_PIPELINE\.venv\Scripts\python.exe run_all.py > D:\ICMR_TEMP\logs\e2e.log 2>&1"
# 3. Compare result tables with Version 1
D:\ICMR\ICMR_PIPELINE\.venv\Scripts\python.exe D:\ICMR\ICMR_PIPELINE\releases\compare_runs.py D:\ICMR\ICMR_PIPELINE_E2E
```

**Pass:** exit code 0; all tests pass; new `VERIFICATION.csv`, `RESULT_VALIDATION.csv` and
`DCD_RESULT_VALIDATION.csv` show no FAIL; `compare_runs.py` reports 0 tables differing.
`compare_runs.py` has only been checked by comparing the project with itself.

**Stop:** on exit code 5 (memory floor), free memory and rerun the same command. On any table difference, keep
both folders and investigate; do not copy replay outputs over Version 1.

### Level 2: cold run (optional; several hours, not timed as one run)
As level 1 but also exclude `data\cache`. This is the only test that every model can be rebuilt from the source
files. Do it on a machine with more memory if one is available.

## 6. Version 1 closure checklist

Done:
- [x] 47 tests passed (recorded in `TEST_RESULTS.md`); 11 further investigation tests passed
- [x] Result validation: 39 pass, 8 caveats, 0 fail; heart tissue: 63 pass, 5 caveats, 0 fail
- [x] Reproducibility: 6 of 6; 130 original files unchanged
- [x] Limitations, exclusion of AN005564 and blocked items written into the reports
- [x] Version 1 archived, read back and hash-checked

Open:
- [ ] Approve and run the V8 closure step (section 2)
- [ ] Level 1 replay passes (section 5)
- [ ] Copy the archive to a second device or institutional storage
- [ ] Back up `External_Datasets` and `M4_ST000816` (not in the archive)
- [ ] Principal investigator signs off the "scientifically unvalidated" list
- [ ] Check ST003390 licence terms before any sharing of derived files
- [ ] Decide whether to send the study authors the questions in the AN005564 report

Version 1 can be closed as **research software** when the first five open items are ticked. That closure does not
claim R or C.
