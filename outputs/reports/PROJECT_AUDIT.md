# Project audit (2026-12-14)

> Superseded by `ICMR_PROJECT_AUDIT.md`. Correction: the MetaBol merged and train/test CSVs are present; the scripts that made them are not.

Scope: `D:\ICMR\M4_ST000816`, `D:\ICMR\External_Datasets\T2DM`, `D:\ICMR\MetaBol`. All three were read only.

## 1. Existing functionality

### M4_ST000816 (plasma lipidomics, DKD progression)
- 20 baseline subjects (10 progressors, 10 non-progressors), 556 endogenous features, 17 internal standards.
- `m4_build_clean_matrix.py`, `m4_preprocessing_and_model_compare.py` (LR, LOOCV, 1000 permutations),
  `m4_univariate_screen.py` (Mann-Whitney + BH-FDR), research report and backup zip.
- Recorded results: LOOCV AUC 0.460 raw, 0.410 log1p; 0 features at q < 0.05.
- Check done in this audit: the 161 negative-mode and 412 positive-mode value vectors in
  `ST000816_M4_Baseline_Raw_ML_Matrix.csv` are identical (4 decimals) to the two raw Results files.

### MetaBol (earlier work, not mentioned in the project brief)
- ST000816 pilot: LR, LASSO, XGBoost, SVM, RF under nested LOOCV on all 573 columns (internal standards
  included). AUC 0.15-0.46. A SHAP table explicitly marked illustrative only.
- ST003390: AN005559-61 merged; 240/60 train/test split; 59 LASSO-preselected features; four models;
  held-out AUC 1.000 (LR), 0.999 without D-glucose; nested CV with and without glucose; 24 candidate
  metabolites, 22 FDR-significant.

## 2. Gaps and problems in the existing work
| Area | Finding |
|---|---|
| ST003390 reproducibility | Scripts read `/home/claude/merge/...`. The merge, split, preprocessing and the 59-feature selection scripts and input CSVs are not in the folder, so those results cannot be re-run here. |
| ST003390 optimism | The first model comparison cross-validated on features already selected using the training set, so its CV AUC of 1.000 is optimistic. The later nested CV addresses this. |
| ST003390 coverage | AN005562-64 were not modelled. |
| M4 reproducibility | No script builds the raw ML matrix from the Results files; no requirements file; scripts need the folder as working directory. |
| Superseded M4 scripts | `m4_loocv.py`, `m4_pipeline_check.py`, `m4_feature_scale_check.py` use the 573-column matrix (already noted in the M4 report). |
| General | No automated tests, shared configuration or logging anywhere. |

## 3. Data formats
- ST000816: tab-separated Results files (metabolite x sample, with a `Factors` row); wide CSV matrices.
- ST003390: mwTab JSON. `SUBJECT_SAMPLE_FACTORS` (sample id, phenotype) and `MS_METABOLITE_DATA`
  (`Units`, `Data` = one dict per metabolite, `Metabolites` = mostly empty annotation).
- The ST003390 JSON files in `External_Datasets` were already complete when this work started. There are
  two byte-identical copies of each. The zero-byte problem in the brief was not observed.

## 4. Dependencies
M4 `.venv`: pandas 3.0.5, numpy 2.5.3, scikit-learn 1.9.1, scipy 1.18.1, statsmodels 0.15.0; no XGBoost or SHAP.
It was not changed. The new pipeline has its own `.venv` (`requirements.txt`, exact set in `requirements-lock.txt`).

## 5. Reused from existing work
Internal-standard separation (the clean M4 matrix is consumed as is), impute-transform-scale-inside-fold
design, LOOCV with permutation test for M4, Mann-Whitney + BH-FDR, the glucose ablation idea.

## 6. Added by this work
`ICMR_PIPELINE`: ingestion with validation and retry, cleaning and QC for all six analyses, nested-CV
comparison of five models, PLS-DA with permutation test, sensitivity analyses, out-of-fold SHAP, KEGG
enrichment, reports and tests.
