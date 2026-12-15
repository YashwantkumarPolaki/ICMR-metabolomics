"""Markdown reports generated from the result tables."""
from datetime import date
from pathlib import Path


def md_table(df, floats=3):
    def fmt(v):
        if isinstance(v, float):
            if v != v:
                return ""
            return f"{v:.2e}" if v != 0 and abs(v) < 10 ** -floats else f"{v:.{floats}f}"
        return str(v).replace("|", "/")
    head = "| " + " | ".join(map(str, df.columns)) + " |\n|" + "---|" * len(df.columns)
    return head + "\n" + "\n".join("| " + " | ".join(map(fmt, r)) + " |" for r in df.itertuples(index=False))


def metadata_report(path, docs, summaries, cfg):
    import pandas as pd
    first = next(iter(docs.values()))
    subject = first.get("SUBJECT", {})
    lines = [f"# {cfg['study_id']} dataset metadata", f"\nGenerated {date.today().isoformat()} from the deposited mwTab files.",
             f"\n**Title:** {first['STUDY'].get('STUDY_TITLE', '')}",
             f"\n**Source:** {first['STUDY'].get('INSTITUTE', '')}",
             f"\n**Sample type:** {first.get('COLLECTION', {}).get('SAMPLE_TYPE', '')}. This is serum; ST000816 (M4) is plasma.",
             "\n**Platform:** targeted LC-MS (scheduled MRM, triple quadrupole).",
             "\n**Licence:** CC BY-NC-ND 4.0 (Workbench study summary). Non-commercial use; check the terms before "
             "redistributing the derived matrices.",
             f"\n**Cohort description (deposited):** {first.get('COLLECTION', {}).get('COLLECTION_SUMMARY', '')}",
             "\n## Study-level subject information\n"]
    lines += [f"- {k}: {v}" for k, v in subject.items()]
    lines += ["\n## Per-sample information",
              "Only sample source and phenotype are deposited per sample. Age, sex, BMI, HbA1c, fasting glucose, "
              "lipids, blood pressure, medication and run order are **not** available per sample, although the "
              "study says biochemical parameters were recorded.", "\n## Analyses\n",
              md_table(pd.DataFrame(summaries)[["analysis_id", "column", "units", "n_features", "n_samples_with_data",
                                                "n_positive_with_data", "n_negative_with_data"]]),
              "\n## Discrepancies found",
              "- AN005562 and AN005563 list 300 samples but contain data for the 100 T2DM samples only. The "
              "Workbench text export is the same, so the controls were not deposited.",
              "- AN005564: the JSON gives the column as HSS C18, the mwTab text export as HSS T3.",
              "- The units listed by the REST study/analysis summary for AN005563 and AN005564 disagree with the "
              "units inside the files (file units are used here).",
              "- The deposited inclusion criteria give controls as aged 20-70; the study-level age range is 20-74."]
    Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def shift_table(validation, clean_dir, positive):
    """How far the whole panel moves between groups; a large global shift can be technical."""
    import pandas as pd
    rows = []
    for v in validation[validation.n_positive_with_data.gt(0) & validation.n_negative_with_data.gt(0)].itertuples():
        d = pd.read_csv(Path(clean_dir) / v.analysis_id / "clean_matrix.csv", index_col=0)
        case = d.phenotype == positive
        X = d.drop(columns="phenotype")
        ratio = X[case].median() / X[~case].median()
        rows.append({"analysis_id": v.analysis_id, "median_feature_ratio_T2DM_to_control": ratio.median(),
                     "percent_features_lower_in_T2DM": 100 * (ratio < 1).mean(),
                     "auc_of_sample_median_alone": v.sample_median_abundance_auc})
    return pd.DataFrame(rows)


def prior_work_section(path, bio):
    """Overlap between the earlier MetaBol candidate list and this run."""
    import pandas as pd
    if not path or not Path(path).is_file():
        return []
    prior = pd.read_csv(path)
    m = prior[["metabolite", "direction"]].merge(bio[["feature", "log2_fc_median", "q_bh_all", "category"]],
                                                 left_on="metabolite", right_on="feature", how="left")
    same = ((m.log2_fc_median > 0) == m.direction.str.startswith("higher")) & m.feature.notna()
    return ["\n## Comparison with the earlier MetaBol analysis",
            f"Earlier 'strong candidates': {len(prior)}. Found here: {int(m.feature.notna().sum())}; same direction: "
            f"{int(same.sum())}; q < 0.05 here: {int((m.q_bh_all < 0.05).sum())}; 'exploratory candidate' here: "
            f"{int((m.category == 'exploratory candidate').sum())}. Both use the same samples, so agreement is a "
            "consistency check and **not** replication.",
            "The earlier held-out AUC of 1.000 (merged AN005559-61) is in line with the internal estimates above; "
            "its preprocessing scripts are missing, so it could not be re-run."]


def extra_sections(tables_dir):
    """Permutation, calibration, correlation, batch and cardiomyopathy results, read from the saved tables."""
    import pandas as pd
    t = Path(tables_dir)

    def get(name):
        f = t / name
        return pd.read_csv(f) if f.is_file() and f.stat().st_size > 2 else pd.DataFrame()

    out = []

    def add(title, df, note=""):
        if len(df):
            out.extend([f"\n## {title}", note, "", md_table(df)])

    add("Permutation tests", get("PERMUTATION_TESTS.csv"),
        "Logistic regression with fixed settings; labels shuffled and the whole cross-validation repeated.")
    add("Calibration", get("CALIBRATION.csv"),
        "Brier score of out-of-fold probabilities. Class weighting shifts probabilities towards 0.5, so they are "
        "not usable as risk estimates without recalibration on a representative cohort.")
    pairs = [{"analysis_id": f.stem.split("_")[-1], "pairs_abs_rho_ge_0.9": len(pd.read_csv(f))}
             for f in sorted(t.glob("CORRELATED_PAIRS_*.csv"))]
    add("Correlation structure", pd.DataFrame(pairs),
        "Spearman, after centring each group. Highly correlated features share model credit; correlation is not "
        "causation.")
    batch = get("BATCH_ASSESSMENT.csv")
    if len(batch):
        add("Batch assessment", batch[["analysis_id", "group", "n", "median_log10_abundance",
                                       "corr_sample_number_vs_abundance", "batch_field", "run_order_field"]],
            "No batch or run-order field is deposited. Sample number is only a weak stand-in for processing order; "
            "a non-zero correlation is a reason to ask the authors for run order.")
    d = t / "dcd"
    if (d / "DCD_MODELS.csv").is_file():
        res = pd.read_csv(d / "DCD_DIFFERENTIAL.csv")
        counts = res.assign(sig=res.q_bh < 0.05, nominal=res.p_value < 0.05).groupby(
            ["contrast", "sex_subset"], as_index=False).agg(features=("feature", "size"), nominal_p=("nominal", "sum"),
                                                            q_lt_0_05=("sig", "sum"))
        out.extend(["\n## EXPLORATORY heart-tissue analysis: diabetic ischaemic cardiomyopathy",
                    "ST003274 (metabolites) and ST003275 (lipids). Primary contrast: diabetic vs non-diabetic "
                    "ischaemic cardiomyopathy. End-stage tissue, so it says nothing about early detection or blood "
                    "biomarkers. The sexes are unbalanced, so a male-only analysis is shown too.", "",
                    md_table(pd.read_csv(d / "DCD_SEX_BALANCE.csv").query("analysis_id == 'AN005362'")), "",
                    md_table(counts)])
        out.extend(["", md_table(pd.read_csv(d / "DCD_MODELS.csv")[
            ["dataset", "model", "n_samples", "roc_auc", "auc_ci_low", "auc_ci_high", "sensitivity", "specificity",
             "permutation_p", "n_permutations"]])])
        top = res[(res.contrast == "diabetes_within_ICM") & (res.sex_subset == "all")].nsmallest(10, "p_value")
        out.extend(["\nTen smallest p-values, primary contrast (q values show what survives correction). "
                    "`n_control` and `n_case` count the hearts with a measured value: lipids have many missing "
                    "cells, and an extreme AUC based on a handful of values is not informative.\n",
                    md_table(top[["analysis_id", "feature", "n_control", "n_case", "log2_fc_median",
                                  "single_feature_auc", "p_value", "q_bh"]])])
        checks = t.parent / "reports" / "DCD_RESULT_VALIDATION.csv"
        if checks.is_file():
            c = pd.read_csv(checks).fillna("")
            n = c.result.value_counts()
            out.extend(["\n### Heart-tissue result validation",
                        f"{n.get('PASS', 0)} checks passed, {n.get('FLAG', 0)} scientific caveats, "
                        f"{n.get('FAIL', 0)} failures (`DCD_RESULT_VALIDATION.csv`). Permutation p-values in the "
                        "table above are not corrected for trying several models.\n",
                        md_table(c[c.result != "PASS"][["area", "check", "result", "detail"]])])
        else:
            out.extend(["\n### Heart-tissue result validation", "Not run."])
        out.extend(["\n### Heart tissue is not a blood test",
                    "These are differences in diseased myocardium between patients who already had end-stage "
                    "ischaemic cardiomyopathy. They are **not** blood-based diabetic cardiovascular biomarkers, "
                    "cannot be used to detect or predict disease, and have not been shown to appear in serum or "
                    "plasma. **Blood-based diabetic cardiovascular biomarker work is blocked:** no suitable "
                    "per-sample blood dataset is available in this project."])
    else:
        out.extend(["\n## Diabetic cardiovascular disease", "Not analysed in this run."])
    return out


def checks_section(path):
    import pandas as pd
    if not path or not Path(path).is_file():
        return ["\n## Result validation", "Not run."]
    c = pd.read_csv(path).fillna("")
    n = c.result.value_counts()
    return ["\n## Result validation (ST003390 and M4)",
            f"{n.get('PASS', 0)} checks passed, {n.get('FLAG', 0)} scientific caveats, {n.get('FAIL', 0)} "
            "failures (`RESULT_VALIDATION.csv`). Leakage was tested by corrupting held-out rows and confirming "
            "that the fitted model did not change (AN005561, one fold, all six models). Passing means the numbers "
            "are internally consistent, not that they are biologically or clinically valid.\n",
            "Caveats:\n", md_table(c[c.result != "PASS"][["area", "check", "result", "detail"]])]


def investigation_section(folder):
    """The written investigation reports, with their headings nested under this report."""
    out = []
    for f in sorted(Path(folder).glob("*/REPORT.md")) if folder else []:
        text = f.read_text(encoding="utf-8")
        out += ["", "\n".join("#" + l if l.startswith("#") else l for l in text.splitlines())]
    return out


def final_report(path, ctx):
    t = ctx["tables"]
    comp, bio, sens, pls, path_res = t["comparison"], t["biomarkers"], t["sensitivity"], t["plsda"], t["pathways"]
    cc = comp[comp.dataset == "ST003390"]
    cols = ["analysis_id", "model", "n_samples", "n_features", "roc_auc", "auc_ci_low", "auc_ci_high",
            "accuracy", "precision", "recall", "f1", "sensitivity", "specificity", "tn", "fp", "fn", "tp"]
    best = cc.loc[cc.groupby("analysis_id").roc_auc.idxmax()]
    sig = bio[bio.statistically_significant]
    excluded = ctx.get("excluded", {})  # analysis_id -> reason it is not interpreted biologically
    usable = sig[~sig.analysis_id.isin(excluded)]
    note = lambda a: "excluded (technical confound)" if a in excluded else ""
    l = [f"# AI-driven metabolomics for diabetes complications: technical report",
         f"\nGenerated {date.today().isoformat()} by `run_pipeline.py`. All numbers come from the tables in `outputs/tables`.",
         "\n## Summary",
         f"- ST003390 (serum, targeted LC-MS): newly diagnosed T2DM vs healthy control. Four of six analyses have "
         f"both groups (200 controls, 100 T2DM); two have T2DM only and were not modelled.",
         f"- Internal cross-validated ROC-AUC, best model per analysis: " +
         "; ".join(f"{r.analysis_id} {r.roc_auc:.3f} ({r.model})" for r in best.itertuples()) + ".",
         *[f"- **{a} is excluded from biological interpretation:** {why}" for a, why in excluded.items()],
         "- These AUCs are **internal** estimates from one centre and one study. They are not external validation, "
         "do not concern any diabetic complication, and do not indicate clinical readiness.",
         "- ST003390 contains no DKD or cardiovascular outcome. The DKD evidence in this project is still ST000816 "
         "(n=20), where performance is not distinguishable from chance.",
         "- Diabetic cardiomyopathy was examined only in **end-stage heart tissue** (exploratory, 14 vs 16 "
         "patients): no feature differs after correction and no model holds up after correcting for the number of "
         "models tried. These are not blood biomarkers; blood-based work is blocked.",
         "\n## Why the high ST003390 performance needs caution",
         "1. Cases and controls differ in glycaemia by definition; glucose and related sugars are diagnostic "
         "proxies, not discoveries.",
         "2. No per-sample age, sex or BMI is deposited, so confounding by these cannot be measured or adjusted. "
         "Controls came from a physical examination centre and patients from an endocrinology department.",
         "3. No run order, batch or QC-sample information is deposited. If cases and controls were run in separate "
         "blocks, technical differences would be indistinguishable from disease.",
         "4. Choosing the best of six models after the fact is optimistic; the full table is given below.",
         "\n## Global shift between groups",
         "A shift of the whole panel is a warning sign for dilution, batch or processing differences. It is large "
         "in AN005564: the typical lipid species is roughly halved in T2DM while the summed signal is higher. "
         "See the technical-confounding investigation below.\n",
         md_table(shift_table(ctx["validation"], ctx["clean_dir"], ctx["positive"])),
         "\n## Methods",
         "- Values used as deposited (absolute concentrations); no sample normalisation in the primary analysis.",
         "- Inside each training fold: median imputation, zero-variance filter, log10, standardisation.",
         "- Repeated nested stratified CV (5 outer folds x 5 repeats, 3 inner folds for hyperparameters). Class "
         "weights handle the 2:1 imbalance. Seed in `config/pipeline.yaml`.",
         "- AUC is the mean over repeats. The 95% CI is a bootstrap over subjects of the rank-averaged out-of-fold "
         "score; it ignores refitting variability and is therefore optimistic. Confusion matrices use the majority "
         "vote over repeats.",
         "- No samples or features were removed. Extreme values are flagged only.",
         "\n## Model comparison (ST003390)\n", md_table(cc[cols]),
         "\n## Sensitivity analyses\n", md_table(sens),
         "\n## PLS-DA\n", md_table(pls),
         "\n## Univariate results",
         f"{len(sig)} of {len(bio)} tested features have BH q < 0.05 (correction across all four case-control "
         f"analyses together). This is a large fraction and could reflect real metabolic differences, unmeasured "
         f"confounding or technical differences; the data cannot separate these.",
         f"Leaving out the excluded analyses: {len(usable)} of {int((~bio.analysis_id.isin(excluded)).sum())} "
         f"features have q < 0.05.",
         "\n### Largest effects among significant features (ranked by |rank-biserial|; excluded analyses omitted)\n",
         md_table(usable.reindex(usable.rank_biserial.abs().sort_values(ascending=False).index).head(25)[
             ["analysis_id", "feature", "log2_fc_median", "single_feature_auc", "q_bh_all", "lasso_selection_freq",
              "category"]]),
         "\n### Previously reported metabolites (literature), as observed here\n",
         md_table(bio[bio.previously_reported != ""].assign(note=lambda d: d.analysis_id.map(note))[
             ["feature", "analysis_id", "log2_fc_median", "q_bh_all", "direction_agrees_with_literature", "note",
              "previously_reported"]]),
         "\nNo metabolite in this project is an **independently validated** biomarker.",
         "\n## Explainability (SHAP)",
         "Out-of-fold TreeExplainer values for XGBoost with fixed settings. They describe what the model used, not "
         "causes. Correlated metabolites share or swap credit.\n", md_table(t["shap_stability"]),
         "\n## Pathway analysis (KEGG over-representation)",
         "Background: the measured compounds that could be mapped to KEGG, from the three small-molecule "
         "case-control analyses. Significant input: q < 0.05 and |rank-biserial| >= 0.3. Targeted panels were chosen "
         "by the investigators, so enrichment is relative to the panel only.\n"]
    l.append(md_table(path_res.head(10)[["pathway", "measured_in_pathway", "significant_in_pathway", "expected",
                                         "p_value", "q_bh"]]) if len(path_res) else "No pathway met the size threshold.")
    n_path = int((path_res.q_bh < 0.05).sum()) if len(path_res) else 0
    l += [f"\nPathways with q < 0.05: **{n_path}**.",
          "\n### Lipid classes (AN005564: excluded from biological interpretation)\n",
          "Shown for completeness of the technical record only.\n", md_table(t["lipid_classes"]),
          *prior_work_section(ctx.get("prior_candidates"), bio),
          "\n## ST000816 (M4, plasma, DKD progression): secondary exploratory run",
          "Read-only use of the existing clean matrix. The original M4 results are unchanged and remain the primary "
          "record. LOOCV with fixed hyperparameters; permutation p-values are not corrected for trying six models "
          "and two scalings.\n",
          md_table(comp[comp.dataset == "ST000816"][["model", "preprocessing", "roc_auc", "auc_ci_low",
                                                     "auc_ci_high", "sensitivity", "specificity", "permutation_p"]]),
          *extra_sections(ctx["tables_dir"]),
          *checks_section(ctx.get("checks")),
          *investigation_section(ctx.get("investigations")),
          "\n## DKD: blocked",
          "No additional DKD dataset is available in this project (`External_Datasets/DKD` is empty), and "
          "ST003390 records no kidney outcome. DKD work beyond the n=20 M4 study is **blocked**, not completed.",
          "\n## Data still needed",
          "- DKD: diabetic participants with eGFR, albuminuria (UACR) and follow-up, ideally at least 100 "
          "progression events, in a compatible platform, with a second cohort for validation.",
          "- DCD: blood samples from diabetic participants before cardiovascular events, with follow-up and "
          "covariates. MTBLS14087 (T2DM with vs without acute coronary syndrome, serum, 38 vs 38) deposits raw "
          "spectra but no per-sample abundance table.",
          "- All: batch, run-order and QC information and per-sample clinical variables.",
          "\n## Multimodal analysis",
          "Not performed: ST003390 deposits no per-sample clinical variables. Requesting them from the study authors "
          "would allow clinical-only, metabolomics-only and combined models to be compared.",
          "\n## Objective status\n",
          "| Objective | Status | Basis |\n|---|---|---|",
          "| 1. Profile T2DM and diabetic complications | Partial | T2DM vs control profiled; complications only in n=20 M4 |",
          "| 2. AI/ML signatures | Partial | Signatures for T2DM status with internal validation only |",
          "| 3. DKD and DCD biomarkers | Partial | DKD n=20 at chance; DCD small end-stage tissue study only |",
          "| 4. Reusable pipeline | Completed for mwTab targeted data | Config-driven code with tests; other formats need a new parser |"]
    Path(path).write_text("\n".join(l) + "\n", encoding="utf-8")
