"""Run the whole analysis: python run_pipeline.py [--verify-remote]"""
import argparse
import gc
import json
import re
import warnings

import joblib
import numpy as np
import pandas as pd
import yaml
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

import make_report
from src.biomarkers.plsda import run_plsda
from src.evaluation.nested_cv import fit_final, loocv_fixed, nested_cv, permutation_test
from src.explainability.shap_analysis import oof_shap
from src.feature_selection.univariate import screen
from src.ingestion.download import ensure_analysis
from src.ingestion.mwtab import read_mwtab
from src.models.zoo import MODEL_NAMES, safe_log
from src.pathways.kegg import enrich, load_reference, map_features
from src.preprocessing import qc
from src.preprocessing.clean import process
from src.reporting import plots, report
from src.utils import (FIGURES, MODELS, PROCESSED, REPORTS, ROOT, TABLES, backup_existing, cached, get_logger,
                       load_config, sha256)


def median_normalise(X):
    return X.div(X.median(axis=1), axis=0)  # per-sample, uses no information from other samples


def lipid_classes(res):
    res = res.assign(lipid_class=res.feature.map(lambda f: re.split(r"[ (]", f)[0] if "(" in f else "other"))
    sig = (res.q_bh_all < 0.05) & (res.rank_biserial.abs() >= 0.3)
    rows = []
    for cls, g in res.groupby("lipid_class"):
        if len(g) < 5:
            continue
        inside = res.lipid_class == cls
        table = [[(sig & inside).sum(), (~sig & inside).sum()], [(sig & ~inside).sum(), (~sig & ~inside).sum()]]
        rows.append({"lipid_class": cls, "n_species": len(g), "n_significant_medium_effect": int(sig[inside].sum()),
                     "n_higher_in_T2DM": int((g.log2_fc_median > 0).sum()),
                     "median_log2_fc": g.log2_fc_median.median(), "fisher_p": fisher_exact(table).pvalue})
    out = pd.DataFrame(rows)
    out["q_bh"] = multipletests(out.fisher_p, method="fdr_bh")[1]
    return out.sort_values("fisher_p")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default=None)
    ap.add_argument("--verify-remote", action="store_true", help="compare local data with the Workbench server")
    args = ap.parse_args()
    cfg = load_config(args.config)
    warnings.filterwarnings("ignore", category=FutureWarning)

    moved = backup_existing(TABLES, FIGURES, PROCESSED, MODELS, copy=(REPORTS,))
    log = get_logger()
    log.info("start; previous outputs backed up to %s", moved)
    protected = sorted(cfg["m4_clean_matrix"].parent.glob("*.*"))
    hashes_before = {str(p): sha256(p) for p in protected if p.is_file()}

    # 1. ingestion
    docs, download_rows = {}, []
    for aid in cfg["analyses"]:
        path, row = ensure_analysis(aid, cfg, ROOT / "data" / "raw", args.verify_remote)
        download_rows.append(row)
        log.info("%s: %s %s", aid, row["status"], row["error"])
        if path:
            docs[aid] = read_mwtab(path)
    pd.DataFrame(download_rows).to_csv(REPORTS / "DATASET_DOWNLOAD_REPORT.csv", index=False)

    # 2. validation and cleaning
    data, summaries, batch = {}, [], []
    for aid, doc in docs.items():
        out = process(doc, cfg["positive_label"], cfg["negative_label"])
        d = PROCESSED / aid
        d.mkdir(parents=True, exist_ok=True)
        out["raw"].to_csv(d / "raw_matrix.csv")
        out["clean"].to_csv(d / "clean_matrix.csv")
        out["samples"].to_csv(d / "sample_metadata.csv", index=False)
        out["features"].to_csv(d / "feature_metadata.csv", index=False)
        out["missingness"].to_csv(d / "missingness.csv", index=False)
        data[aid], s = out["clean"], out["summary"]
        summaries.append(s)
        batch += qc.batch_assessment(aid, out["samples"])
        log.info("%s: %s samples x %s features; %s %s", aid, s["n_samples_with_data"], s["n_features"],
                 s["status"], s["warnings"])
    pd.DataFrame(summaries).to_csv(REPORTS / "DATASET_VALIDATION_REPORT.csv", index=False)
    report.metadata_report(REPORTS / "DATASET_METADATA_REPORT.md", docs, summaries, cfg)
    names = cfg["analysis_names"]
    plots.pca_figure(data, names, FIGURES / "PCA_OVERVIEW.png", cfg["positive_label"])
    pd.DataFrame(batch).to_csv(TABLES / "BATCH_ASSESSMENT.csv", index=False)
    plots.scree_figure(data, names, FIGURES / "PCA_EXPLAINED_VARIANCE.png").to_csv(
        TABLES / "PCA_EXPLAINED_VARIANCE.csv", index=False)
    matrices = {}
    for aid, df in data.items():
        matrices[aid], pairs = qc.correlation(df)
        matrices[aid].to_csv(TABLES / f"CORRELATION_{aid}.csv.gz", float_format="%.3f")
        pairs.to_csv(TABLES / f"CORRELATED_PAIRS_{aid}.csv", index=False)
        log.info("%s: %d feature pairs with |rho| >= 0.9", aid, len(pairs))
    plots.heatmap_figure(matrices, names, FIGURES / "CORRELATION_HEATMAPS.png")
    del matrices
    gc.collect()

    case_control = {a: df for a, df in data.items() if df.phenotype.nunique() == 2}
    xy = {a: (df.drop(columns="phenotype"), (df.phenotype == cfg["positive_label"]).astype(int).values)
          for a, df in case_control.items()}

    # 3. models
    results, comparison, predictions, permutations, curves = {}, [], [], [], {}
    MODELS.mkdir(parents=True, exist_ok=True)

    def run_cv(model, X, y):
        inputs = (X, y, cfg["cv"], cfg["seed"], cfg["n_bootstrap"])
        return cached(f"nested-{model}", inputs, lambda: nested_cv(model, X, y, cfg))

    for aid, (X, y) in xy.items():
        models = {}
        for m in MODEL_NAMES:
            models[m] = r = run_cv(m, X, y)
            final = cached(f"final-{m}", (X, y, cfg["cv"], cfg["seed"]), lambda: fit_final(m, X, y, cfg))
            joblib.dump({"model": final, "features": list(X.columns), "analysis_id": aid, "model_name": m,
                         "positive_label": cfg["positive_label"], "nested_cv_auc": r["metrics"]["roc_auc"],
                         "note": "Research use only. Fitted on all samples; not externally validated."},
                        MODELS / f"{aid}_{m}.joblib", compress=3)
            if r["proba"] is not None:
                curves.setdefault(aid, {})[m] = qc.calibration(y, r["proba"])
            comparison.append({"dataset": cfg["study_id"], "analysis_id": aid, "preprocessing": "log10",
                               **r["metrics"]})
            predictions.append(pd.DataFrame({"analysis_id": aid, "model": m, "sample_id": X.index, "true_label": y,
                                             "mean_rank_score": r["score"], "majority_vote": r["vote"],
                                             "mean_probability": np.nan if r["proba"] is None else r["proba"]}))
            log.info("%s %s AUC %.3f", aid, m, r["metrics"]["roc_auc"])
        results[aid] = (y, models)
    pd.concat(predictions).to_csv(TABLES / "OOF_PREDICTIONS.csv", index=False)
    plots.roc_figure(results, names, FIGURES / "ROC_CURVES.png")
    plots.confusion_figure(pd.DataFrame(comparison), FIGURES / "CONFUSION_MATRICES.png")
    plots.calibration_figure(curves, FIGURES / "CALIBRATION.png")
    pd.DataFrame([{"analysis_id": a, "model": m, "brier_score": c["brier"]} for a, d in curves.items()
                  for m, c in d.items()]).to_csv(TABLES / "CALIBRATION.csv", index=False)
    for aid, (X, y) in xy.items():
        perm = cached("permutation", (X, y, cfg["seed"], cfg["n_permutations"]),
                      lambda: permutation_test("LogisticRegression", X, y, cfg, cfg["n_permutations"]))
        permutations.append({"analysis_id": aid, **perm})
        log.info("%s permutation p=%.4f", aid, perm["permutation_p"])
    pd.DataFrame(permutations).to_csv(TABLES / "PERMUTATION_TESTS.csv", index=False)

    # 4. sensitivity analyses
    sens = []
    for aid, (X, y) in xy.items():
        variants = {"sample median normalised": median_normalise(X)}
        for label, drop in (("without glucose", cfg["glucose_features"]), ("without all sugars", cfg["sugar_features"])):
            present = [f for f in drop if f in X.columns]
            if present:
                variants[f"{label} ({len(present)} removed)"] = X.drop(columns=present)
        for label, Xv in variants.items():
            for m in ("LogisticRegression", "XGBoost"):
                r = run_cv(m, Xv, y)["metrics"]
                sens.append({"analysis_id": aid, "variant": label, "model": m, "n_features": Xv.shape[1],
                             "roc_auc": r["roc_auc"],
                             "primary_roc_auc": results[aid][1][m]["metrics"]["roc_auc"]})
                log.info("sensitivity %s %s %s %.3f", aid, label, m, r["roc_auc"])
    sens = pd.DataFrame(sens)
    sens.to_csv(TABLES / "SENSITIVITY_ANALYSES.csv", index=False)

    # 5. PLS-DA and univariate
    pls_rows, vips, screens = [], {}, []
    for aid, (X, y) in xy.items():
        p = dict(cached("plsda", (X, y, cfg["cv"], cfg["seed"], cfg["n_permutations"]),
                        lambda: run_plsda(X, y, cfg)))
        vips[aid] = p.pop("vip")
        pls_rows.append({"analysis_id": aid, **p})
        screens.append(screen(X, y).assign(analysis_id=aid))
        log.info("%s PLS-DA AUC %.3f p=%.4f", aid, p["nested_cv_auc"], p["permutation_p"])
    pls = pd.DataFrame(pls_rows)
    pls.to_csv(TABLES / "PLSDA_RESULTS.csv", index=False)
    bio = pd.concat(screens, ignore_index=True)
    bio["q_bh_all"] = multipletests(bio.p_value, method="fdr_bh")[1]

    # 6. explainability
    importance, stability, shap_items, cases = [], [], {}, []
    for aid, (X, y) in xy.items():
        models = results[aid][1]
        frame = pd.DataFrame({"analysis_id": aid, "feature": X.columns})
        frame["lasso_selection_freq"] = (models["LASSO"]["weights"] != 0).mean().values
        frame["lasso_mean_coef"] = models["LASSO"]["weights"].mean().values
        frame["logreg_mean_coef"] = models["LogisticRegression"]["weights"].mean().values
        frame["rf_mean_importance"] = models["RandomForest"]["weights"].mean().values
        frame["lgbm_mean_splits"] = models["LightGBM"]["weights"].mean().values
        frame["xgb_mean_importance"] = models["XGBoost"]["weights"].mean().values
        frame["plsda_vip"] = [vips[aid][f] for f in X.columns]
        if models["XGBoost"]["metrics"]["auc_ci_low"] >= cfg["shap_min_auc_ci_low"]:
            sh = cached("shap", (X, y, cfg["cv"], cfg["seed"]), lambda: oof_shap(X, y, cfg))
            saved = pd.DataFrame(sh["values"], index=X.index, columns=X.columns)
            saved.to_csv(TABLES / f"SHAP_VALUES_{aid}.csv.gz", float_format="%.5f")
            frame["shap_mean_abs"], frame["shap_fold_sd"] = sh["mean_abs"], sh["fold_sd"]
            stability.append({"analysis_id": aid, **sh["stability"]})
            logX = pd.DataFrame(safe_log(X), columns=X.columns, index=X.index)
            shap_items[aid] = (sh["values"], logX)
            margin = sh["base"] + sh["values"].sum(axis=1)
            picks = {"most confident T2DM": np.where(y == 1, margin, -np.inf).argmax(),
                     "lowest-scoring T2DM": np.where(y == 1, margin, np.inf).argmin(),
                     "highest-scoring control": np.where(y == 0, margin, -np.inf).argmax()}
            cases += [(f"{aid} {X.index[i]}: {k} (log-odds {margin[i]:+.2f})", sh["values"][i], X.columns)
                      for k, i in picks.items()]
        else:
            log.info("%s: SHAP skipped, model performance too low to interpret", aid)
        importance.append(frame)
    importance = pd.concat(importance, ignore_index=True)
    importance.to_csv(TABLES / "FEATURE_IMPORTANCE.csv", index=False)
    stability = pd.DataFrame(stability)
    stability.to_csv(TABLES / "SHAP_STABILITY.csv", index=False)
    if shap_items:
        plots.shap_figure(shap_items, names, FIGURES / "SHAP_SUMMARY.png")
        plots.individual_figure(cases, FIGURES / "SHAP_INDIVIDUAL.png")

    # 7. biomarker table
    bio = bio.merge(importance[["analysis_id", "feature", "lasso_selection_freq", "plsda_vip"]
                               + (["shap_mean_abs"] if "shap_mean_abs" in importance else [])],
                    on=["analysis_id", "feature"])
    literature = yaml.safe_load((ROOT / "config" / "literature.yaml").read_text(encoding="utf-8"))
    known = {n.lower(): e for e in literature for n in e["names"]}
    bio["previously_reported"] = [known.get(f.lower(), {}).get("ref", "") for f in bio.feature]
    bio["direction_agrees_with_literature"] = [
        "" if f.lower() not in known else
        ("yes" if (auc > 0.5) == (known[f.lower()]["direction"] == "up") else "no")
        for f, auc in zip(bio.feature, bio.single_feature_auc)]
    bio["statistically_significant"] = bio.q_bh_all < 0.05
    candidate = bio.statistically_significant & (bio.lasso_selection_freq >= 0.8) & (bio.rank_biserial.abs() >= 0.3)
    bio["category"] = np.select(
        [bio.feature.isin(cfg["glucose_features"]), candidate, bio.statistically_significant],
        ["diagnostic proxy (not a biomarker)", "exploratory candidate", "statistically significant only"],
        default="not significant")
    bio["independently_validated"] = "no"
    bio.sort_values("q_bh_all").to_csv(TABLES / "BIOMARKER_RESULTS.csv", index=False)

    # 8. pathways
    lipids = lipid_classes(bio[bio.analysis_id == "AN005564"])
    lipids.to_csv(TABLES / "LIPID_CLASS_ENRICHMENT.csv", index=False)
    pathways = pd.DataFrame()
    try:
        ref = load_reference(ROOT / "data" / "reference")
        small = bio[bio.analysis_id != "AN005564"]
        mapping = map_features(sorted(set(small.feature)), ref)
        mapping.to_csv(TABLES / "KEGG_MAPPING.csv", index=False)
        significant = set(small.loc[small.statistically_significant & (small.rank_biserial.abs() >= 0.3), "feature"])
        pathways = enrich(mapping, significant, ref)
        pathways.to_csv(TABLES / "PATHWAY_ANALYSIS.csv", index=False)
        log.info("KEGG mapped %d of %d features", mapping.kegg_id.notna().sum(), len(mapping))
    except Exception as exc:  # network or reference format problem: report, do not invent results
        log.error("pathway analysis not performed: %s", exc)

    # 9. M4 secondary run (read-only)
    m4 = pd.read_csv(cfg["m4_clean_matrix"]).set_index("sample_id")
    Xm, ym = m4.drop(columns="label"), m4.label.astype(int).values
    for m in MODEL_NAMES:
        for use_log in (False, True):
            kind = "linear" if m in ("LogisticRegression", "LASSO", "SVM") else "ensemble"
            n_perm = cfg["m4_permutations"][kind]
            r = cached(f"m4-{m}-{use_log}", (Xm, ym, cfg["seed"], cfg["n_bootstrap"], n_perm),
                       lambda: loocv_fixed(m, Xm, ym, cfg, log=use_log, n_permutations=n_perm))["metrics"]
            comparison.append({"dataset": "ST000816", "analysis_id": "M4 baseline",
                               "preprocessing": "log10" if use_log else "raw", **r})
            log.info("M4 %s log=%s AUC %.3f p=%.3f", m, use_log, r["roc_auc"], r["permutation_p"])
    comparison = pd.DataFrame(comparison)
    comparison.to_csv(TABLES / "MODEL_COMPARISON.csv", index=False)

    changed = [p for p, h in hashes_before.items() if sha256(p) != h]
    log.info("protected M4 files checked: %d, changed: %d", len(hashes_before), len(changed))
    assert not changed, changed

    make_report.main()
    (REPORTS / "run_config.json").write_text(json.dumps(cfg, default=str, indent=2), encoding="utf-8")
    log.info("done")


if __name__ == "__main__":
    main()
