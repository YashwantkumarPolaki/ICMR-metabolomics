"""Validate the finished result tables: internal consistency, independent recomputation and leakage tests.

Writes outputs/reports/RESULT_VALIDATION.csv. PASS/FAIL are checks; FLAG is a scientific caveat to report."""
import numpy as np
import pandas as pd
import shap
from scipy import stats
from scipy.stats import hypergeom
from sklearn.model_selection import StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight
from statsmodels.stats.multitest import multipletests

from src.evaluation.metrics import classification_metrics
from src.evaluation.nested_cv import _fit_fold
from src.explainability.shap_analysis import oof_shap
from src.models.zoo import MODEL_NAMES, make_model
from src.preprocessing.clean import IS_PATTERN
from src.utils import PROCESSED, REPORTS, TABLES, load_config, require_memory

ROWS = []


def check(area, name, ok, detail="", level="FAIL"):
    ROWS.append({"area": area, "check": name, "result": "PASS" if ok else level, "detail": detail})


def table(name):
    return pd.read_csv(TABLES / f"{name}.csv")


def main():
    cfg = load_config()
    comp, oof, bio = table("MODEL_COMPARISON"), table("OOF_PREDICTIONS"), table("BIOMARKER_RESULTS")
    xy = {}
    for aid in cfg["analyses"]:
        df = pd.read_csv(PROCESSED / aid / "clean_matrix.csv", index_col=0)
        if df.phenotype.nunique() == 2:
            xy[aid] = (df.drop(columns="phenotype"), (df.phenotype == cfg["positive_label"]).astype(int).values)
    main_rows, m4_rows = comp[comp.dataset == cfg["study_id"]], comp[comp.dataset == "ST000816"]

    # 1. tables
    check("tables", "model comparison has one row per analysis and model",
          len(main_rows) == len(xy) * len(MODEL_NAMES) and len(m4_rows) == 2 * len(MODEL_NAMES),
          f"{len(main_rows)} ST003390, {len(m4_rows)} M4")
    metric_cols = ["roc_auc", "auc_ci_low", "auc_ci_high", "accuracy", "sensitivity", "specificity", "f1"]
    check("tables", "metrics are finite and within [0, 1]",
          bool(comp[metric_cols].apply(lambda c: c.between(0, 1)).all().all()))
    check("tables", "confusion counts add up to the sample size",
          bool((comp[["tn", "fp", "fn", "tp"]].sum(axis=1) == comp.n_samples).all()))
    wrong = []
    for _, r in main_rows.iterrows():
        p = oof[(oof.analysis_id == r.analysis_id) & (oof.model == r.model)]
        again = classification_metrics(p.true_label, p.majority_vote)
        y = xy[r.analysis_id][1]
        if len(p) != len(y) or p.sample_id.duplicated().any() or \
                any(again[k] != r[k] for k in ("tn", "fp", "fn", "tp")):
            wrong.append(f"{r.analysis_id}/{r.model}")
    check("tables", "one out-of-fold prediction per sample; confusion counts recomputed", not wrong, str(wrong))
    p_again, keys = [], []
    for _, r in bio.iterrows():
        X, y = xy[r.analysis_id]
        keys.append(r.feature in X.columns)
        p_again.append(stats.mannwhitneyu(X[r.feature][y == 1].dropna(), X[r.feature][y == 0].dropna()).pvalue)
    check("tables", "biomarker p and q values recomputed from the matrices",
          all(keys) and np.allclose(p_again, bio.p_value, rtol=1e-8, atol=0)
          and np.allclose(multipletests(p_again, method="fdr_bh")[1], bio.q_bh_all, rtol=1e-8, atol=0),
          f"{len(bio)} features")
    check("tables", "no biomarker is marked independently validated", bool((bio.independently_validated == "no").all()))

    # 2. leakage
    check("leakage", "models receive every feature (no label-based preselection)",
          all(r.n_features == xy[r.analysis_id][0].shape[1] for _, r in main_rows.iterrows()))
    for aid, (X, y) in xy.items():
        dup = int(X.duplicated().sum())
        check("leakage", f"{aid}: no two samples have identical profiles", dup == 0, f"{dup} duplicates")
    X, y = xy["AN005561"]
    tr, te = next(StratifiedKFold(cfg["cv"]["outer_splits"], shuffle=True, random_state=cfg["seed"]).split(X, y))
    corrupted = X.astype(float).copy()
    corrupted.iloc[te] = corrupted.iloc[te] * 1000 + 5
    for m in MODEL_NAMES:
        require_memory(f"leakage test {m}")
        a = _fit_fold(m, X.astype(float), y, tr, te, cfg["seed"], cfg["cv"]["inner_splits"], True)
        b = _fit_fold(m, corrupted, y, tr, te, cfg["seed"], cfg["cv"]["inner_splits"], True)
        same = a[4] == b[4] and (a[3] is None or np.allclose(a[3], b[3]))
        check("leakage", f"{m}: changing held-out rows leaves the fitted model unchanged", same, "AN005561, fold 1")
    check("leakage", "subject identifiers available to rule out repeated subjects", False,
          "not deposited; independence of samples is assumed", level="FLAG")

    # 3. permutation and sensitivity
    for name in ("PERMUTATION_TESTS", "PLSDA_RESULTS"):
        t = table(name)
        k = t.permutation_p * (1 + t.n_permutations) - 1
        check("permutation", f"{name}: p values are valid (1+k)/(1+N) and null AUC is near 0.5",
              bool(np.allclose(k, k.round()) and k.ge(-1e-9).all() and t.null_auc_mean.between(0.45, 0.55).all()),
              f"p={t.permutation_p.round(4).tolist()}")
    sens = table("SENSITIVITY_ANALYSES")
    ref = main_rows.set_index(["analysis_id", "model"]).roc_auc
    check("sensitivity", "primary AUC column matches the comparison table",
          np.allclose(sens.primary_roc_auc, [ref[(r.analysis_id, r.model)] for r in sens.itertuples()]))
    drop = sens.primary_roc_auc - sens.roc_auc
    check("sensitivity", "no variant lowers AUC by more than 0.05", bool((drop <= 0.05).all()),
          f"largest drop {drop.max():.3f} over {len(sens)} variants", level="FLAG")

    # 4. SHAP
    stability = table("SHAP_STABILITY").set_index("analysis_id")
    for aid, (X, y) in xy.items():
        path = TABLES / f"SHAP_VALUES_{aid}.csv.gz"
        if not path.is_file():
            check("shap", f"{aid}: SHAP values present", False, "skipped or missing", level="FLAG")
            continue
        saved = pd.read_csv(path, index_col=0)
        check("shap", f"{aid}: one finite value per sample and feature",
              saved.shape == X.shape and list(saved.columns) == list(X.columns) and bool(np.isfinite(saved).all().all()))
        require_memory(f"SHAP additivity {aid}")
        tr, te = next(StratifiedKFold(5, shuffle=True, random_state=cfg["seed"]).split(X, y))
        pipe, _ = make_model("XGBoost", cfg["seed"])
        pipe.fit(X.iloc[tr], y[tr], clf__sample_weight=compute_sample_weight("balanced", y[tr]))
        Z = pipe[:-1].transform(X.iloc[te])
        explainer = shap.TreeExplainer(pipe[-1])
        values = explainer.shap_values(Z)  # expected_value is only final after this call
        total = np.ravel(explainer.expected_value)[0] + values.sum(axis=1)
        gap = float(np.abs(total - pipe[-1].predict(Z, output_margin=True)).max())
        check("shap", f"{aid}: base value plus SHAP equals the model output", gap < 1e-3, f"max gap {gap:.2e}")
        s = stability.loc[aid].mean_spearman_between_folds
        check("shap", f"{aid}: feature ranking stable between folds (Spearman >= 0.5)", s >= 0.5, f"{s:.2f}",
              level="FLAG")
    require_memory("SHAP reproducibility")
    X, y = xy["AN005561"]
    again = oof_shap(X, y, cfg)["values"]
    saved = pd.read_csv(TABLES / "SHAP_VALUES_AN005561.csv.gz", index_col=0).values
    check("shap", "AN005561 SHAP values reproduced by recomputation", np.allclose(again, saved, atol=1e-4))

    # 4b. pathways
    path, mapping = table("PATHWAY_ANALYSIS"), table("KEGG_MAPPING")
    p = hypergeom.sf(path.significant_in_pathway - 1, path.background_size, path.n_significant,
                     path.measured_in_pathway)
    check("pathways", "p and q values recomputed from the counts",
          np.allclose(p, path.p_value) and np.allclose(multipletests(path.p_value, method="fdr_bh")[1], path.q_bh))
    hits = {h for cell in path.hits.dropna() for h in cell.split("; ")}
    small = bio[bio.analysis_id != "AN005564"]
    sig = set(small.feature[small.statistically_significant & (small.rank_biserial.abs() >= 0.3)])
    check("pathways", "every listed hit is a significant measured metabolite", hits <= sig, str(sorted(hits - sig)))
    mapped = mapping.dropna(subset=["kegg_id"])
    shared = mapped[mapped.kegg_id.duplicated(keep=False)].sort_values("kegg_id")
    check("pathways", "each KEGG compound is mapped from one feature name", shared.empty,
          "; ".join(f"{r.feature}={r.kegg_id}" for r in shared.itertuples()), level="FLAG")
    heuristic = mapped[mapped.match_type != "exact name"]
    check("pathways", "all mappings are exact-name matches", heuristic.empty,
          f"{len(heuristic)} of {len(mapped)} use an alias or an L-/D- prefix; not manually curated", level="FLAG")
    check("pathways", "at least one pathway is significant (q < 0.05)", bool((path.q_bh < 0.05).any()),
          f"smallest q {path.q_bh.min():.3f}", level="FLAG")

    # 5. scientific caveats
    validation = pd.read_csv(REPORTS / "DATASET_VALIDATION_REPORT.csv")
    for r in validation.itertuples():
        a = r.sample_median_abundance_auc
        if pd.notna(a):
            check("confounding", f"{r.analysis_id}: overall abundance does not separate the groups",
                  0.3 <= a <= 0.7, f"AUC of sample median abundance {a:.3f}", level="FLAG")
    m4 = pd.read_csv(cfg["m4_clean_matrix"]).drop(columns=["sample_id", "label"])
    standards = [c for c in m4.columns if IS_PATTERN.search(c)]
    check("M4", "no internal standard is used as a model feature", not standards,
          f"{len(standards)} of {m4.shape[1]} columns look like internal standards", level="FLAG")
    check("M4", "row count and feature count agree with the matrix",
          bool((m4_rows.n_features == m4.shape[1]).all() and (m4_rows.n_samples == len(m4)).all()),
          f"{len(m4)} samples, {m4.shape[1]} features")
    check("M4", "any model beats chance (permutation p < 0.05)", bool((m4_rows.permutation_p < 0.05).any()),
          f"AUC {m4_rows.roc_auc.min():.3f} to {m4_rows.roc_auc.max():.3f}; smallest p "
          f"{m4_rows.permutation_p.min():.3f}", level="FLAG")

    out = pd.DataFrame(ROWS)
    out.to_csv(REPORTS / "RESULT_VALIDATION.csv", index=False)
    print(out.to_string(index=False))
    raise SystemExit(int((out.result == "FAIL").any()))


if __name__ == "__main__":
    main()
