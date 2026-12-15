"""Validate the exploratory heart-tissue results: source files, recomputed statistics, checkpoints, LOOCV
reruns and one full repeat of a permutation test.

Writes outputs/reports/DCD_RESULT_VALIDATION.csv. PASS/FAIL are checks; FLAG is a scientific caveat to report."""
import joblib
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests

import run_dcd
from src.evaluation.metrics import classification_metrics
from src.evaluation.nested_cv import _loo_auc, loocv_fixed
from src.ingestion.mwtab import abundance_matrix, read_mwtab, sample_metadata
from src.models.zoo import MODEL_NAMES
from src.preprocessing.clean import clean_matrix
from src.utils import FIGURES, REPORTS, TABLES, cache_path, load_config, require_memory, sha256

ROWS = []


def check(area, name, ok, detail="", level="FAIL"):
    ROWS.append({"area": area, "check": name, "result": "PASS" if ok else level, "detail": detail})


def main():
    cfg, out = load_config(), TABLES / "dcd"
    val, diff, sexes, models = (pd.read_csv(out / f"DCD_{n}.csv") for n in
                                ("VALIDATION", "DIFFERENTIAL", "SEX_BALANCE", "MODELS"))
    for n, t in (("validation", val), ("differential", diff), ("sex balance", sexes), ("models", models)):
        check("labelling", f"{n} table is labelled exploratory heart tissue",
              bool((t.analysis_label == run_dcd.LABEL).all()))

    data, meta = {}, {}
    for aid in run_dcd.ANALYSES:
        path = run_dcd.SOURCE / f"{aid}.json"
        doc = read_mwtab(path)
        data[aid] = clean_matrix(abundance_matrix(doc))
        meta[aid] = sample_metadata(doc).set_index("sample_id").reindex(data[aid].index)
        row = val.set_index("analysis_id").loc[aid]
        check("source", f"{aid}: file hash, sample and feature counts match",
              row.sha256 == sha256(path) and (row.n_samples, row.n_features) == data[aid].shape)

    # sex balance and differential results, recomputed from the source files
    for r in sexes.itertuples():
        case, control, _ = run_dcd.CONTRASTS[r.contrast]
        s = meta[r.analysis_id].sex[meta[r.analysis_id].condition == (case if r.group == "case" else control)]
        if (int((s == "M").sum()), int((s == "F").sum())) != (r.male, r.female):
            check("sex", f"{r.analysis_id} {r.contrast} {r.group}", False)
    check("sex", "sex counts recomputed", not any(x["area"] == "sex" for x in ROWS))
    p = []
    for r in diff.itertuples():
        case, control, _ = run_dcd.CONTRASTS[r.contrast]
        m, X = meta[r.analysis_id], data[r.analysis_id]
        keep = m.condition.isin([case, control])
        if r.sex_subset == "male only":
            keep &= m.sex == "M"
        v, c = X.loc[keep, r.feature], m.condition[keep]
        p.append(stats.mannwhitneyu(v[c == case].dropna(), v[c == control].dropna()).pvalue)
    q = pd.Series(np.nan, index=diff.index)
    for _, idx in diff.groupby(["contrast", "sex_subset"]).groups.items():
        q.loc[idx] = multipletests(np.asarray(p)[idx], method="fdr_bh")[1]
    check("differential", "p and q values recomputed from the source matrices",
          np.allclose(p, diff.p_value) and np.allclose(q, diff.q_bh), f"{len(diff)} tests")
    for (contrast, subset), g in diff.groupby(["contrast", "sex_subset"]):
        check("differential", f"{contrast} ({subset}): any feature survives correction",
              bool((g.q_bh < 0.05).any()), f"{(g.q_bh < 0.05).sum()} of {len(g)}, smallest q {g.q_bh.min():.3f}",
              level="FLAG")

    # models: rebuild the inputs exactly as run_dcd does, then compare with checkpoints and LOOCV reruns
    case, control, _ = run_dcd.CONTRASTS["diabetes_within_ICM"]
    inputs = {}
    for study in sorted(set(run_dcd.ANALYSES.values())):
        aids = [a for a, s in run_dcd.ANALYSES.items() if s == study]
        common = data[aids[0]].index.intersection(data[aids[1]].index)
        X = pd.concat([data[a].loc[common].add_prefix(f"{a}__") for a in aids], axis=1)
        m = meta[aids[0]].loc[common]
        keep = m.condition.isin([case, control])
        inputs[study.split()[0]] = X[keep], (m.condition[keep] == case).astype(int).values
    check("models", "one row per study and model", len(models) == len(inputs) * len(MODEL_NAMES), f"{len(models)}")
    for r in models.itertuples():
        X, y = inputs[r.dataset]
        kind = "linear" if r.model in ("LogisticRegression", "LASSO", "SVM") else "ensemble"
        n_perm = cfg["m4_permutations"][kind]
        tag = f"{r.dataset} {r.model}"
        path = cache_path(f"dcd-{r.model}", (X, y, cfg["seed"], cfg["n_bootstrap"], n_perm))
        check("models", f"{tag}: checkpoint matches the current inputs and code", path.is_file())
        if not path.is_file():
            continue
        saved = joblib.load(path)
        again = classification_metrics(y, saved["vote"])
        check("models", f"{tag}: AUC and confusion counts recomputed from saved predictions",
              np.isclose(roc_auc_score(y, saved["score"]), r.roc_auc)
              and all(again[k] == getattr(r, k) for k in ("tn", "fp", "fn", "tp")) and len(y) == r.n_samples)
        require_memory(f"LOOCV rerun {tag}")
        auc = _loo_auc(r.model, X, y, cfg["seed"], True)[0]
        check("models", f"{tag}: LOOCV rerun reproduces the AUC", np.isclose(auc, r.roc_auc),
              f"saved {r.roc_auc:.4f}, rerun {auc:.4f}")
        k = r.permutation_p * (1 + r.n_permutations) - 1
        check("permutation", f"{tag}: p is (1+k)/(1+N) with the configured N",
              bool(np.isclose(k, round(k)) and k > -1e-9 and r.n_permutations == n_perm),
              f"p={r.permutation_p:.4f}, N={r.n_permutations}")

    models["q_bh_models"] = multipletests(models.permutation_p, method="fdr_bh")[1]
    best = models.loc[models.permutation_p.idxmin()]
    check("permutation", "a model stays below 0.05 after correcting for all heart-tissue models",
          bool((models.q_bh_models < 0.05).any()),
          f"smallest p {best.permutation_p:.3f} ({best.dataset} {best.model}), q {models.q_bh_models.min():.3f} "
          f"over {len(models)} models", level="FLAG")
    X, y = inputs[best.dataset]
    require_memory("permutation repeat")
    r = loocv_fixed(best.model, X, y, cfg, n_permutations=int(best.n_permutations))["metrics"]
    check("permutation", f"{best.dataset} {best.model}: smallest p reproduced by a full repeat",
          np.isclose(r["permutation_p"], best.permutation_p), f"saved {best.permutation_p:.4f}, "
          f"repeat {r['permutation_p']:.4f}")

    figure = FIGURES / "dcd" / "DCD_PCA_diabetes_within_ICM.png"
    check("figures", "PCA figure written", figure.is_file() and figure.stat().st_size > 1000)
    male = sexes[(sexes.contrast == "diabetes_within_ICM") & (sexes.analysis_id == "AN005362")]
    check("confounding", "sexes are balanced between groups", male.female.nunique() == 1,
          "; ".join(f"{r.group}: {r.male} M / {r.female} F" for r in male.itertuples()), level="FLAG")
    check("scope", "results apply to blood-based or early detection", False,
          "end-stage myocardial tissue only; no blood samples analysed", level="FLAG")

    res = pd.DataFrame(ROWS)
    res.to_csv(REPORTS / "DCD_RESULT_VALIDATION.csv", index=False)
    print(res.to_string(index=False))
    raise SystemExit(int((res.result == "FAIL").any()))


if __name__ == "__main__":
    main()
