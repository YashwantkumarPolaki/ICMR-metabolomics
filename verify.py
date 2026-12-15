"""Independent checks of the finished run: originals untouched, results reproducible, saved models usable,
agreement with the separately written differential analysis."""
import hashlib

import joblib
import numpy as np
import pandas as pd

from src.evaluation.nested_cv import nested_cv
from src.utils import MODELS, PROCESSED, REPORTS, ROOT, TABLES, load_config, sha256


def main():
    cfg, rows = load_config(), []

    def check(name, ok, detail):
        rows.append({"check": name, "result": "PASS" if ok else "FAIL", "detail": detail})

    # 1. originals and earlier results unchanged
    changed, total = [], 0
    for line in (ROOT / "data" / "original_files.sha256").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        name = name.lstrip("*")
        path = ROOT.parent / name
        total += 1
        if not path.is_file() or sha256(path) != digest:
            changed.append(name)
    check("original and earlier files unchanged", not changed, f"{total} files; changed: {changed or 'none'}")

    # 2. refit one analysis without checkpoints and compare with the saved table
    comp = pd.read_csv(TABLES / "MODEL_COMPARISON.csv")
    df = pd.read_csv(PROCESSED / "AN005561" / "clean_matrix.csv", index_col=0)
    X, y = df.drop(columns="phenotype"), (df.phenotype == cfg["positive_label"]).astype(int).values
    for m in ("LogisticRegression", "XGBoost", "LightGBM"):
        saved = comp[(comp.analysis_id == "AN005561") & (comp.model == m)].roc_auc.iloc[0]
        again = nested_cv(m, X, y, cfg)["metrics"]["roc_auc"]
        check(f"refit AN005561 {m}", abs(saved - again) < 1e-6, f"saved {saved:.6f}, refit {again:.6f}")

    # 3. saved models load and score
    files = sorted(MODELS.glob("*.joblib"))
    bad = []
    for f in files:
        art = joblib.load(f)
        data = pd.read_csv(PROCESSED / art["analysis_id"] / "clean_matrix.csv", index_col=0)
        if len(art["model"].predict(data[art["features"]])) != len(data):
            bad.append(f.name)
    check("saved models load and score", bool(files) and not bad, f"{len(files)} models; failures: {bad or 'none'}")

    # 4. compare with the independently written differential analysis, if present
    other = ROOT.parent / "External_Datasets/T2DM/ST003390/differential_analysis/ALL_PANELS_differential_results.csv"
    if other.is_file():
        a = pd.read_csv(other).rename(columns={"panel": "analysis_id", "metabolite": "feature"})
        b = pd.read_csv(TABLES / "BIOMARKER_RESULTS.csv")
        m = a.merge(b, on=["analysis_id", "feature"], suffixes=("_other", ""))
        same = len(m) == len(a) == len(b) and np.allclose(m.p_value_other, m.p_value, rtol=1e-8, atol=0) \
            and np.allclose(m.FDR_global, m.q_bh_all, rtol=1e-8, atol=0)
        check("p and global FDR agree with separate script", same,
              f"{len(m)} of {len(a)} matched; q<0.05: {(a.FDR_global < 0.05).sum()} vs {(b.q_bh_all < 0.05).sum()}")

    out = pd.DataFrame(rows)
    out.to_csv(REPORTS / "VERIFICATION.csv", index=False)
    print(out.to_string(index=False))
    raise SystemExit(int((out.result == "FAIL").any()))


if __name__ == "__main__":
    main()
