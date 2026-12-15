"""Read-only check of the checkpoints: every file must load, and each finished step must be found by its key.

Inputs are rebuilt exactly as run_pipeline.py builds them. Nothing is fitted."""
import gc

import joblib
import pandas as pd

from src.ingestion.download import ensure_analysis
from src.ingestion.mwtab import read_mwtab
from src.models.zoo import MODEL_NAMES
from src.preprocessing.clean import process
from src.utils import REPORTS, ROOT, cache_path, load_config
from run_pipeline import median_normalise


def main():
    cfg = load_config()
    xy = {}
    for aid in cfg["analyses"]:
        path, _ = ensure_analysis(aid, cfg, ROOT / "data" / "raw")
        df = process(read_mwtab(path), cfg["positive_label"], cfg["negative_label"])["clean"]
        if df.phenotype.nunique() == 2:
            xy[aid] = (df.drop(columns="phenotype"), (df.phenotype == cfg["positive_label"]).astype(int).values)

    steps = []  # (stage, analysis, label, inputs)
    for aid, (X, y) in xy.items():
        for m in MODEL_NAMES:
            steps.append(("nested CV", aid, f"nested-{m}", (X, y, cfg["cv"], cfg["seed"], cfg["n_bootstrap"])))
            steps.append(("final model", aid, f"final-{m}", (X, y, cfg["cv"], cfg["seed"])))
        steps.append(("permutation", aid, "permutation", (X, y, cfg["seed"], cfg["n_permutations"])))
        variants = {"median normalised": median_normalise(X)}
        for name, drop in (("without glucose", cfg["glucose_features"]), ("without sugars", cfg["sugar_features"])):
            present = [f for f in drop if f in X.columns]
            if present:
                variants[name] = X.drop(columns=present)
        for name, Xv in variants.items():
            for m in ("LogisticRegression", "XGBoost"):
                steps.append((f"sensitivity: {name}", aid, f"nested-{m}",
                              (Xv, y, cfg["cv"], cfg["seed"], cfg["n_bootstrap"])))
        steps.append(("PLS-DA", aid, "plsda", (X, y, cfg["cv"], cfg["seed"], cfg["n_permutations"])))
        steps.append(("SHAP", aid, "shap", (X, y, cfg["cv"], cfg["seed"])))

    rows, expected = [], set()
    for stage, aid, label, inputs in steps:
        path = cache_path(label, inputs)
        expected.add(path)
        rows.append({"stage": stage, "analysis_id": aid, "step": label, "file": path.name,
                     "status": "found" if path.is_file() else "not yet computed"})

    corrupt = []
    files = sorted((ROOT / "data" / "cache").glob("*.joblib"))
    for f in files:
        try:
            joblib.load(f)
        except Exception as exc:  # any load failure means the step must be recomputed
            corrupt.append(f"{f.name}: {type(exc).__name__}: {exc}")
        gc.collect()

    table = pd.DataFrame(rows)
    REPORTS.mkdir(parents=True, exist_ok=True)
    table.to_csv(REPORTS / "CHECKPOINT_VERIFICATION.csv", index=False)
    print(table.groupby(["stage", "status"]).size().to_string())
    print(f"checkpoint files: {len(files)}, unreadable: {len(corrupt)}, "
          f"not matching any expected ST003390 step: {len(set(files) - expected)}")
    for line in corrupt:
        print("UNREADABLE", line)
    # These stages had finished before the interruption: a miss means a resume would refit them.
    done = table.stage.isin(["nested CV", "final model", "permutation"])
    missing = table[done & (table.status != "found")]
    if len(missing):
        print("COMPLETED STEPS WITHOUT A CHECKPOINT\n" + missing.to_string(index=False))
    raise SystemExit(1 if corrupt or len(missing) else 0)


if __name__ == "__main__":
    main()
