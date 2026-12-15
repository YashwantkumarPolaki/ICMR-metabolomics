"""Score new samples with a saved model. Research use only; not a diagnostic tool.

python predict.py outputs/models/AN005561_LogisticRegression.joblib samples.csv
"""
import argparse

import joblib
import pandas as pd

from src.ingestion.generic import load_table
from src.utils import load_config

DISCLAIMER = ("RESEARCH USE ONLY. Internally validated on one study; not externally validated; "
              "not for diagnosis or treatment decisions.")


def score(artifact_path, features):
    """features: DataFrame with every column the model was trained on, in the training units."""
    art = joblib.load(artifact_path)  # only load files this project wrote: joblib can execute code
    missing = [f for f in art["features"] if f not in features.columns]
    if missing:
        raise ValueError(f"{len(missing)} required features missing, e.g. {missing[:5]}")
    X, model = features[art["features"]], art["model"]
    out = pd.DataFrame(index=X.index)
    if hasattr(model, "predict_proba"):
        out["model_score"] = model.predict_proba(X)[:, 1]
        out["score_type"] = "uncalibrated class-weighted probability"
    else:
        out["model_score"] = model.decision_function(X)
        out["score_type"] = "decision value"
    out["predicted_class"] = [art["positive_label"] if p else "control" for p in model.predict(X)]
    why = load_config().get("excluded_from_interpretation", {}).get(art.get("analysis_id"))
    if why:
        out["warning"] = f"{art['analysis_id']} excluded from interpretation: {why}"
    return out


def main():
    ap = argparse.ArgumentParser(description=DISCLAIMER)
    ap.add_argument("model")
    ap.add_argument("csv", help="wide CSV with a sample_id column")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    X, _ = load_table(args.csv)
    result = score(args.model, X)
    print(DISCLAIMER)
    print(result.to_string())
    if args.out:
        result.to_csv(args.out)


if __name__ == "__main__":
    main()
