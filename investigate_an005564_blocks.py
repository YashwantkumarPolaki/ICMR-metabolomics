"""Follow-up to the sample plots: T2DM samples in AN005564 fall into two abundance populations. Diagnostic only.

The split was noticed by looking at the data (post hoc). The cut is the 5th percentile of the control medians."""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from src.utils import OUT, PROCESSED, TABLES

DEST = OUT / "investigations" / "AN005564"


def main():
    target = DEST / "BLOCK_STRUCTURE.csv"
    if target.exists():
        raise SystemExit(f"{target} already exists")
    panels = {}
    for aid in ("AN005559", "AN005560", "AN005561", "AN005564"):
        df = pd.read_csv(PROCESSED / aid / "clean_matrix.csv", index_col=0)
        panels[aid] = (df.drop(columns="phenotype").median(axis=1), df.phenotype)
    med, group = panels["AN005564"]
    cut = med[group != "T2DM"].quantile(0.05)
    number = med.index.to_series().str.extract(r"(\d+)")[0].astype(int)
    subset = pd.Series(np.where(group != "T2DM", "control", np.where(med < cut, "T2DM low", "T2DM control-level")),
                       index=med.index)
    oof = pd.read_csv(TABLES / "OOF_PREDICTIONS.csv")
    rows = []
    for name in ("control", "T2DM low", "T2DM control-level"):
        ids = subset.index[subset == name]
        row = {"subset": name, "n": len(ids), "sample_number_min": number[ids].min(),
               "sample_number_median": number[ids].median(), "sample_number_max": number[ids].max()}
        for aid, (m, _) in panels.items():
            row[f"median_abundance_{aid}"] = m.loc[ids].median()
        if name != "control":
            keep = subset.isin(["control", name])
            for aid in panels:  # saved out-of-fold scores of the primary logistic regression, not refitted
                p = oof[(oof.analysis_id == aid) & (oof.model == "LogisticRegression")].set_index("sample_id")
                p = p.loc[keep.index[keep]]
                row[f"primary_LR_auc_vs_control_{aid}"] = roc_auc_score(p.true_label, p.mean_rank_score)
        rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(target, index=False)
    print(f"cut: AN005564 sample median {cut:.4f}")
    print(out.T.to_string())
    t2 = pd.DataFrame({"n": number[group == "T2DM"], "low": med[group == "T2DM"] < cut}).sort_values("n")
    print("changes between low and control-level along T2DM sample number:", int(t2.low.astype(int).diff().abs().sum()))
    print("control-level T2DM sample numbers:", t2.n[~t2.low].tolist())


if __name__ == "__main__":
    main()
