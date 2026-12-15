"""Correlation structure, batch assessment and calibration."""
import json

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform
from scipy.stats import rankdata
from sklearn.calibration import calibration_curve
from sklearn.metrics import brier_score_loss

from ..models.zoo import safe_log


def correlation(df, threshold=0.9):
    """Spearman correlation of log values after centring each group, so that case-control differences do not
    by themselves create correlation. Returns (matrix in clustered order, highly correlated pairs)."""
    X = df.drop(columns="phenotype")
    logX = pd.DataFrame(safe_log(X.fillna(X.median())), index=X.index, columns=X.columns)
    centred = logX - logX.groupby(df.phenotype).transform("median")
    ranks = np.column_stack([rankdata(centred[c]) for c in centred])
    r = np.corrcoef(ranks, rowvar=False)
    r = np.nan_to_num((r + r.T) / 2)
    np.fill_diagonal(r, 1.0)
    order = leaves_list(linkage(squareform(np.clip(1 - r, 0, 2), checks=False), method="average"))
    matrix = pd.DataFrame(r[np.ix_(order, order)], index=X.columns[order], columns=X.columns[order])
    i, j = np.where(np.triu(np.abs(r) >= threshold, 1))
    pairs = pd.DataFrame({"feature_a": X.columns[i], "feature_b": X.columns[j], "spearman_rho": r[i, j]})
    return matrix, pairs.sort_values("spearman_rho", ascending=False)


def batch_assessment(analysis_id, samples):
    """What can be said about batch effects from deposited metadata. No batch or run-order field is assumed."""
    rows = []
    raw_cols = [c for c in samples.columns if "raw" in c.lower()]
    files = sorted({str(v) for c in raw_cols for v in samples[c].dropna()})
    s = samples[samples.has_data & samples.phenotype.notna()] if "phenotype" in samples else samples
    number = pd.to_numeric(s.sample_id.astype(str).str.extract(r"(\d+)")[0], errors="coerce")
    for group, g in s.groupby("phenotype"):
        n = number.loc[g.index]
        corr = np.corrcoef(n, g.median_log10_abundance)[0, 1] if n.notna().all() and len(g) > 2 else np.nan
        rows.append({"analysis_id": analysis_id, "group": group, "n": len(g),
                     "median_log10_abundance": g.median_log10_abundance.median(),
                     "corr_sample_number_vs_abundance": corr, "batch_field": "none deposited",
                     "run_order_field": "none deposited", "distinct_raw_file_entries": len(files),
                     "raw_files": json.dumps(files[:8])})
    return rows


def calibration(y, proba, bins=10):
    frac, mean = calibration_curve(y, proba, n_bins=bins, strategy="quantile")
    return {"brier": brier_score_loss(y, proba), "mean_predicted": mean, "observed_fraction": frac}
