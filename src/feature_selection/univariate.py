"""Mann-Whitney U with Benjamini-Hochberg FDR."""
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def screen(X, y):
    rows = []
    y = np.asarray(y)
    for col in X.columns:
        a, b = X.loc[y == 0, col].dropna(), X.loc[y == 1, col].dropna()
        if len(a) < 3 or len(b) < 3:
            continue
        u, p = stats.mannwhitneyu(b, a, alternative="two-sided")
        auc = u / (len(a) * len(b))
        m0, m1 = a.median(), b.median()
        rows.append({"feature": col, "n_control": len(a), "n_case": len(b), "median_control": m0,
                     "median_case": m1, "log2_fc_median": np.log2(m1 / m0) if m0 > 0 and m1 > 0 else np.nan,
                     "single_feature_auc": auc, "rank_biserial": 2 * auc - 1, "p_value": p})
    res = pd.DataFrame(rows)
    res["q_bh_within_analysis"] = multipletests(res.p_value, method="fdr_bh")[1]
    return res.sort_values("p_value").reset_index(drop=True)
