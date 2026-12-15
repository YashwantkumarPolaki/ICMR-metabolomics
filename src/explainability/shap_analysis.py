"""Out-of-fold SHAP values for XGBoost with fixed hyperparameters, plus a stability check."""
import numpy as np
import pandas as pd
import shap
from scipy.stats import spearmanr
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight

from ..models.zoo import make_model


def oof_shap(X, y, cfg):
    y, seed = np.asarray(y), cfg["seed"]
    splitter = RepeatedStratifiedKFold(n_splits=cfg["cv"]["outer_splits"], n_repeats=cfg["cv"]["outer_repeats"],
                                       random_state=seed)
    values, base, importance = np.zeros(X.shape), np.zeros(len(y)), []
    for tr, te in splitter.split(X, y):
        pipe, _ = make_model("XGBoost", seed)
        pipe.fit(X.iloc[tr], y[tr], clf__sample_weight=compute_sample_weight("balanced", y[tr]))
        kept = pipe.named_steps["variance"].get_support()
        explainer = shap.TreeExplainer(pipe.named_steps["clf"])
        sv = np.zeros((len(te), X.shape[1]))
        sv[:, kept] = explainer.shap_values(pipe[:-1].transform(X.iloc[te]))
        values[te] += sv / cfg["cv"]["outer_repeats"]
        base[te] += np.ravel(explainer.expected_value)[0] / cfg["cv"]["outer_repeats"]
        importance.append(np.abs(sv).mean(axis=0))
    imp = pd.DataFrame(importance, columns=X.columns)
    ranks = [spearmanr(imp.iloc[i], imp.iloc[j]).statistic for i in range(len(imp)) for j in range(i)]
    tops = [set(row.nlargest(10).index) for _, row in imp.iterrows()]
    jac = [len(a & b) / len(a | b) for i, a in enumerate(tops) for b in tops[:i]]
    return {"values": values, "base": base, "mean_abs": np.abs(values).mean(axis=0),
            "fold_sd": imp.std().values,
            "stability": {"mean_spearman_between_folds": float(np.mean(ranks)),
                          "mean_top10_jaccard": float(np.mean(jac))}}
