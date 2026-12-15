"""Repeated nested stratified cross-validation."""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import rankdata
from sklearn.model_selection import GridSearchCV, LeaveOneOut, RepeatedStratifiedKFold, StratifiedKFold
from sklearn.utils.class_weight import compute_sample_weight

from ..models.zoo import make_model
from .metrics import bootstrap_auc_ci, classification_metrics
from sklearn.metrics import roc_auc_score


def _scores(model, X):
    """Return (continuous score, predicted class)."""
    pred = model.predict(X)
    if hasattr(model, "predict_proba"):
        return model.predict_proba(X)[:, 1], pred
    return model.decision_function(X), pred


def _fit_fold(name, X, y, train, test, seed, inner_splits, log):
    pipe, grid = make_model(name, seed, log)
    search = GridSearchCV(pipe, grid, scoring="roc_auc", n_jobs=1,
                          cv=StratifiedKFold(inner_splits, shuffle=True, random_state=seed))
    fit_params = {}
    if name == "XGBoost":  # class imbalance: weights computed from the training labels only
        fit_params["clf__sample_weight"] = compute_sample_weight("balanced", y[train])
    search.fit(X.iloc[train], y[train], **fit_params)
    best = search.best_estimator_
    score, pred = _scores(best, X.iloc[test])
    clf, kept = best.named_steps["clf"], best.named_steps["variance"].get_support()
    weights = None
    if hasattr(clf, "coef_") and name != "SVM":
        weights = np.zeros(X.shape[1])
        weights[kept] = clf.coef_.ravel()
    elif hasattr(clf, "feature_importances_"):
        weights = np.zeros(X.shape[1])
        weights[kept] = clf.feature_importances_
    proba = best.predict_proba(X.iloc[test])[:, 1] if hasattr(best, "predict_proba") else None
    return test, score, pred, weights, search.best_params_, proba


def nested_cv(name, X, y, cfg, log=True):
    """X: DataFrame (samples x features); y: 0/1 array. Metrics use out-of-fold predictions only."""
    cv, seed = cfg["cv"], cfg["seed"]
    y = np.asarray(y)
    splitter = RepeatedStratifiedKFold(n_splits=cv["outer_splits"], n_repeats=cv["outer_repeats"],
                                       random_state=seed)
    folds = Parallel(n_jobs=cfg["n_jobs"])(
        delayed(_fit_fold)(name, X, y, tr, te, seed, cv["inner_splits"], log) for tr, te in splitter.split(X, y))
    n_rep, k = cv["outer_repeats"], cv["outer_splits"]
    scores, preds = np.zeros((n_rep, len(y))), np.zeros((n_rep, len(y)), dtype=int)
    probas = np.full((n_rep, len(y)), np.nan)
    for i, (test, score, pred, _, _, proba) in enumerate(folds):
        scores[i // k, test], preds[i // k, test] = score, pred
        if proba is not None:
            probas[i // k, test] = proba
    aucs = [roc_auc_score(y, s) for s in scores]
    mean_rank = np.mean([rankdata(s) / len(y) for s in scores], axis=0)
    vote = (preds.mean(axis=0) > 0.5).astype(int)
    lo, hi = bootstrap_auc_ci(y, mean_rank, cfg["n_bootstrap"], seed)
    result = {"model": name, "n_samples": len(y), "n_features": X.shape[1],
              "roc_auc": float(np.mean(aucs)), "roc_auc_sd_repeats": float(np.std(aucs)),
              "auc_ci_low": lo, "auc_ci_high": hi, **classification_metrics(y, vote),
              "cv": f"{n_rep}x{k}-fold nested"}
    weights = [f[3] for f in folds]
    return {"metrics": result, "score": mean_rank, "vote": vote,
            "weights": None if weights[0] is None else pd.DataFrame(weights, columns=X.columns),
            "params": [f[4] for f in folds],
            "proba": None if np.isnan(probas).all() else probas.mean(axis=0)}


def permutation_test(name, X, y, cfg, n_permutations):
    """Label permutation with fixed hyperparameters and stratified K-fold; returns observed AUC and p."""
    y, seed, k = np.asarray(y), cfg["seed"], cfg["cv"]["outer_splits"]

    def auc(labels):
        oof = np.zeros(len(labels))
        for tr, te in StratifiedKFold(k, shuffle=True, random_state=seed).split(X, labels):
            pipe, _ = make_model(name, seed)
            pipe.fit(X.iloc[tr], labels[tr])
            oof[te] = _scores(pipe, X.iloc[te])[0]
        return roc_auc_score(labels, oof)

    observed = auc(y)
    rng = np.random.default_rng(seed)
    null = np.array(Parallel(n_jobs=cfg["n_jobs"])(
        delayed(auc)(rng.permutation(y)) for _ in range(n_permutations)))
    return {"model": name, "observed_auc": observed, "null_auc_mean": null.mean(), "null_auc_max": null.max(),
            "n_permutations": n_permutations, "permutation_p": (1 + (null >= observed).sum()) / (1 + n_permutations)}


def fit_final(name, X, y, cfg):
    """Model fitted on all data for saving. Its performance estimate is the nested CV, not its training fit."""
    y, seed = np.asarray(y), cfg["seed"]
    pipe, grid = make_model(name, seed)
    search = GridSearchCV(pipe, grid, scoring="roc_auc",
                          cv=StratifiedKFold(cfg["cv"]["inner_splits"], shuffle=True, random_state=seed))
    kw = {"clf__sample_weight": compute_sample_weight("balanced", y)} if name == "XGBoost" else {}
    search.fit(X, y, **kw)
    return search.best_estimator_


def _loo_auc(name, X, y, seed, log):
    scores, preds = np.zeros(len(y)), np.zeros(len(y), dtype=int)
    for tr, te in LeaveOneOut().split(X):
        pipe, _ = make_model(name, seed, log)
        kw = {"clf__sample_weight": compute_sample_weight("balanced", y[tr])} if name == "XGBoost" else {}
        pipe.fit(X.iloc[tr], y[tr], **kw)
        s, p = _scores(pipe, X.iloc[te])
        scores[te], preds[te] = s, p
    return roc_auc_score(y, scores), scores, preds


def loocv_fixed(name, X, y, cfg, log=True, n_permutations=0):
    """LOOCV with fixed, a-priori hyperparameters (for very small cohorts such as M4, n=20)."""
    y, seed = np.asarray(y), cfg["seed"]
    auc, scores, preds = _loo_auc(name, X, y, seed, log)
    lo, hi = bootstrap_auc_ci(y, scores, cfg["n_bootstrap"], seed)
    result = {"model": name, "n_samples": len(y), "n_features": X.shape[1], "roc_auc": auc,
              "auc_ci_low": lo, "auc_ci_high": hi, **classification_metrics(y, preds),
              "cv": "LOOCV, fixed hyperparameters"}
    if n_permutations:
        rng = np.random.default_rng(seed)
        perms = [rng.permutation(y) for _ in range(n_permutations)]
        null = Parallel(n_jobs=cfg["n_jobs"])(delayed(_loo_auc)(name, X, p, seed, log) for p in perms)
        null = np.array([n[0] for n in null])
        result.update(permutation_p=(1 + (null >= auc).sum()) / (1 + n_permutations), n_permutations=n_permutations)
    return {"metrics": result, "score": scores, "vote": preds}
