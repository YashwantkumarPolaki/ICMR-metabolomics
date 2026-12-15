"""PLS-DA with nested cross-validation, permutation test and VIP scores."""
import numpy as np
from joblib import Parallel, delayed
from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.cross_decomposition import PLSRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GridSearchCV, StratifiedKFold, cross_val_predict
from sklearn.pipeline import Pipeline

from ..models.zoo import preprocessing


class PLSDA(ClassifierMixin, BaseEstimator):
    def __init__(self, n_components=2):
        self.n_components = n_components

    def fit(self, X, y):
        self.classes_ = np.array([0, 1])
        self.pls_ = PLSRegression(n_components=self.n_components, scale=False).fit(X, np.asarray(y, float))
        return self

    def decision_function(self, X):
        return np.ravel(self.pls_.predict(X)) - 0.5

    def predict(self, X):
        return (self.decision_function(X) > 0).astype(int)


def vip(pls):
    t, w, q = pls.x_scores_, pls.x_weights_, pls.y_loadings_
    ss = (t ** 2).sum(axis=0) * (q ** 2).sum(axis=0)
    wn = (w / np.linalg.norm(w, axis=0)) ** 2
    return np.sqrt(w.shape[0] * (wn @ ss) / ss.sum())


def run_plsda(X, y, cfg):
    y, seed = np.asarray(y), cfg["seed"]
    outer = StratifiedKFold(cfg["cv"]["outer_splits"], shuffle=True, random_state=seed)
    inner = StratifiedKFold(cfg["cv"]["inner_splits"], shuffle=True, random_state=seed)

    def pipe(n=2):
        return Pipeline(preprocessing() + [("clf", PLSDA(n))])

    nested = GridSearchCV(pipe(), {"clf__n_components": [1, 2, 3, 4]}, scoring="roc_auc", cv=inner)
    auc = roc_auc_score(y, cross_val_predict(nested, X, y, cv=outer, method="decision_function",
                                             n_jobs=cfg["n_jobs"]))

    def fixed_auc(labels):
        return roc_auc_score(labels, cross_val_predict(pipe(), X, labels, cv=outer, method="decision_function"))

    observed = fixed_auc(y)
    rng = np.random.default_rng(seed)
    null = np.array(Parallel(n_jobs=cfg["n_jobs"])(
        delayed(fixed_auc)(rng.permutation(y)) for _ in range(cfg["n_permutations"])))
    full = pipe().fit(X, y)
    scores = np.zeros(X.shape[1])
    scores[full.named_steps["variance"].get_support()] = vip(full.named_steps["clf"].pls_)
    return {"nested_cv_auc": auc, "fixed_2comp_auc": observed,
            "permutation_p": (1 + (null >= observed).sum()) / (1 + len(null)),
            "n_permutations": len(null), "null_auc_mean": null.mean(), "vip": dict(zip(X.columns, scores))}
