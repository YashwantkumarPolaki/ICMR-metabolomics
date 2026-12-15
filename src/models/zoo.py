"""Model definitions. Every data-dependent step sits inside the sklearn Pipeline, so it is fitted on
training folds only."""
import numpy as np
from lightgbm import LGBMClassifier
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import VarianceThreshold
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler
from sklearn.svm import SVC
from xgboost import XGBClassifier

MODEL_NAMES = ["LogisticRegression", "LASSO", "SVM", "RandomForest", "XGBoost", "LightGBM"]


def safe_log(X):
    # Stateless: the same value maps to the same output whatever else is in the data.
    return np.log10(np.asarray(X, dtype=float) + 1e-6)


def preprocessing(log=True):
    steps = [("impute", SimpleImputer(strategy="median")), ("variance", VarianceThreshold())]
    if log:
        steps.append(("log", FunctionTransformer(safe_log)))
    steps.append(("scale", StandardScaler()))
    return steps


def make_model(name, seed, log=True):
    """Return (pipeline, hyperparameter grid for the inner CV)."""
    if name == "LogisticRegression":
        clf = LogisticRegression(C=1.0, class_weight="balanced", max_iter=5000)
        grid = {"clf__C": [0.01, 0.1, 1.0]}
    elif name == "LASSO":
        clf = LogisticRegression(l1_ratio=1.0, solver="liblinear", class_weight="balanced", max_iter=5000,
                                 random_state=seed)
        grid = {"clf__C": [0.03, 0.1, 0.3, 1.0]}
    elif name == "SVM":
        clf = SVC(class_weight="balanced", random_state=seed)
        grid = {"clf__kernel": ["linear", "rbf"], "clf__C": [0.1, 1.0, 10.0]}
    elif name == "RandomForest":
        clf = RandomForestClassifier(n_estimators=300, class_weight="balanced", random_state=seed, n_jobs=1)
        grid = {"clf__max_features": ["sqrt", 0.1], "clf__min_samples_leaf": [1, 5]}
    elif name == "XGBoost":
        clf = XGBClassifier(n_estimators=200, max_depth=3, learning_rate=0.05, subsample=0.8,
                            colsample_bytree=0.8, random_state=seed, n_jobs=1, eval_metric="logloss")
        grid = {"clf__max_depth": [2, 3], "clf__learning_rate": [0.05, 0.1]}
    elif name == "LightGBM":
        clf = LGBMClassifier(n_estimators=200, num_leaves=7, learning_rate=0.05, min_child_samples=5,
                             class_weight="balanced", random_state=seed, n_jobs=1, verbosity=-1)
        grid = {"clf__num_leaves": [3, 7], "clf__learning_rate": [0.05, 0.1]}
    else:
        raise ValueError(name)
    return Pipeline(preprocessing(log) + [("clf", clf)]), grid
