"""Integration tests over the finished run: saved models, dashboard data sources and validation records.
They read real outputs and skip when those are absent."""
import joblib
import numpy as np
import pandas as pd
import pytest

import predict
from src.utils import MODELS, PROCESSED, REPORTS, TABLES, load_config

MODEL_FILES = sorted(MODELS.glob("*.joblib"))


def saved_inputs(art):
    df = pd.read_csv(PROCESSED / art["analysis_id"] / "clean_matrix.csv", index_col=0)
    return df.drop(columns="phenotype")


def test_scoring_matches_every_saved_model():
    if not MODEL_FILES:
        pytest.skip("no saved models")
    excluded = load_config().get("excluded_from_interpretation", {})
    for f in MODEL_FILES:
        art = joblib.load(f)
        X = saved_inputs(art)
        out, model = predict.score(f, X), art["model"]
        direct = model.predict_proba(X[art["features"]])[:, 1] if hasattr(model, "predict_proba") \
            else model.decision_function(X[art["features"]])
        assert np.allclose(out.model_score, direct), f.name
        assert (out.predicted_class == art["positive_label"]).tolist() == model.predict(X[art["features"]]).astype(
            bool).tolist(), f.name
        assert ("warning" in out) == (art["analysis_id"] in excluded), f.name
        shuffled = predict.score(f, X[X.columns[::-1]])
        assert np.allclose(shuffled.model_score, out.model_score), f"{f.name}: column order changes the score"


def test_logistic_score_matches_hand_calculation():
    f = MODELS / "AN005561_LogisticRegression.joblib"
    if not f.is_file():
        pytest.skip("model not saved")
    art = joblib.load(f)
    X = saved_inputs(art)
    steps = art["model"].named_steps
    v = X[art["features"]].to_numpy(float)
    v = np.where(np.isnan(v), steps["impute"].statistics_, v)[:, steps["variance"].get_support()]
    if "log" in steps:
        v = np.log10(v + 1e-6)
    z = (v - steps["scale"].mean_) / steps["scale"].scale_
    logit = z @ steps["clf"].coef_.ravel() + steps["clf"].intercept_[0]
    assert np.allclose(predict.score(f, X).model_score, 1 / (1 + np.exp(-logit)))


def shown(app, columns):
    """The first displayed table that has all the given columns."""
    return next(d.value for d in app.dataframe if set(columns) <= set(d.value.columns))


def test_dashboard_tables_equal_their_source_files():
    from streamlit.testing.v1 import AppTest

    from src.utils import ROOT
    if not (TABLES / "dcd" / "DCD_MODELS.csv").is_file():
        pytest.skip("results not generated")
    app = AppTest.from_file(str(ROOT / "dashboard.py"), default_timeout=300)
    app.run()
    pick = lambda s: app.sidebar.radio[0].set_value(s).run()

    pick("Machine learning")
    comp = pd.read_csv(TABLES / "MODEL_COMPARISON.csv")
    view = shown(app, ["model", "roc_auc", "dataset"])
    ref = comp[comp.dataset == view.dataset.iloc[0]]
    assert len(view) == len(ref) and np.allclose(view.roc_auc, ref.roc_auc)

    pick("Metabolite analysis")
    bio = pd.read_csv(TABLES / "BIOMARKER_RESULTS.csv")
    view = shown(app, ["feature", "q_bh_all", "interpretation"])
    ref = bio[(bio.q_bh_all <= 0.05) & (bio.rank_biserial.abs() >= 0.3)]
    assert len(view) == len(ref)
    assert set(view.analysis_id[view.interpretation != "exploratory"]) <= set(
        load_config().get("excluded_from_interpretation", {}))
    assert any("excluded from biological interpretation" in w.value for w in app.warning)

    pick("Exploratory heart tissue")
    ref = pd.read_csv(TABLES / "dcd" / "DCD_MODELS.csv")
    assert np.allclose(shown(app, ["model", "permutation_p"]).roc_auc, ref.roc_auc)
    assert any("not blood-based" in w.value for w in app.warning)


def test_dashboard_fixed_statements_match_the_data():
    f = TABLES / "dcd" / "DCD_SEX_BALANCE.csv"
    if not f.is_file():
        pytest.skip("results not generated")
    s = pd.read_csv(f)
    s = s[(s.analysis_id == "AN005362") & (s.contrast == "diabetes_within_ICM")].set_index("group")
    assert sorted((s.male + s.female).tolist()) == [14, 16]
    v = pd.read_csv(REPORTS / "DATASET_VALIDATION_REPORT.csv").set_index("analysis_id")
    assert v.n_samples_with_data.max() == 300


@pytest.mark.parametrize("name", ["RESULT_VALIDATION", "DCD_RESULT_VALIDATION", "VERIFICATION"])
def test_validation_record_has_no_failures(name):
    f = REPORTS / f"{name}.csv"
    if not f.is_file():
        pytest.skip("not run")
    assert not (pd.read_csv(f).result == "FAIL").any()
