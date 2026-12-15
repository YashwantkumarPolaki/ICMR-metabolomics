"""Tests for CSV ingestion, saved-model scoring, checkpoints, correlation, DCD inputs and the dashboard.
Artificial fixtures only."""
import numpy as np
import pandas as pd
import pytest

import predict
from src import utils
from src.ingestion.generic import load_table, merge_modalities
from src.preprocessing import qc

from test_pipeline import CFG, signal_data


def test_csv_ingestion_and_validation(tmp_path):
    f = tmp_path / "a.csv"
    pd.DataFrame({"sample_id": ["a", "b"], "label": [0, 1], "m1": [1.0, 2.0]}).to_csv(f, index=False)
    X, y = load_table(f, label_column="label")
    assert list(X.columns) == ["m1"] and list(y) == [0, 1]
    pd.DataFrame({"sample_id": ["a", "a"], "m1": [1, 2]}).to_csv(f, index=False)
    with pytest.raises(ValueError):
        load_table(f)
    pd.DataFrame({"sample_id": ["a"], "m1": ["high"]}).to_csv(f, index=False)
    with pytest.raises(ValueError):
        load_table(f)


def test_modality_merge_keeps_only_shared_samples():
    a = pd.DataFrame({"x": [1, 2, 3]}, index=["s1", "s2", "s3"])
    b = pd.DataFrame({"x": [4, 5]}, index=["s2", "s3"])
    merged, dropped = merge_modalities({"clinical": a, "lipid": b})
    assert list(merged.columns) == ["clinical__x", "lipid__x"] and list(merged.index) == ["s2", "s3"]
    assert dropped == {"clinical": ["s1"], "lipid": []}


def test_saved_model_scores_and_rejects_missing_features(tmp_path):
    import joblib

    from src.evaluation.nested_cv import fit_final
    X, y = signal_data()
    path = tmp_path / "m.joblib"
    joblib.dump({"model": fit_final("LogisticRegression", X, y, CFG), "features": list(X.columns),
                 "positive_label": "T2DM"}, path)
    out = predict.score(path, X)
    assert out.model_score.between(0, 1).all() and (out.predicted_class == "T2DM").sum() > 0
    with pytest.raises(ValueError):
        predict.score(path, X.drop(columns="f0"))


def test_checkpoint_reuses_only_for_identical_inputs(tmp_path, monkeypatch):
    real = utils.ROOT
    monkeypatch.setattr(utils, "sha256", lambda p: "code")
    monkeypatch.setattr(utils, "ROOT", tmp_path)
    calls = []

    def step(v):
        return utils.cached("t", (v,), lambda: calls.append(v) or v * 2)

    assert (step(1), step(1), step(2)) == (2, 2, 4) and calls == [1, 2]
    assert real != tmp_path


def test_correlation_ignores_pure_group_shift():
    rng = np.random.default_rng(0)
    n = 80
    group = np.array(["Healthy Control", "T2DM"] * (n // 2))
    shift = np.where(group == "T2DM", 20.0, 1.0)
    base = rng.lognormal(0, 0.5, n)
    df = pd.DataFrame({"a": shift * rng.lognormal(0, 0.5, n), "b": shift * rng.lognormal(0, 0.5, n),
                       "c": base, "d": base * 2, "phenotype": group})
    matrix, pairs = qc.correlation(df)
    assert abs(matrix.loc["a", "b"]) < 0.4
    assert {tuple(sorted(p)) for p in pairs[["feature_a", "feature_b"]].values} == {("c", "d")}


def test_dashboard_every_section_renders():
    from streamlit.testing.v1 import AppTest
    app = AppTest.from_file(str(utils.ROOT / "dashboard.py"), default_timeout=120)
    app.run()
    assert not app.exception
    for section in app.sidebar.radio[0].options:
        app.sidebar.radio[0].set_value(section).run()
        assert not app.exception, section


def test_plsda_separates_signal():
    from src.biomarkers.plsda import run_plsda
    X, y = signal_data()
    r = run_plsda(X, y, {**CFG, "n_permutations": 19})
    assert r["nested_cv_auc"] > 0.9 and r["permutation_p"] == 0.05 and max(r["vip"], key=r["vip"].get) == "f0"


def test_shap_ranks_the_signal_feature_first():
    from src.explainability.shap_analysis import oof_shap
    X, y = signal_data()
    r = oof_shap(X, y, CFG)
    assert r["values"].shape == X.shape and int(np.argmax(r["mean_abs"])) == 0


def test_permutation_test_on_signal():
    from src.evaluation.nested_cv import permutation_test
    X, y = signal_data()
    r = permutation_test("LogisticRegression", X, y, CFG, 19)
    assert r["observed_auc"] > 0.9 and r["permutation_p"] == 0.05


def test_calibration_of_perfect_and_uninformative_scores():
    y = np.array([0, 1] * 50)
    assert qc.calibration(y, y.astype(float))["brier"] == 0
    assert qc.calibration(y, np.full(100, 0.5))["brier"] == pytest.approx(0.25)


def test_batch_assessment_reports_absent_fields():
    s = pd.DataFrame({"sample_id": ["H1", "H2", "H3", "D1", "D2", "D3"], "has_data": True,
                      "phenotype": ["H"] * 3 + ["D"] * 3, "median_log10_abundance": [1, 2, 3, 1, 1.5, 2],
                      "RAW_FILE_NAME": "a.wiff"})
    rows = qc.batch_assessment("AN", s)
    assert len(rows) == 2 and rows[0]["batch_field"] == "none deposited"


def test_outliers_are_flagged_not_removed():
    from src.preprocessing.clean import robust_z
    z = robust_z(pd.DataFrame({"a": [1.0, 1.1, 0.9, 1.05, 0.95, 50.0]}))
    assert z.a.abs().iloc[-1] > 5 and len(z) == 6


def test_kegg_enrichment_counts():
    from src.pathways.kegg import enrich, map_features
    ref = {"compound": [[f"C{i:05d}", f"Compound{i}"] for i in range(10)],
           "link": [[f"path:map00010", f"cpd:C{i:05d}"] for i in range(4)],
           "human": [["hsa00010", "x"]], "maps": [["map00010", "Toy pathway"]]}
    ref["link"] = [[c, p] for p, c in ref["link"]]
    mapping = map_features([f"Compound{i}" for i in range(10)] + ["Unknown"], ref)
    assert mapping.kegg_id.notna().sum() == 10
    res = enrich(mapping, {"Compound0", "Compound1", "Compound2"}, ref).iloc[0]
    assert (res.measured_in_pathway, res.significant_in_pathway) == (4, 3)


def test_figures_are_written(tmp_path):
    from src.reporting import plots
    X, y = signal_data()
    df = X.assign(phenotype=np.where(y == 1, "T2DM", "Healthy Control"))
    plots.pca_figure({"AN": df}, {"AN": "toy"}, tmp_path / "p.png", "T2DM")
    assert len(plots.scree_figure({"AN": df}, {"AN": "toy"}, tmp_path / "s.png")) == 6
    plots.heatmap_figure({"AN": qc.correlation(df)[0]}, {"AN": "toy"}, tmp_path / "h.png")
    plots.roc_figure({"AN": (y, {"m": {"score": y, "metrics": {"roc_auc": 1.0}}})}, {"AN": "toy"}, tmp_path / "r.png")
    plots.confusion_figure(pd.DataFrame([{"analysis_id": "AN", "model": "m", "tn": 3, "fp": 0, "fn": 1, "tp": 2}]),
                           tmp_path / "c.png")
    assert all((tmp_path / f).stat().st_size > 1000 for f in ("p.png", "s.png", "h.png", "r.png", "c.png"))


def test_dcd_inputs_parse_and_match():
    import run_dcd
    from src.ingestion.mwtab import abundance_matrix, read_mwtab, sample_metadata
    path = run_dcd.SOURCE / "AN005362.json"
    if not path.is_file():
        pytest.skip("cardiomyopathy files not downloaded")
    doc = read_mwtab(path)
    raw, meta = abundance_matrix(doc), sample_metadata(doc)
    assert raw.shape == (75, 216) and set(raw.index) == set(meta.sample_id)
    assert meta.condition.value_counts()["ICM-DM"] == 14
