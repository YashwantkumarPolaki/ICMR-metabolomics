"""Unit tests. All fixtures are artificial values that only exercise the code; they are not study data."""
import json

import numpy as np
import pandas as pd
import pytest
from sklearn.base import BaseEstimator, TransformerMixin

from src.evaluation import nested_cv as ncv
from src.evaluation.metrics import classification_metrics
from src.feature_selection.univariate import screen
from src.ingestion import download
from src.ingestion.mwtab import MwTabError, abundance_matrix, parse_mwtab, sample_metadata
from src.models.zoo import MODEL_NAMES, make_model
from src.preprocessing.clean import process
from src.reporting import report
from src.utils import backup_existing

CFG = {"seed": 1, "n_jobs": 1, "n_bootstrap": 100, "cv": {"outer_splits": 3, "outer_repeats": 2, "inner_splits": 2}}


def toy_doc(aid="AN000001", drop_controls_data=False):
    samples = ["H1", "H2", "H3", "D1", "D2", "D3"]
    have = [s for s in samples if not (drop_controls_data and s.startswith("H"))]
    return {
        "METABOLOMICS WORKBENCH": {"ANALYSIS_ID": aid}, "STUDY": {}, "CHROMATOGRAPHY": {}, "MS": {},
        "SUBJECT_SAMPLE_FACTORS": [{"Subject ID": "-", "Sample ID": s, "Factors": {
            "Phenotype": "T2DM" if s.startswith("D") else "Healthy Control"}} for s in samples],
        "MS_METABOLITE_DATA": {"Units": "uM", "Metabolites": [{"Metabolite": "Alpha"}, {"Metabolite": "Beta"}],
                               "Data": [{"Metabolite": "Alpha", **{s: str(i + 1) for i, s in enumerate(have)}},
                                        {"Metabolite": "Beta", **{s: ("" if i == 0 else "-1" if i == 1 else "2")
                                                                  for i, s in enumerate(have)}}]}}


def signal_data(n=60, effect=3.0, seed=0):
    rng = np.random.default_rng(seed)
    y = np.array([0, 1] * (n // 2))
    X = pd.DataFrame(rng.lognormal(0, 0.3, (n, 6)), columns=[f"f{i}" for i in range(6)])
    X["f0"] *= np.where(y == 1, effect, 1.0)
    return X, y


# parsing
def test_parse_accepts_dict_and_list_wrapped():
    doc = toy_doc()
    assert parse_mwtab(json.dumps(doc)) == doc
    assert parse_mwtab(json.dumps([doc])) == doc


@pytest.mark.parametrize("text", ["", "<html><body>Error</body></html>", '{"STUDY": ', "{}"])
def test_parse_rejects_bad_content(text):
    with pytest.raises(MwTabError):
        parse_mwtab(text)


# download handling
class FakeResponse:
    def __init__(self, status, text):
        self.status_code, self.text = status, text


class FakeSession:
    def __init__(self, *responses):
        self.responses, self.calls = list(responses), 0

    def get(self, url, timeout):
        self.calls += 1
        return self.responses.pop(0)


def test_download_retries_after_html_error(tmp_path):
    session = FakeSession(FakeResponse(200, "<html>oops</html>"), FakeResponse(200, json.dumps(toy_doc())))
    text, status, attempts = download.fetch("AN000001", session=session, backoff=0)
    assert (status, attempts) == (200, 2)


def test_download_gives_up(tmp_path):
    session = FakeSession(*[FakeResponse(500, "") for _ in range(3)])
    with pytest.raises(MwTabError):
        download.fetch("AN000001", session=session, backoff=0)


def test_valid_local_file_is_not_downloaded_again(tmp_path):
    ext = tmp_path / "ext"
    ext.mkdir()
    (ext / "AN000001.json").write_text(json.dumps(toy_doc()), encoding="utf-8")
    session = FakeSession()
    path, row = download.ensure_analysis("AN000001", {"external_dir": ext, "study_id": "ST"}, tmp_path / "raw",
                                         session=session)
    assert row["status"] == "present_valid" and session.calls == 0 and path.parent == ext


def test_empty_local_file_triggers_download_without_overwriting(tmp_path):
    ext = tmp_path / "ext"
    ext.mkdir()
    (ext / "AN000001.json").write_text("", encoding="utf-8")
    session = FakeSession(FakeResponse(200, json.dumps([toy_doc()])))
    path, row = download.ensure_analysis("AN000001", {"external_dir": ext, "study_id": "ST"}, tmp_path / "raw",
                                         session=session)
    assert row["status"] == "downloaded" and path.parent == tmp_path / "raw"
    assert (ext / "AN000001.json").stat().st_size == 0


# sample matching, feature extraction, missing values
def test_matrix_and_sample_matching():
    doc = toy_doc()
    raw, meta = abundance_matrix(doc), sample_metadata(doc)
    assert raw.shape == (6, 2) and list(raw.columns) == ["Alpha", "Beta"]
    out = process(doc, "T2DM", "Healthy Control")
    assert out["clean"].loc["D1", "phenotype"] == "T2DM" and out["clean"].loc["H1", "Alpha"] == 1
    assert set(meta.sample_id) == set(raw.index)


def test_missing_and_negative_values_flagged_not_dropped():
    out = process(toy_doc(), "T2DM", "Healthy Control")
    assert out["clean"].shape == (6, 3)
    assert out["summary"]["missing_cells"] == 2
    assert out["missingness"].set_index("feature").n_missing.to_dict() == {"Alpha": 0, "Beta": 2}


def test_absent_controls_are_reported():
    s = process(toy_doc(drop_controls_data=True), "T2DM", "Healthy Control")["summary"]
    assert s["n_samples_with_data"] == 3 and s["n_negative_with_data"] == 0
    assert "classification impossible" in s["warnings"]


# leakage
class Spy(BaseEstimator, TransformerMixin):
    seen = []

    def fit(self, X, y=None):
        Spy.seen.append(set(np.round(np.asarray(X)[:, 0], 10)))
        return self

    def transform(self, X):
        return X


def test_preprocessing_never_fits_on_the_test_fold(monkeypatch):
    X, y = signal_data(30)
    real = ncv.make_model

    def spying(name, seed, log=True):
        pipe, grid = real(name, seed, log)
        pipe.steps.insert(0, ("spy", Spy()))
        return pipe, grid

    monkeypatch.setattr(ncv, "make_model", spying)
    for train, test in [(np.arange(0, 20), np.arange(20, 30))]:
        Spy.seen = []
        ncv._fit_fold("LogisticRegression", X, y, train, test, 1, 2, True)
        held_out = set(np.round(X.iloc[test, 0].to_numpy(), 10))
        assert Spy.seen and all(not (s & held_out) for s in Spy.seen)


def test_noise_does_not_look_predictive():
    rng = np.random.default_rng(3)
    X = pd.DataFrame(rng.lognormal(0, 1, (60, 300)))
    y = np.array([0, 1] * 30)
    assert 0.25 < ncv.nested_cv("LogisticRegression", X, y, CFG)["metrics"]["roc_auc"] < 0.75


# model evaluation
def test_metrics_by_hand():
    m = classification_metrics([0, 0, 0, 1, 1], [0, 1, 0, 1, 0])
    assert (m["tn"], m["fp"], m["fn"], m["tp"]) == (2, 1, 1, 1)
    assert m["sensitivity"] == 0.5 and m["specificity"] == pytest.approx(2 / 3)


@pytest.mark.parametrize("name", MODEL_NAMES)
def test_every_model_finds_a_strong_signal(name):
    X, y = signal_data()
    r = ncv.nested_cv(name, X, y, CFG)
    assert r["metrics"]["roc_auc"] > 0.9 and len(r["score"]) == len(y)


def test_seed_makes_results_repeatable():
    X, y = signal_data(effect=1.3)
    a = ncv.nested_cv("RandomForest", X, y, CFG)["score"]
    np.testing.assert_allclose(a, ncv.nested_cv("RandomForest", X, y, CFG)["score"])


def test_univariate_fdr_and_direction():
    X, y = signal_data()
    res = screen(X, y).set_index("feature")
    assert res.loc["f0", "q_bh_within_analysis"] < 0.001 and res.loc["f0", "log2_fc_median"] > 1
    assert (res.q_bh_within_analysis >= res.p_value - 1e-12).all()


# reports and safety
def test_metadata_report_is_written(tmp_path):
    doc = toy_doc()
    s = process(doc, "T2DM", "Healthy Control")["summary"]
    report.metadata_report(tmp_path / "m.md", {"AN000001": doc}, [s], {"study_id": "ST"})
    assert "AN000001" in (tmp_path / "m.md").read_text(encoding="utf-8")


def test_existing_outputs_are_backed_up(tmp_path):
    out = tmp_path / "tables"
    out.mkdir()
    (out / "old.csv").write_text("keep")
    moved = backup_existing(out, root=tmp_path)
    assert (moved / "tables" / "old.csv").read_text() == "keep" and not list(out.iterdir())
