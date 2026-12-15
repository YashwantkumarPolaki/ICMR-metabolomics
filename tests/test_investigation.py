"""Tests for the AN005564 technical-confounding investigation: helper functions, recomputation of every saved
table from the processed matrices, agreement of the written report with those tables, and the guarantees that
the investigation changes no primary result. Read-only; skips when the outputs are absent."""
import hashlib

import numpy as np
import pandas as pd
import pytest

import investigate_an005564 as inv
import investigate_an005564_blocks as blocks
from src.utils import TABLES, load_config

DEST = inv.DEST
needs_results = pytest.mark.skipif(not (DEST / "REPORT.md").is_file(), reason="investigation not run")


def saved(name):
    return pd.read_csv(DEST / f"{name}.csv")


def same(a, b, keys, rtol=1e-7):
    """Two tables agree on their key column(s) and every other shared column."""
    a = a.sort_values(keys).reset_index(drop=True)
    b = b.sort_values(keys).reset_index(drop=True)
    assert len(a) == len(b) and set(b.columns) <= set(a.columns)
    for c in b.columns:
        if pd.api.types.is_float_dtype(b[c]) or pd.api.types.is_float_dtype(a[c]):
            assert np.allclose(a[c].astype(float), b[c].astype(float), rtol=rtol, atol=1e-9, equal_nan=True), c
        else:
            assert a[c].astype(str).tolist() == b[c].astype(str).tolist(), c


@pytest.fixture(scope="module")
def data():
    cfg = load_config()
    d = {a: inv.load(a, cfg) for a in ("AN005559", "AN005560", "AN005561", "AN005564")}
    return cfg, d


def test_investigation_fatty_acid_names():
    assert inv.ffa_key("FFA (18:1)") == inv.ffa_key("FFA(18:1n9)") == "18:1"
    assert inv.ffa_key("FFA(20:5n3)-isomer") == "20:5"
    assert inv.ffa_key("3-hydroxy FFA(18:1)") is None and inv.ffa_key("TAG (18:1)") is None


def test_investigation_ratio_and_interval():
    a = np.tile(np.array([[1.0], [2.0], [3.0]]), (10, 1))
    ratio, lo, hi = inv.median_ratio_ci(a, a * 4, n_boot=200, seed=1)
    assert ratio[0] == pytest.approx(2.0) and lo[0] <= 2.0 <= hi[0]


@needs_results
def test_investigation_shift_tables_reproduce(data):
    _, d = data
    same(pd.DataFrame([inv.panel_shift(a, *xy) for a, xy in d.items()]), saved("SHIFT_BY_PANEL"), "analysis_id")
    table, _ = inv.class_table(*d["AN005564"])
    same(table, saved("SHIFT_BY_LIPID_CLASS"), "lipid_class")


@needs_results
def test_investigation_cross_method_reproduces(data):
    _, d = data
    X, y = d["AN005564"]
    again = inv.ffa_cross_method(X, d["AN005560"][0], y)
    same(again, saved("FFA_CROSS_METHOD"), "fatty_acid")
    assert (len(again), int(again.same_direction.sum())) == (24, 10)


@needs_results
def test_investigation_class_effect_sizes_reproduce(data):
    cfg, d = data
    X, y = d["AN005564"]
    _, classes = inv.class_table(X, y)
    totals = pd.DataFrame({c: X[cols].sum(axis=1) for c, cols in classes.groupby(classes).groups.items()})
    ratio, lo, hi = inv.median_ratio_ci(totals[y == 0], totals[y == 1], cfg["n_bootstrap"], cfg["seed"])
    ref = saved("EFFECT_SIZES_CLASS_TOTALS")
    ref = ref.set_index(ref.name.astype(str)).loc[[str(c) for c in totals.columns]]
    assert np.allclose(ratio, ref.log2_median_ratio) and np.allclose(lo, ref.ratio_ci_low)
    assert np.allclose(hi, ref.ratio_ci_high)


@needs_results
def test_investigation_key_aucs_reproduce(data):
    """Refits the headline variants: all features, median only, within-sample ranks, TAG excluded and TAG only."""
    cfg, d = data
    X, y = d["AN005564"]
    _, classes = inv.class_table(X, y)
    tag = X.columns[classes == "TAG"]
    variants = {"all 829 features (reference)": (X, True),
                "one number per sample: median abundance": (X.median(axis=1).to_frame("median"), True),
                "within-sample ranks (removes any per-sample scaling)": (X.rank(axis=1, pct=True), False),
                "all classes except TAG": (X.drop(columns=tag), True),
                "TAG only": (X[tag], True)}
    ref = saved("AUC_DECOMPOSITION").set_index("variant")
    for name, (Z, log) in variants.items():
        auc = inv.roc_auc_score(y, inv.cv_auc(Z, y, cfg, log=log))
        assert auc == pytest.approx(ref.auc[name], abs=1e-6), name


@needs_results
def test_investigation_two_populations_reproduce(data):
    _, d = data
    X, y = d["AN005564"]
    med = X.median(axis=1)
    cut = med[y == 0].quantile(0.05)
    table = saved("BLOCK_STRUCTURE").set_index("subset")
    assert int(((y == 1) & (med < cut)).sum()) == table.n["T2DM low"] == 87
    assert int(((y == 1) & (med >= cut)).sum()) == table.n["T2DM control-level"] == 13
    assert med[(y == 1) & (med < cut)].median() == pytest.approx(table.median_abundance_AN005564["T2DM low"])


@needs_results
def test_investigation_report_matches_its_tables():
    text = (DEST / "REPORT.md").read_text(encoding="utf-8")
    tag = saved("SHIFT_BY_LIPID_CLASS").set_index("lipid_class").loc["TAG"]
    for claim in (f"{tag.median_log2_ratio:.2f}", f"log2 {tag.class_total_log2_ratio:.2f}",
                  f"{tag.t2dm_fraction_near_floor:.0%}", f"{tag.control_fraction_near_floor:.0%}"):
        assert claim in text, claim
    auc = saved("AUC_DECOMPOSITION").set_index("variant").auc
    for name in ("one number per sample: median abundance", "TAG only"):
        assert f"{auc[name]:.3f}" in text, name
    assert "Unresolved" in text and "no batch effect" in text
    assert text.split("## Confirmed causes")[1].split("##")[0].strip() == "None."


@needs_results
def test_investigation_leaves_primary_results_unchanged():
    assert "AN005564" in load_config()["excluded_from_interpretation"]
    original = pd.read_csv(TABLES / "BIOMARKER_RESULTS.csv")
    qualified = saved("BIOMARKER_RESULTS_QUALIFIED")
    assert "biological_interpretation" not in original.columns
    same(qualified.drop(columns="biological_interpretation"), original, ["analysis_id", "feature"], rtol=1e-12)
    marked = qualified.biological_interpretation.str.startswith("excluded")
    assert (marked == (qualified.analysis_id == "AN005564")).all()


@pytest.mark.parametrize("module, existing", [(inv, "anything.csv"), (blocks, "BLOCK_STRUCTURE.csv")])
def test_investigation_scripts_refuse_to_overwrite(module, existing, tmp_path, monkeypatch):
    (tmp_path / existing).write_text("kept", encoding="utf-8")
    monkeypatch.setattr(module, "DEST", tmp_path)
    before = hashlib.sha256((tmp_path / existing).read_bytes()).hexdigest()
    with pytest.raises(SystemExit):
        module.main()
    assert hashlib.sha256((tmp_path / existing).read_bytes()).hexdigest() == before
    assert [p.name for p in tmp_path.iterdir()] == [existing]
