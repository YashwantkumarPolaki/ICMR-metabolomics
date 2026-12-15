"""Compare the replay with the archived v1.0 outputs, read directly from the zip. Changes nothing outside E2E_REPLAY.

python compare_replay.py [--refit]     --refit also refits the saved final models from scratch and compares them

Writes E2E_REPLAY/COMPARISON.csv and checks that the live project and source data are as recorded before."""
import difflib
import hashlib
import io
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import joblib
import matplotlib.image as mpimg
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
COPY = HERE / "ICMR_PIPELINE"
BASE = HERE.parent.parent
ZIP = HERE.parent / "releases" / "v1.0" / "ICMR_PIPELINE_v1.0.zip"
ROWS = []


def record(area, item, status, detail=""):
    ROWS.append({"area": area, "item": item, "status": status, "detail": detail})


def table_difference(a, b):
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return f"shape or columns differ: {a.shape} vs {b.shape}"
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            x, y = a[c].astype(float), b[c].astype(float)
            if not np.allclose(x, y, rtol=1e-6, atol=1e-6, equal_nan=True):
                return f"{c}: largest absolute difference {np.nanmax(np.abs(x - y)):.3g}"
        elif a[c].fillna("").astype(str).tolist() != b[c].fillna("").astype(str).tolist():
            return f"{c}: text differs"


def predictions(model, X):
    return model.predict_proba(X)[:, 1] if hasattr(model, "predict_proba") else model.decision_function(X)


def main(refit):
    z = zipfile.ZipFile(ZIP)
    names = set(z.namelist())

    def read(name):
        return io.BytesIO(z.read(name))

    def under(prefix, suffixes):
        ref = {n for n in names if n.startswith(prefix) and n.endswith(suffixes)}
        new = {p.relative_to(COPY).as_posix() for p in (COPY / prefix).rglob("*")
               if p.is_file() and p.name.endswith(suffixes)}
        for n in sorted(new - ref):
            record(prefix, n, "NEW", "not in v1.0")
        for n in sorted(ref - new):
            record(prefix, n, "MISSING", "in v1.0, not regenerated")
        return sorted(ref & new)

    for n in under("outputs/tables/", (".csv", ".csv.gz")):
        gz = "gzip" if n.endswith(".gz") else None
        why = table_difference(pd.read_csv(read(n), compression=gz), pd.read_csv(COPY / n))
        record("tables", n, "DIFFERENT" if why else "SAME", why or "")
    for n in under("data/processed/", (".csv",)):
        why = table_difference(pd.read_csv(read(n)), pd.read_csv(COPY / n))
        record("processed data", n, "DIFFERENT" if why else "SAME", why or "")

    for n in under("outputs/figures/", (".png",)):
        a, b = mpimg.imread(read(n), format="png"), mpimg.imread(COPY / n)
        if a.shape != b.shape:
            record("figures", n, "DIFFERENT", f"size {a.shape} vs {b.shape}")
        else:
            share = float((np.abs(a - b).max(axis=-1) > 0.02).mean())
            record("figures", n, "SAME" if share == 0 else "DIFFERENT",
                   "pixel-identical" if share == 0 else f"{share:.3%} of pixels differ")

    for n in under("outputs/models/", (".joblib",)):
        old, new = joblib.load(read(n)), joblib.load(COPY / n)
        X = pd.read_csv(COPY / "data" / "processed" / old["analysis_id"] / "clean_matrix.csv", index_col=0)[
            old["features"]]
        same = old["features"] == new["features"] and np.allclose(predictions(old["model"], X),
                                                                 predictions(new["model"], X))
        record("models (from checkpoints)", n, "SAME" if same else "DIFFERENT", "predictions on all samples")
        if refit:
            sys.path.insert(0, str(COPY))
            from src.evaluation.nested_cv import fit_final
            from src.utils import load_config, require_memory
            require_memory(f"refit {n}")
            y = (pd.read_csv(COPY / "data" / "processed" / old["analysis_id"] / "clean_matrix.csv",
                             index_col=0).phenotype == old["positive_label"]).astype(int).values
            fresh = fit_final(old["model_name"], X, y, load_config())
            gap = float(np.abs(predictions(fresh, X) - predictions(old["model"], X)).max())
            record("models (refitted from scratch)", n, "SAME" if gap < 1e-6 else "DIFFERENT",
                   f"largest prediction difference {gap:.2e}")

    for n in ("RESULT_VALIDATION", "DCD_RESULT_VALIDATION", "VERIFICATION", "DATASET_VALIDATION_REPORT",
              "DATASET_DOWNLOAD_REPORT", "PROGRESS_TRACKER"):
        name = f"outputs/reports/{n}.csv"
        if not (COPY / name).is_file():
            record("reports", name, "MISSING")
            continue
        why = table_difference(pd.read_csv(read(name)), pd.read_csv(COPY / name))
        record("reports", name, "DIFFERENT" if why else "SAME", why or "")
    dates = re.compile(r"\d{4}-\d{2}-\d{2}")
    for n in ("FINAL_TECHNICAL_REPORT", "ICMR_FINAL_IMPLEMENTATION_REPORT", "PROGRESS_TRACKER", "TEST_RESULTS",
              "DATASET_METADATA_REPORT"):
        name = f"outputs/reports/{n}.md"
        a = dates.sub("DATE", z.read(name).decode("utf-8")).splitlines()
        b = dates.sub("DATE", (COPY / name).read_text(encoding="utf-8")).splitlines()
        changed = [l for l in difflib.unified_diff(a, b, lineterm="", n=0) if l[:1] in "+-" and l[:3] not in
                   ("+++", "---")]
        record("reports", name, "DIFFERENT" if changed else "SAME", " | ".join(changed[:6])[:600])

    def cases(stream):
        return {f"{c.get('classname')}.{c.get('name')}": not any(
            c.find(t) is not None for t in ("failure", "error", "skipped"))
            for c in ET.parse(stream).getroot().iter("testcase")}

    old, new = cases(read("outputs/reports/junit.xml")), cases(COPY / "outputs" / "reports" / "junit.xml")
    record("tests", "junit.xml", "SAME" if old == new else "DIFFERENT",
           f"v1.0 {sum(old.values())}/{len(old)} passed; replay {sum(new.values())}/{len(new)} passed")

    changed = []
    lines = (HERE / "PRE_REPLAY.sha256").read_text(encoding="utf-8").splitlines()
    for line in lines:
        digest, name = line.split(" *", 1)
        p = BASE / name
        if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            changed.append(name)
    record("isolation", "live project and source data", "DIFFERENT" if changed else "SAME",
           f"{len(lines)} files checked; changed: {changed[:8] or 'none'}")

    out = pd.DataFrame(ROWS)
    out.to_csv(HERE / "COMPARISON.csv", index=False)
    print(out.groupby(["area", "status"]).size().to_string())
    print(out[out.status != "SAME"].to_string(index=False, max_colwidth=160))


if __name__ == "__main__":
    main("--refit" in sys.argv)
