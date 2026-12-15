"""Compare the result tables of a replay copy with the original project. Read-only.

python releases/compare_runs.py D:/ICMR/ICMR_PIPELINE_E2E"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def difference(a, b):
    """None if the tables agree, else a short reason."""
    if a.shape != b.shape or list(a.columns) != list(b.columns):
        return f"shape or columns differ: {a.shape} vs {b.shape}"
    for c in a.columns:
        if pd.api.types.is_numeric_dtype(a[c]) and pd.api.types.is_numeric_dtype(b[c]):
            if not np.allclose(a[c].astype(float), b[c].astype(float), rtol=1e-6, atol=1e-6, equal_nan=True):
                return f"values differ in {c}"
        elif a[c].astype(str).tolist() != b[c].astype(str).tolist():
            return f"text differs in {c}"


def main(other):
    other, problems = Path(other), []
    files = sorted((ROOT / "outputs" / "tables").rglob("*.csv*"))
    for f in files:
        name = f.relative_to(ROOT)
        if not (other / name).is_file():
            problems.append(f"{name}: missing in replay")
        elif reason := difference(pd.read_csv(f), pd.read_csv(other / name)):
            problems.append(f"{name}: {reason}")
    print(f"{len(files)} tables compared, {len(problems)} differ")
    print("\n".join(problems))
    raise SystemExit(int(bool(problems) or not files))


if __name__ == "__main__":
    main(sys.argv[1])
