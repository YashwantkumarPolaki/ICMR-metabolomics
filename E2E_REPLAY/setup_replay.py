"""Build the isolated replay tree. The code comes from the v1.0 archive; the source data are copies.

E2E_REPLAY/ICMR_PIPELINE            extracted from releases/v1.0 (run_all.py runs only here)
E2E_REPLAY/{External_Datasets,M4_ST000816,MetaBol}   copies, so relative paths resolve without touching originals
E2E_REPLAY/PRE_REPLAY.sha256        hashes of the live project and source data, to show afterwards they are unchanged
"""
import hashlib
import shutil
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIVE = HERE.parent                 # ICMR_PIPELINE
BASE = LIVE.parent                 # D:/ICMR
ZIP = LIVE / "releases" / "v1.0" / "ICMR_PIPELINE_v1.0.zip"
SOURCES = ["External_Datasets", "M4_ST000816", "MetaBol"]
SKIP = {".venv", "__pycache__", ".pytest_cache", "E2E_REPLAY"}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def record():
    """Hash the live project and source data, so the comparison can show the replay left them unchanged."""
    files = [p for root in [LIVE] + [BASE / s for s in SOURCES] for p in sorted(root.rglob("*"))
             if p.is_file() and not SKIP & set(p.relative_to(BASE).parts)]
    (HERE / "PRE_REPLAY.sha256").write_text("".join(f"{sha256(p)} *{p.relative_to(BASE).as_posix()}\n" for p in files),
                                            encoding="utf-8", newline="\n")
    print(f"{len(files)} live files recorded")


def main():
    if "record" in sys.argv:       # re-record only, before the replay has run
        return record()
    target = HERE / "ICMR_PIPELINE"
    if target.exists():
        raise SystemExit(f"{target} already exists; the replay is built once")
    recorded = (ZIP.parent / f"{ZIP.name}.sha256").read_text(encoding="utf-8").split()[0]
    assert sha256(ZIP) == recorded, "archive does not match its recorded hash"

    record()
    with zipfile.ZipFile(ZIP) as z:
        z.extractall(target)
    for s in SOURCES:
        shutil.copytree(BASE / s, HERE / s, ignore=shutil.ignore_patterns(".venv", "__pycache__"))
    print(f"archive hash verified; replay tree built in {HERE}")


if __name__ == "__main__":
    main()
