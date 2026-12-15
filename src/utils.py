"""Shared configuration, logging, hashing and backup helpers."""
import ctypes
import hashlib
import logging
import shutil
from datetime import datetime
from pathlib import Path

import joblib
import yaml

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs"
TABLES, FIGURES, REPORTS = OUT / "tables", OUT / "figures", OUT / "reports"
MODELS = OUT / "models"
PROCESSED = ROOT / "data" / "processed"


def load_config(path=None):
    cfg = yaml.safe_load((Path(path) if path else ROOT / "config" / "pipeline.yaml").read_text(encoding="utf-8"))
    for key in ("external_dir", "m4_clean_matrix"):
        cfg[key] = (ROOT / cfg[key]).resolve()
    return cfg


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def cache_path(label, inputs):
    """Checkpoint file for a step. The key covers the inputs and the model code."""
    code = "".join(sha256(ROOT / "src" / p) for p in ("models/zoo.py", "evaluation/nested_cv.py",
                                                       "biomarkers/plsda.py", "explainability/shap_analysis.py"))
    return ROOT / "data" / "cache" / f"{joblib.hash((label, code, inputs))}.joblib"


def free_memory_gb():
    """(free RAM, free commit) in GB on Windows; None elsewhere."""
    if not hasattr(ctypes, "windll"):
        return None

    class Status(ctypes.Structure):
        _fields_ = [("length", ctypes.c_ulong), ("load", ctypes.c_ulong)] + [
            (n, ctypes.c_ulonglong) for n in ("total_phys", "free_phys", "total_commit", "free_commit",
                                              "total_virtual", "free_virtual", "extended")]

    s = Status(length=ctypes.sizeof(Status))
    ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s))
    return s.free_phys / 2**30, s.free_commit / 2**30


def require_memory(label, min_ram=0.5, min_commit=1.0):
    """Exit between checkpoints rather than crash inside a step."""
    free = free_memory_gb()
    if free and (free[0] < min_ram or free[1] < min_commit):
        msg = (f"stopped before '{label}': free RAM {free[0]:.2f} GB (floor {min_ram}), free commit "
               f"{free[1]:.2f} GB (floor {min_commit}). Finished steps are checkpointed; run again to continue.")
        get_logger().error(msg)
        raise SystemExit(5)


def cached(label, inputs, compute):
    """Checkpoint an expensive step, so stale results are not reused after a change and an interrupted run
    resumes where it stopped."""
    path = cache_path(label, inputs)
    if path.is_file():
        return joblib.load(path)
    require_memory(label)
    result = compute()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part")
    joblib.dump(result, tmp)
    tmp.replace(path)
    return result


def snapshot_reports():
    """Copy the current reports aside before a step rewrites any of them."""
    return backup_existing(copy=(REPORTS,))


def backup_existing(*dirs, root=ROOT, copy=()):
    """Move non-empty output folders aside so earlier results are never overwritten."""
    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    dest = root / "outputs_backup" / stamp
    for d in map(Path, dirs):
        if d.exists() and any(d.iterdir()):
            dest.mkdir(parents=True, exist_ok=True)
            shutil.move(str(d), str(dest / d.name))
        d.mkdir(parents=True, exist_ok=True)
    for d in map(Path, copy):  # kept in place (holds hand-written reports), but snapshotted
        if d.exists() and any(d.iterdir()):
            dest.mkdir(parents=True, exist_ok=True)
            shutil.copytree(d, dest / d.name, dirs_exist_ok=True)
    return dest if dest.exists() else None


def get_logger():
    log = logging.getLogger("icmr")
    if not log.handlers:
        log.setLevel(logging.INFO)
        fmt = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
        REPORTS.mkdir(parents=True, exist_ok=True)
        for h in (logging.StreamHandler(), logging.FileHandler(REPORTS / "processing.log", encoding="utf-8")):
            h.setFormatter(fmt)
            log.addHandler(h)
    return log
