"""Check local ST003390 files and re-download only missing or invalid ones."""
import time
from datetime import datetime
from pathlib import Path

import requests

from ..utils import sha256
from .mwtab import MwTabError, parse_mwtab

URL = "https://www.metabolomicsworkbench.org/rest/study/analysis_id/{aid}/mwtab/json"


def candidate_paths(external_dir, study, aid):
    external_dir = Path(external_dir)
    return [external_dir / f"{aid}.json", external_dir.parent / f"{study}_{aid}.json"]


def fetch(aid, retries=3, timeout=180, session=requests, backoff=2.0):
    """Return (text, http_status, attempts). Raises MwTabError when every attempt fails."""
    last = "no attempt"
    for attempt in range(1, retries + 1):
        try:
            r = session.get(URL.format(aid=aid), timeout=timeout)
            if r.status_code != 200:
                raise MwTabError(f"HTTP {r.status_code}")
            r.encoding = "utf-8"
            doc = parse_mwtab(r.text)
            if doc["METABOLOMICS WORKBENCH"].get("ANALYSIS_ID") != aid:
                raise MwTabError("ANALYSIS_ID mismatch")
            return r.text, r.status_code, attempt
        except (requests.RequestException, MwTabError) as exc:
            last = str(exc)
            if attempt < retries:
                time.sleep(backoff * attempt)
    raise MwTabError(f"{aid}: {retries} attempts failed: {last}")


def _check(path, aid):
    try:
        doc = parse_mwtab(Path(path).read_text(encoding="utf-8"))
        if doc["METABOLOMICS WORKBENCH"].get("ANALYSIS_ID") != aid:
            return None, "ANALYSIS_ID mismatch"
        return doc, ""
    except (OSError, UnicodeError, MwTabError) as exc:
        return None, str(exc)


def ensure_analysis(aid, cfg, raw_dir, verify_remote=False, session=requests):
    """Locate a valid copy, downloading into raw_dir only when none exists. Returns (path, report_row)."""
    row = {"analysis_id": aid, "checked_at": datetime.now().isoformat(timespec="seconds"),
           "source_url": URL.format(aid=aid), "http_status": "", "attempts": 0, "error": "",
           "remote_data_match": "not checked"}
    paths = candidate_paths(cfg["external_dir"], cfg["study_id"], aid) + [Path(raw_dir) / f"{aid}.json"]
    good = [(p, d) for p in paths if p.is_file() for d, _ in [_check(p, aid)] if d is not None]
    bad = [f"{p.name}: {_check(p, aid)[1]}" for p in paths if p.is_file() and p not in [g for g, _ in good]]
    row["error"] = "; ".join(bad)
    if good:
        path, doc = good[0]
        row.update(status="present_valid", duplicate_copies_identical=len({sha256(p) for p, _ in good}) == 1)
    else:
        try:
            text, row["http_status"], row["attempts"] = fetch(aid, session=session)
        except MwTabError as exc:
            row.update(status="failed", error=str(exc), path="", bytes=0, sha256="")
            return None, row
        path = Path(raw_dir) / f"{aid}.json"
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        tmp.write_text(text, encoding="utf-8")
        tmp.replace(path)
        doc = parse_mwtab(text)
        row.update(status="downloaded", duplicate_copies_identical="")
    if verify_remote:
        try:
            text, row["http_status"], row["attempts"] = fetch(aid, session=session)
            row["remote_data_match"] = parse_mwtab(text)["MS_METABOLITE_DATA"] == doc["MS_METABOLITE_DATA"]
        except MwTabError as exc:
            row["remote_data_match"] = f"check failed: {exc}"
    row.update(path=str(path), bytes=path.stat().st_size, sha256=sha256(path))
    return path, row
