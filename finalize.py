"""Master tracker and final implementation report. Statuses are derived from evidence on disk:
code exists -> Implemented; outputs exist -> Execution Verified; its tests passed -> Fully Integrated."""
import xml.etree.ElementTree as ET
from datetime import date

import pandas as pd
import yaml

from src.reporting.report import md_table
from src.utils import REPORTS, ROOT, TABLES, load_config, snapshot_reports


def test_results():
    f = REPORTS / "junit.xml"
    if not f.is_file():
        return {}
    res = {}
    for case in ET.parse(f).getroot().iter("testcase"):
        bad = any(case.find(t) is not None for t in ("failure", "error", "skipped"))
        res[case.get("name").split("[")[0]] = res.get(case.get("name").split("[")[0], True) and not bad
    return res


def status_of(item, tests):
    if item.get("blocked"):
        return "Blocked", item["blocked"]
    if item.get("not_applicable"):
        return "Not applicable", item["not_applicable"]
    if not all((ROOT / p).exists() for p in item["code"]):
        return "Not Started", "code missing"
    missing = [p for p in item["outputs"] if not list(ROOT.glob(p))]
    if missing:
        return "Implemented", f"missing output: {missing}"
    failed = [t for t in item.get("tests", []) if not tests.get(t)]
    if failed or not item.get("tests"):
        return "Execution Verified", f"tests not passed: {failed}" if failed else "no dedicated test"
    return "Fully Integrated", item.get("note", "")


def main():
    snapshot_reports()
    spec = yaml.safe_load((ROOT / "config" / "requirements_tracker.yaml").read_text(encoding="utf-8"))
    tests = test_results()
    rows = []
    for item in spec:
        status, note = status_of(item, tests)
        rows.append({"id": item["id"], "area": item["area"], "requirement": item["requirement"], "status": status,
                     "note": note or item.get("note", "")})
    tracker = pd.DataFrame(rows)
    tracker.to_csv(REPORTS / "PROGRESS_TRACKER.csv", index=False)
    scope = tracker[tracker.status != "Not applicable"]
    done, blocked = int((scope.status == "Fully Integrated").sum()), int((scope.status == "Blocked").sum())
    pct_all, pct_feasible = 100 * done / len(scope), 100 * done / (len(scope) - blocked)
    summary = (f"**Verified completion: {pct_all:.0f}% of all requirements in scope ({done} of {len(scope)}); "
               f"{pct_feasible:.0f}% of the technically feasible ones ({done} of {len(scope) - blocked}).** "
               f"{blocked} are blocked.")
    (REPORTS / "PROGRESS_TRACKER.md").write_text(
        f"# Master progress tracker ({date.today().isoformat()})\n\n{summary}\n\n{md_table(tracker)}\n",
        encoding="utf-8")

    n_tests, n_pass = len(tests), sum(tests.values())
    (REPORTS / "TEST_RESULTS.md").write_text(
        f"# Test results ({date.today().isoformat()})\n\n{n_pass} of {n_tests} test functions passed "
        f"(parametrised cases grouped).\n\n" +
        md_table(pd.DataFrame([{"test": k, "result": "PASS" if v else "FAIL/SKIP"} for k, v in tests.items()]))
        + "\n", encoding="utf-8")

    def get(path):
        f = path
        return pd.read_csv(f) if f.is_file() else pd.DataFrame()

    comp, ver = get(TABLES / "MODEL_COMPARISON.csv"), get(REPORTS / "VERIFICATION.csv")
    l = [f"# ICMR final implementation report ({date.today().isoformat()})",
         "\nResearch software prototype. Not clinically validated.", f"\n{summary}"]
    narrative = ROOT / "docs" / "IMPLEMENTATION_NOTES.md"
    l.append("\n" + narrative.read_text(encoding="utf-8") if narrative.is_file() else "")
    if len(comp):
        best = comp.loc[comp.groupby(["dataset", "analysis_id"]).roc_auc.idxmax()]
        excluded = load_config().get("excluded_from_interpretation", {})
        best = best.assign(standing=["EXCLUDED: technical confound" if a in excluded
                                     else "chance level" if d == "ST000816" else "internal CV only"
                                     for d, a in zip(best.dataset, best.analysis_id)])
        l += ["\n## Best cross-validated model per analysis (chosen after the fact, so optimistic)\n",
              md_table(best[["dataset", "analysis_id", "model", "n_samples", "n_features", "roc_auc", "auc_ci_low",
                             "auc_ci_high", "standing"]])]
    l += ["\nFull results: `FINAL_TECHNICAL_REPORT.md`. Tracker: `PROGRESS_TRACKER.md`.",
          "\n## Verification\n", md_table(ver) if len(ver) else "Not run.",
          f"\nTests: {n_pass} of {n_tests} test functions passed (parametrised cases grouped).",
          "\n## Blocked requirements\n",
          md_table(tracker[tracker.status == "Blocked"][["requirement", "note"]]),
          "\n## Not yet fully integrated\n",
          md_table(tracker[~tracker.status.isin(["Fully Integrated", "Blocked", "Not applicable"])][
              ["requirement", "status", "note"]])]
    (REPORTS / "ICMR_FINAL_IMPLEMENTATION_REPORT.md").write_text("\n".join(l) + "\n", encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()
