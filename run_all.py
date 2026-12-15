"""One command for the whole study, run strictly one step at a time to limit memory use.

python run_all.py [--verify-remote]
"""
import os
import subprocess
import sys

from src.utils import REPORTS, ROOT

STEPS = [["run_pipeline.py"], ["run_dcd.py"], ["validate_results.py"], ["validate_dcd.py"], ["make_report.py"],
         ["-m", "pytest", "tests", "-q", "-p", "no:warnings", f"--junitxml={REPORTS / 'junit.xml'}"],
         ["verify.py"], ["finalize.py"]]


def main():
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               PYTHONWARNINGS="ignore", PYTHONUTF8="1")
    REPORTS.mkdir(parents=True, exist_ok=True)
    for step in STEPS:
        args = step + (sys.argv[1:] if step == ["run_pipeline.py"] else [])
        print("==>", " ".join(args), flush=True)
        code = subprocess.run([sys.executable, "-u", *args], cwd=ROOT, env=env).returncode
        if code:
            raise SystemExit(f"step failed: {' '.join(step)} (exit {code}); rerun to resume from checkpoints")


if __name__ == "__main__":
    main()
