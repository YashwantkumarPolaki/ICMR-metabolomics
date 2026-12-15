"""Keep temporary files and library caches off the system drive (project storage is D:)."""
import os
import tempfile
from pathlib import Path

_temp = Path(os.environ.get("ICMR_TEMP", "D:/ICMR_TEMP"))
if os.path.isdir(_temp.anchor):  # other machines without that drive keep their defaults
    for _name, _sub in (("TEMP", ""), ("TMP", ""), ("TMPDIR", ""), ("JOBLIB_TEMP_FOLDER", "joblib"),
                        ("MPLCONFIGDIR", "matplotlib"), ("NUMBA_CACHE_DIR", "numba")):
        (_temp / _sub).mkdir(parents=True, exist_ok=True)
        os.environ[_name] = str(_temp / _sub)
    tempfile.tempdir = None  # re-read the variables above
