"""Write a verified snapshot of the project: zip plus SHA256 manifest. Never overwrites a release.

python releases/make_archive.py v1.0
Left out: the virtual environment, Python caches and releases/. Source datasets live outside the project."""
import hashlib
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP = {".venv", "__pycache__", ".pytest_cache", "releases", "E2E_REPLAY"}


def digest(stream):
    h = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1 << 20), b""):
        h.update(chunk)
    return h.hexdigest()


def main(version):
    out = ROOT / "releases" / version
    out.mkdir(parents=True, exist_ok=False)
    files = sorted(p for p in ROOT.rglob("*") if p.is_file() and not SKIP & set(p.relative_to(ROOT).parts))
    hashes = {}
    for p in files:
        with p.open("rb") as f:
            hashes[p.relative_to(ROOT).as_posix()] = digest(f)
    archive = out / f"ICMR_PIPELINE_{version}.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as z:
        for name in hashes:
            z.write(ROOT / name, name)
    with zipfile.ZipFile(archive) as z:
        bad = [n for n, h in hashes.items() if digest(z.open(n)) != h]
        assert not bad and len(z.namelist()) == len(hashes), bad
    # LF line endings, so that `sha256sum -c` can read these files (v1.0 has CRLF: strip \r before checking)
    (out / "MANIFEST.sha256").write_text("".join(f"{h} *{n}\n" for n, h in hashes.items()), encoding="utf-8",
                                         newline="\n")
    with archive.open("rb") as f:
        (out / f"{archive.name}.sha256").write_text(f"{digest(f)} *{archive.name}\n", encoding="utf-8", newline="\n")
    for p in out.iterdir():
        p.chmod(0o444)
    print(f"{len(hashes)} files archived and read back correctly: {archive} "
          f"({archive.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main(sys.argv[1])
