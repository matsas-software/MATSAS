from __future__ import annotations

import hashlib
import json
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CANONICAL_TOP = "MATSAS_R2026_1_CANONICAL"
CANDIDATE_TOP = "MATSAS_R2026_1_CANDIDATE"
FIXED_TIME = (2026, 11, 29, 0, 0, 0)
EXCLUDED_PARTS = {
    "__pycache__",
    ".pytest_cache",
    ".git",
    "dist",
    "build",
    "matsas.egg-info",
}
EXCLUDED_SUFFIXES = {".pyc", ".pyo", ".zip", ".7z"}


def included_files() -> list[Path]:
    files: list[Path] = []
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(ROOT)
        if path.name == "TREE_MANIFEST.json":
            continue
        if any(part in EXCLUDED_PARTS for part in relative.parts):
            continue
        if path.suffix.lower() in EXCLUDED_SUFFIXES:
            continue
        files.append(path)
    return sorted(files, key=lambda item: item.relative_to(ROOT).as_posix())


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_manifest(files: list[Path], status: str, top: str) -> Path:
    manifest = {
        "archive_status": status,
        "baseline": "MATSAS_R2026_3_24 internal build",
        "top_level_directory": top,
        "generated_date": "2026-11-29",
        "files": [
            {
                "path": path.relative_to(ROOT).as_posix(),
                "sha256": sha256(path),
                "size": path.stat().st_size,
            }
            for path in files
        ],
    }
    target = ROOT / "TREE_MANIFEST.json"
    target.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return target


def build(output: Path) -> None:
    candidate = "CANDIDATE" in output.stem.upper()
    status = "candidate" if candidate else "canonical"
    top = CANDIDATE_TOP if candidate else CANONICAL_TOP
    files = included_files()
    manifest = write_manifest(files, status, top)
    files = sorted(
        [*files, manifest], key=lambda item: item.relative_to(ROOT).as_posix()
    )
    output.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(
        output, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as archive:
        for path in files:
            relative = path.relative_to(ROOT).as_posix()
            info = zipfile.ZipInfo(f"{top}/{relative}", FIXED_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(
                info,
                path.read_bytes(),
                compress_type=zipfile.ZIP_DEFLATED,
                compresslevel=9,
            )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: package_canonical.py OUTPUT.zip")
    build(Path(sys.argv[1]).resolve())
