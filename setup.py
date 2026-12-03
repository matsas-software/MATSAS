from __future__ import annotations

from pathlib import Path

from setuptools import find_packages, setup

ROOT = Path(__file__).resolve().parent
ASSETS = [
    str(path.relative_to(ROOT))
    for path in sorted((ROOT / "assets").glob("*"))
    if path.is_file()
]
DOCUMENTS = [
    "README.md",
    "MANUAL.md",
    "TECHNICAL_DETAILS.md",
    "MODEL_INVENTORY.md",
    "CHANGELOG.md",
    "MODEL_INVENTORY_R2026_2.md",
]

setup(
    name="matsas",
    version="2026.1.0",
    description="MATSAS small-angle scattering analysis desktop application",
    author="Amirsaman Rezaeyan",
    packages=find_packages(include=("gui", "gui.*")),
    py_modules=["app"],
    data_files=[("assets", ASSETS), ("", DOCUMENTS)],
    install_requires=[
        "numpy>=1.26",
        "pandas>=2.2",
        "matplotlib>=3.8",
        "Pillow>=10.0",
        "scipy>=1.12",
        "openpyxl>=3.1",
        "xlrd>=2.0",
    ],
    entry_points={"console_scripts": ["matsas=gui.gui:run"]},
    python_requires=">=3.11",
)
