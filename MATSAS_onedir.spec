# -*- mode: python ; coding: utf-8 -*-
# One-folder build of MATSAS. Unlike MATSAS.spec (a single-file exe that
# unpacks about 300 MB to a temporary folder on every launch), this build is
# already unpacked, so it starts without that step.
#
#   python -m PyInstaller --noconfirm --clean --workpath build\work_onedir MATSAS_onedir.spec
#
# Output: dist\MATSAS_folder\MATSAS.exe (with an _internal folder beside it).

from PyInstaller.utils.hooks import collect_all

packages = ("matplotlib", "numpy", "pandas", "scipy", "openpyxl", "xlrd", "PIL")
datas = [
    ("assets", "assets"),
    ("MANUAL.md", "."),
    ("TECHNICAL_DETAILS.md", "."),
    ("README.md", "."),
]
binaries = []
hiddenimports = [
    "tkinter",
    "tkinter.filedialog",
    "tkinter.messagebox",
    "tkinter.simpledialog",
    "tkinter.ttk",
    "matplotlib.backends.backend_tkagg",
]

for package in packages:
    package_datas, package_binaries, package_hiddenimports = collect_all(package)
    datas += package_datas
    binaries += package_binaries
    hiddenimports += package_hiddenimports

analysis = Analysis(
    ["app.py"],
    pathex=["."],
    binaries=binaries,
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=["build_support/runtime_hook.py"],
    excludes=["IPython", "jupyter", "notebook", "pytest", "PyQt5", "PyQt6", "PySide2", "PySide6", "wx"],
    noarchive=False,
    optimize=1,
)

pyz = PYZ(analysis.pure)

exe = EXE(
    pyz,
    analysis.scripts,
    [],
    exclude_binaries=True,
    name="MATSAS",
    icon="assets/matsas_icon.ico",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    version="build_support/version_info.txt",
)

coll = COLLECT(
    exe,
    analysis.binaries,
    analysis.datas,
    strip=False,
    upx=False,
    name="MATSAS_folder",
)
