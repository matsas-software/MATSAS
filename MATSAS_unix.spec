# -*- mode: python ; coding: utf-8 -*-
# macOS and Linux build of MATSAS (the Windows builds use MATSAS.spec and
# MATSAS_onedir.spec).
#
#   python -m PyInstaller --noconfirm --clean MATSAS_unix.spec
#
# Output:
#   macOS: dist/MATSAS.app (application bundle)
#   Linux: dist/MATSAS/MATSAS (folder with the executable and an _internal folder)

import sys

from PyInstaller.utils.hooks import collect_all

APP_VERSION = "2026.1.0"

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
)

coll = COLLECT(
    exe,
    analysis.binaries,
    analysis.datas,
    strip=False,
    upx=False,
    name="MATSAS",
)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name="MATSAS.app",
        icon="assets/matsas_icon.png",
        bundle_identifier="org.matsas.MATSAS",
        version=APP_VERSION,
        info_plist={
            "CFBundleName": "MATSAS",
            "CFBundleDisplayName": "MATSAS",
            "CFBundleShortVersionString": APP_VERSION,
            "CFBundleVersion": APP_VERSION,
            "NSHighResolutionCapable": True,
            "NSHumanReadableCopyright": "Copyright (c) 2020-2026 Amirsaman Rezaeyan. MIT License.",
        },
    )
