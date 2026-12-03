"""Runtime environment settings for the frozen application (Windows, macOS and Linux)."""

from __future__ import annotations

import logging
import os
import tempfile
from pathlib import Path

runtime_root = Path(tempfile.gettempdir()) / "MATSAS"
matplotlib_config = runtime_root / "matplotlib"
matplotlib_config.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("MPLCONFIGDIR", str(matplotlib_config))

if os.name == "nt":
    try:
        import ctypes

        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(
            "AmirsamanRezaeyan.MATSAS"
        )
    except Exception:  # noqa: BLE001, S110
        pass
else:
    # The default plot fonts (Segoe UI) exist only on Windows. On macOS and
    # Linux matplotlib falls back to DejaVu Sans; silence the repeated
    # "findfont" warnings that the fallback would otherwise print.
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
