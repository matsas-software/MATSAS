"""Runtime environment settings for the frozen Windows application."""

from __future__ import annotations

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
