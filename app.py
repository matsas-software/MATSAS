from __future__ import annotations

import sys
from pathlib import Path

# Always run the GUI bundled beside this launcher. This prevents an older
# site-packages installation of MATSAS from shadowing the extracted canonical tree.
ROOT = Path(__file__).resolve().parent
root_text = str(ROOT)
if not sys.path or sys.path[0] != root_text:
    sys.path.insert(0, root_text)

from gui.gui import run


if __name__ == "__main__":
    run()
