from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

start = int(sys.argv[1])
end = int(sys.argv[2])
module = ast.parse(
    Path("build_support/run_qualification.py").read_text(encoding="utf-8")
)
items: list[str] = []
for node in module.body:
    if isinstance(node, ast.Assign) and any(
        getattr(t, "id", None) == "GUI_TESTS" for t in node.targets
    ):
        items = ast.literal_eval(node.value)
        break
selected = items[start - 1 : end]
print(f"Running GUI qualification {start}-{end} of {len(items)}", flush=True)
raise SystemExit(
    subprocess.run(
        ["xvfb-run", "-a", sys.executable, "-m", "pytest", "-q", *selected], check=False
    ).returncode
)
