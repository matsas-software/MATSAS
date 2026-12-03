from __future__ import annotations

import ast
import json
import re
import tokenize
from pathlib import Path

import numpy as np

from gui.porous_registry import (
    REGISTRY_VERSION,
    families,
    migrate_family_state,
    model_display_names,
    models_for_family,
)

ROOT = Path(__file__).resolve().parents[1]


def test_registry_inventory_and_migration_cover_every_registered_model():
    assert REGISTRY_VERSION == 12
    registered_families = families()
    assert len(registered_families) == 12
    seen = set()
    for family in registered_families:
        names = model_display_names(family.display_name)
        assert names
        for model in models_for_family(family.display_name):
            assert model.model_id not in seen
            seen.add(model.model_id)
            migrated = migrate_family_state(
                {"family_name": family.display_name, "model_name": model.model_id}
            )
            assert migrated["family_name"] == family.display_name
            assert migrated["model_name"] == model.display_name
            assert migrated["registry_version"] == 12
    legacy = migrate_family_state({"model_name": "Polydisperse Sphere — PDSP"})
    assert legacy["family_name"] == "Pores and Particles"
    assert legacy["model_name"] == "Polydisperse Sphere — PDSP"


def test_benchmark_inventory_has_recoverable_and_underidentified_data_for_each_family():
    inventory = json.loads(
        (ROOT / "benchmarks" / "benchmark_inventory.json").read_text(encoding="utf-8")
    )
    assert len(inventory["cases"]) == 24
    family_names = {item.display_name for item in families()}
    grouped = {name: set() for name in family_names}
    with np.load(
        ROOT / "benchmarks" / "porous_media_benchmarks.npz", allow_pickle=False
    ) as arrays:
        for entry in inventory["cases"]:
            assert entry["family"] in grouped
            grouped[entry["family"]].add(entry["disposition"])
            prefix = entry["array_prefix"]
            for suffix in ("q", "i", "di", "dq", "truth"):
                key = f"{prefix}_{suffix}"
                assert key in arrays
                assert np.all(np.isfinite(arrays[key]))
            assert np.all(arrays[f"{prefix}_q"] > 0)
            assert np.all(arrays[f"{prefix}_di"] > 0)
            assert np.all(arrays[f"{prefix}_dq"] >= 0)
    assert all(
        values == {"recoverable", "underidentified"} for values in grouped.values()
    )


def test_final_inventory_documents_every_registered_model():
    text = (ROOT / "MODEL_INVENTORY_R2026_2.md").read_text(encoding="utf-8")
    for family in families():
        assert family.display_name in text
        for model in models_for_family(family.display_name):
            assert model.display_name in text
            assert f"`{model.model_id}`" in text
    assert "Mathematical form:" in text
    assert "Validity:" in text
    assert "Known limitation:" in text
    assert "Persistence/migration:" in text


def test_new_release_identifiers_comments_and_paths_avoid_reserved_execution_words():
    reserved = {"stage", "prompt", "phase"}
    files = [
        ROOT / "gui" / "composite_media.py",
        ROOT / "gui" / "composite_fit.py",
        ROOT / "gui" / "realspace_media.py",
        ROOT / "gui" / "realspace_fit.py",
        ROOT / "build_support" / "create_benchmarks.py",
        ROOT / "build_support" / "create_model_inventory.py",
        ROOT / "tests" / "test_composite_media.py",
        ROOT / "tests" / "test_composite_gui.py",
        ROOT / "tests" / "test_realspace_media.py",
        ROOT / "tests" / "test_realspace_gui.py",
        ROOT / "tests" / "test_final_release.py",
    ]
    for path in files:
        assert not any(
            word in part.lower().split("_")
            for part in path.relative_to(ROOT).parts
            for word in reserved
        )
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            for attribute in ("name", "arg", "attr"):
                value = getattr(node, attribute, None)
                if isinstance(value, str):
                    tokens = {
                        item.lower() for item in re.split(r"[^A-Za-z]+", value) if item
                    }
                    assert not tokens.intersection(reserved), (path.name, value)
        with path.open("rb") as handle:
            for token in tokenize.tokenize(handle.readline):
                if token.type == tokenize.COMMENT:
                    words = {
                        item.lower() for item in re.findall(r"[A-Za-z]+", token.string)
                    }
                    assert not words.intersection(reserved), (path.name, token.string)
