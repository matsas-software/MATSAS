from __future__ import annotations

import json
import zipfile
from pathlib import Path

import numpy as np
import pytest

from gui.gui import SANSApplication
from gui.models import SASProfile
from gui.sas import IntensityScale, ScatteringTechnique


def _profile(name: str, technique: str) -> SASProfile:
    q = np.array([0.01, 0.02, 0.03])
    return SASProfile(
        name,
        q,
        np.array([1.0, 0.8, 0.6]),
        np.full(3, 0.02),
        np.full(3, 0.0001),
        technique=technique,
        intensity_scale="Absolute",
    )


def test_application_switches_empty_project_to_saxs_and_updates_labels() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        app.set_scattering_technique("SAXS")
        assert app.sas_context.technique is ScatteringTechnique.SAXS
        assert app.technique_var.get() == "SAXS"
        assert "X-ray SLD" in str(app.status_left.cget("text"))
        assert "X-ray SLD" in str(app.two_phase_tab.collection.metadata_units_label.cget("text"))
        assert app.two_phase_tab.collection.xray_sld_button.winfo_manager() == "pack"
        assert "X-ray SLD" in str(app.three_phase_tab.reference_frame.reference_units_label.cget("text"))
    finally:
        app.destroy()


def test_technique_change_is_rejected_when_project_contains_other_probe() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        app.set_scattering_technique("SAXS")
        app.two_phase_tab.collection.set_profiles([_profile("xray", "SAXS")], [0])
        with pytest.raises(ValueError, match="Cannot change technique"):
            app.set_scattering_technique("SANS")
        assert app.sas_context.technique is ScatteringTechnique.SAXS
    finally:
        app.destroy()


def test_saxs_gui_import_uses_explicit_unknown_scale(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    path = tmp_path / "sample.dat"
    path.write_text(
        "# technique: SAXS\n0.01 1 0.02 0.0001\n0.02 0.8 0.02 0.0001\n0.03 0.6 0.02 0.0001\n"
    )
    app = SANSApplication()
    app.withdraw()
    try:
        app.set_scattering_technique("SAXS")
        monkeypatch.setattr("gui.gui.filedialog.askopenfilenames", lambda **_kwargs: (str(path),))
        app.two_phase_tab.collection.import_files()
        profile = app.two_phase_tab.collection.profiles[0]
        assert profile.technique is ScatteringTechnique.SAXS
        assert profile.intensity_scale is IntensityScale.UNKNOWN
        assert profile.source_provenance.startswith("SAXS")
    finally:
        app.destroy()


def test_saxs_project_manifest_persists_probe_context(tmp_path: Path) -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        app.set_scattering_technique("SAXS")
        app.two_phase_tab.collection.set_profiles([_profile("xray", "SAXS")], [0])
        path = tmp_path / "probe.matsas"
        assert app._write_project(path)
        with zipfile.ZipFile(path) as archive:
            manifest = json.loads(archive.read("manifest.json").decode("utf-8"))
        assert manifest["sas_context"]["technique"] == "SAXS"
        assert manifest["two_phase"]["profiles"][0]["technique"] == "SAXS"
    finally:
        app.destroy()
