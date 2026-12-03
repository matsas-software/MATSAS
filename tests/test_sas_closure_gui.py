from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from gui import gui
from gui.gui import SANSApplication
from gui.pdsp import write_pdsp_profile_reports
from gui.sas import ScatteringTechnique

DATA = Path(__file__).with_name("data")


def test_pre_saxs_project_restores_without_probe_reinterpretation(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    source = DATA / "legacy_pre_saxs_model.matsas"
    expected = json.loads(
        (DATA / "legacy_pre_saxs_model_expected.json").read_text(encoding="utf-8")
    )
    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.filedialog, "askopenfilename", lambda **kwargs: str(source))

    app = SANSApplication()
    app.withdraw()
    app.open_project()
    assert app.sas_context.technique is ScatteringTechnique.SANS
    profile = app.two_phase_models_tab.collection.profiles[0]
    assert profile.technique is ScatteringTechnique.SANS
    assert profile.xray_energy_kev is None
    assert profile.sld1_1e6_a2 == pytest.approx(expected["sld1"])
    assert profile.sld2_1e6_a2 == pytest.approx(expected["sld2"])
    assert profile.model_analysis is not None
    assert profile.model_analysis.results["porosity"] == pytest.approx(expected["porosity"])
    np.testing.assert_allclose(
        profile.model_analysis.volume_fraction_bin,
        np.asarray(expected["distribution"], dtype=float),
        rtol=0,
        atol=0,
    )
    assert app.two_phase_models_tab.settings.algorithm.get() == expected["algorithm"]
    assert app.two_phase_models_tab.inspector_tabs.index(
        app.two_phase_models_tab.inspector_tabs.select()
    ) == 2
    assert app.two_phase_models_tab.plot_panel.workspace.index(
        app.two_phase_models_tab.plot_panel.workspace.select()
    ) == 3

    report, _curve, _distribution = write_pdsp_profile_reports(profile, tmp_path)
    text = report.read_text(encoding="utf-8")
    assert text.startswith("MATSAS Small-Angle Scattering Analysis Report")
    assert "scattering_technique: SANS" in text
    assert "contrast_definition: neutron coherent scattering-length density" in text
    assert "X-ray" not in text
    app.destroy()
