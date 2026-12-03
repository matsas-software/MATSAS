from __future__ import annotations

from pathlib import Path

import numpy as np

from gui.gui import APP_RELEASE, APP_VERSION, FILE_TYPES, SANSApplication
from gui.models import SASProfile
from gui.sas import ScatteringTechnique

ROOT = Path(__file__).resolve().parents[1]


def _profile(technique: str) -> SASProfile:
    q = np.array([0.01, 0.02, 0.03])
    return SASProfile(
        "sample",
        q,
        np.array([1.0, 0.8, 0.6]),
        np.full(3, 0.02),
        np.full(3, 0.0001),
        technique=technique,
        wavelength_a=6.0 if technique == "SANS" else 1.0,
        xray_energy_kev=None if technique == "SANS" else 12.4,
    )


def test_focused_release_and_sas_file_filter() -> None:
    assert APP_VERSION == "2026.1.0"
    assert APP_RELEASE == "R2026.1"
    assert FILE_TYPES[0][0] == "Supported SAS files"


def test_prominent_project_technique_bar_is_not_in_status_bar() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        assert app.technique_combo.master is app.project_bar
        assert app.project_bar.winfo_manager() == "pack"
        assert app.technique_combo.master is not app.status_frame
        assert [app.notebook.tab(i, "text") for i in range(3)] == [
            "Two-phase Invariant",
            "Three-phase Invariant",
            "Scattering Models",
        ]
    finally:
        app.destroy()


def test_saxs_properties_and_analysis_are_visibly_probe_aware() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        app.set_scattering_technique("SAXS")
        collection = app.two_phase_models_tab.collection
        profile = _profile("SAXS")
        profile.contrast_metadata["electron_density_e_A-3"] = 0.66
        collection.set_profiles([profile], [0])
        collection.tree.selection_set("0")
        collection.apply_selection_to_properties()
        collection.refresh_probe_labels()
        labels = [str(widget.cget("text")) for widget in collection.metadata_inner.winfo_children() if widget.winfo_class() == "TLabel"]
        assert "Eₓ" in labels
        assert "λₓ" in labels
        assert "ρₑ" in labels
        assert "X-ray SLD" in str(collection.metadata_units_label.cget("text"))
        assert str(collection.xray_sld_button.cget("text")) == "Calculate X-ray SLD"
        assert "SAXS · X-ray contrast" in str(app.two_phase_models_tab.settings.technique_indicator.cget("text"))
        assert "SAXS project" in app.two_phase_models_tab.settings._preprocessing_help_text()
        assert "electron density" in app.two_phase_models_tab.settings._model_help_text()
        assert "relative or unverified" in app.two_phase_models_tab.settings._algorithm_help_text().lower()
    finally:
        app.destroy()


def test_sans_properties_and_analysis_are_visibly_probe_aware() -> None:
    app = SANSApplication()
    app.withdraw()
    try:
        collection = app.two_phase_models_tab.collection
        profile = _profile("SANS")
        collection.set_profiles([profile], [0])
        collection.tree.selection_set("0")
        collection.apply_selection_to_properties()
        collection.refresh_probe_labels()
        labels = [str(widget.cget("text")) for widget in collection.metadata_inner.winfo_children() if widget.winfo_class() == "TLabel"]
        assert "λₙ" in labels
        assert "Eₓ" not in labels
        assert "Neutron SLD" in str(collection.metadata_units_label.cget("text"))
        assert collection.xray_sld_button.winfo_manager() == ""
        assert collection.neutron_sld_button.winfo_manager() == "pack"
        assert str(collection.neutron_sld_button.cget("text")) == "Calculate Neutron SLD"
        assert "SANS · neutron contrast" in str(app.two_phase_models_tab.settings.technique_indicator.cget("text"))
    finally:
        app.destroy()


def test_help_documents_cover_requested_sans_saxs_topics() -> None:
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    technical = (ROOT / "TECHNICAL_DETAILS.md").read_text(encoding="utf-8")
    for heading in (
        # SANS and SAXS workflows and their comparison
        "## 5. Choosing SANS or SAXS",
        "| Calculator | Calculate Neutron SLD | Calculate X-ray SLD |",
        # Neutron and X-ray SLD calculators
        "## 9. Calculating scattering-length densities",
        # Absolute and relative intensity
        "### 4.3 Absolute and relative intensity",
        # Contrast-series analysis
        "### 15.8 Multiphase and Contrast-Variation Media",
        "Joint Contrast-Series Correlation",
        # ASAXS limitation
        "Anomalous SAXS near an absorption edge is not supported",
    ):
        assert heading in manual
    assert "### 9.1 A pure material" in manual
    assert "### 9.3 The material library" in manual
    assert "| Quartz | Mineral | `SiO2` | 2.65 |" in manual
    assert "| Heavy water | Fluid | `D2O` | 1.106 |" in manual
    assert "## 2. Scattering technique and contrast" in technical
    assert "### 2.1 Neutron scattering-length density (SANS)" in technical
    assert "### 2.2 X-ray scattering-length density (SAXS)" in technical
    assert "### 2.4 Anomalous SAXS guard" in technical
    assert "\\rho_X = r_e\\, n_e" in technical
    assert "f(E) = f_0 + f'(E) + i\\,f''(E)" in technical
