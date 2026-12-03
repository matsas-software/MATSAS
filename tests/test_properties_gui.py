from __future__ import annotations

import tkinter as tk

import numpy as np
import pytest

from gui.gui import MetadataPasteDialog, ProfileCollectionFrame, _property_column_specs
from gui.models import SASProfile
from gui.sas import SASContext, ScatteringTechnique


@pytest.fixture
def root():
    app = tk.Tk()
    app.withdraw()
    try:
        yield app
    finally:
        app.destroy()


def _profile(technique: ScatteringTechnique) -> SASProfile:
    return SASProfile(
        "sample",
        np.array([0.01, 0.02, 0.03]),
        np.array([1.0, 0.8, 0.6]),
        np.full(3, 0.02),
        np.full(3, 0.0001),
        technique=technique,
        wavelength_a=6.0 if technique is ScatteringTechnique.SANS else 1.0,
        xray_energy_kev=None if technique is ScatteringTechnique.SANS else 12.4,
    )


@pytest.mark.parametrize(
    ("technique", "three_phase", "include_densities", "scenario", "count"),
    (
        (ScatteringTechnique.SANS, False, False, "Two-phase Invariant · SANS", 9),
        (ScatteringTechnique.SANS, True, False, "Three-phase Invariant · SANS", 11),
        (ScatteringTechnique.SANS, False, True, "Scattering Models · SANS", 11),
        (ScatteringTechnique.SAXS, False, False, "Two-phase Invariant · SAXS", 11),
        (ScatteringTechnique.SAXS, True, False, "Three-phase Invariant · SAXS", 13),
        (ScatteringTechnique.SAXS, False, True, "Scattering Models · SAXS", 13),
    ),
)
def test_properties_table_instructions_cover_all_six_scenarios(
    technique: ScatteringTechnique,
    three_phase: bool,
    include_densities: bool,
    scenario: str,
    count: int,
) -> None:
    specs = _property_column_specs(technique, three_phase, include_densities)
    text = MetadataPasteDialog.instruction_text(
        technique,
        three_phase,
        include_densities,
    )
    assert len(specs) == count
    assert scenario in text
    for _key, symbol, description, _header in specs:
        assert symbol.lower() in description.lower()
        assert description in text


def test_compact_property_symbols_are_probe_specific() -> None:
    sans = [spec[1] for spec in _property_column_specs(ScatteringTechnique.SANS, False, True)]
    saxs = [spec[1] for spec in _property_column_specs(ScatteringTechnique.SAXS, False, True)]
    assert sans == ["Name", "P", "T", "Scale", "λₙ", "SLD₁", "SLD₂", "SLD₃", "ρ₁", "ρ₂", "ρ₃"]
    assert saxs == ["Name", "P", "T", "Scale", "Eₓ", "λₓ", "ρₑ", "SLD₁", "SLD₂", "SLD₃", "ρ₁", "ρ₂", "ρ₃"]
    two_phase = [spec[1] for spec in _property_column_specs(ScatteringTechnique.SANS, False, False)]
    three_phase = [spec[1] for spec in _property_column_specs(ScatteringTechnique.SANS, True, False)]
    assert two_phase == ["Name", "P", "T", "Scale", "λₙ", "SLD₁", "SLD₂", "ρ₁", "ρ₂"]
    assert three_phase == ["Name", "P", "T", "Scale", "λₙ", "SLD₁", "SLD₂", "SLD₃", "ρ₁", "ρ₂", "ρ₃"]


def test_results_x_options_include_phase_densities_and_phase3() -> None:
    from gui.gui import RESULT_PROPERTY_SPECS

    def options(source: str) -> set[str]:
        return {
            name
            for name, spec in RESULT_PROPERTY_SPECS.items()
            if source in spec["sources"]
        }

    two = options("Two-phase Invariant")
    three = options("Three-phase Invariant")
    models = options("Scattering Models")
    assert {"Density phase 1 (g cm⁻³)", "Density phase 2 (g cm⁻³)"} <= two
    assert "Density phase 3 (g cm⁻³)" not in two
    assert {
        "Density phase 1 (g cm⁻³)",
        "Density phase 2 (g cm⁻³)",
        "Density phase 3 (g cm⁻³)",
        "SLD phase 3 (10⁻⁶ Å⁻²)",
    } <= three
    assert {"SLD phase 3 (10⁻⁶ Å⁻²)", "Density phase 3 (g cm⁻³)"} <= models


def test_full_property_text_sets_phase3_and_densities(root, monkeypatch: pytest.MonkeyPatch) -> None:
    collection = ProfileCollectionFrame(
        root,
        three_phase=False,
        on_display_change=lambda _profiles: None,
        include_densities=True,
    )
    profile = _profile(ScatteringTechnique.SANS)
    collection.set_profiles([profile])
    collection.tree.selection_set("0")
    monkeypatch.setattr("gui.gui.messagebox.showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr("gui.gui.messagebox.showerror", lambda *args, **kwargs: None)
    collection._apply_metadata_text("sample\t3\t50\t6\t4.17\t0\t2.1\t2.65\t1.0\t0.4\n")
    assert profile.sld3_1e6_a2 == 2.1
    assert profile.density1_g_cm3 == 2.65
    assert profile.density2_g_cm3 == 1.0
    assert profile.density3_g_cm3 == 0.4
    table = collection._metadata_table_text([profile])
    assert table.splitlines()[0].endswith("SLD3_1e-6_A-2\tdensity1_g_cm3\tdensity2_g_cm3\tdensity3_g_cm3")


def test_technique_aware_property_text_round_trip(root, monkeypatch: pytest.MonkeyPatch) -> None:
    collection = ProfileCollectionFrame(
        root,
        three_phase=False,
        on_display_change=lambda _profiles: None,
        include_densities=True,
    )
    profile = _profile(ScatteringTechnique.SAXS)
    collection.set_sas_context_provider(
        lambda: SASContext(
            technique=ScatteringTechnique.SAXS,
            wavelength_a=1.0,
            xray_energy_kev=12.4,
        )
    )
    collection.set_profiles([profile])
    collection.tree.selection_set("0")
    monkeypatch.setattr("gui.gui.messagebox.showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr("gui.gui.messagebox.showerror", lambda *args, **kwargs: None)

    text = (
        "name\tpressure_MPa\ttemperature_C\txray_energy_keV\t"
        "xray_wavelength_A\telectron_density_e_A-3\tSLD1_1e-6_A-2\t"
        "SLD2_1e-6_A-2\tdensity1_g_cm3\tdensity2_g_cm3\n"
        "sample\t8.5\t42\t13.0\t0.954\t0.72\t11.1\t9.2\t2.65\t1.05\n"
    )
    collection._apply_metadata_text(text)

    assert profile.pressure_mpa == 8.5
    assert profile.temperature_c == 42.0
    assert profile.xray_energy_kev == 13.0
    assert profile.wavelength_a == 0.954
    assert profile.contrast_metadata["electron_density_e_A-3"] == 0.72
    assert profile.sld1_1e6_a2 == 11.1
    assert profile.sld2_1e6_a2 == 9.2
    assert profile.density1_g_cm3 == 2.65
    assert profile.density2_g_cm3 == 1.05


def test_legacy_property_text_remains_supported(root, monkeypatch: pytest.MonkeyPatch) -> None:
    collection = ProfileCollectionFrame(
        root,
        three_phase=False,
        on_display_change=lambda _profiles: None,
    )
    profile = _profile(ScatteringTechnique.SANS)
    collection.set_profiles([profile])
    collection.tree.selection_set("0")
    monkeypatch.setattr("gui.gui.messagebox.showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr("gui.gui.messagebox.showerror", lambda *args, **kwargs: None)

    collection._apply_metadata_text("sample\t3\t50\t4.17\t0\n")
    assert profile.pressure_mpa == 3.0
    assert profile.temperature_c == 50.0
    assert profile.sld1_1e6_a2 == 4.17
    assert profile.sld2_1e6_a2 == 0.0
    assert profile.wavelength_a == 6.0
