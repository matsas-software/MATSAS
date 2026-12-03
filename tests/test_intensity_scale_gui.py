from __future__ import annotations

import gc
import os
import sys
import tkinter as tk
from pathlib import Path
from tkinter import ttk

import matplotlib.pyplot as plt
import pytest

if sys.platform.startswith("linux") and not os.environ.get("DISPLAY"):
    pytest.skip(
        "Tk GUI tests require a display; run with xvfb-run on headless Linux.",
        allow_module_level=True,
    )

from gui import gui
from gui.analysis import AnalysisSettings, analyze_two_phase
from gui.gui import (
    ProfileCollectionFrame,
    ReferenceFrame,
    _previous_property_keys,
    _property_column_specs,
)
from gui.io import read_sas_profile_file
from gui.sas import IntensityScale, ScatteringTechnique

DEMO = Path(__file__).resolve().parents[1] / "examples" / "demo_data"
SCALE_LABELS = ["Absolute", "Relative", "Unknown/unverified"]
SCALE_TOOLTIP = "Intensity scale (Absolute, Relative or Unknown/unverified)"


@pytest.fixture
def root(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    window = tk.Tk()
    window.withdraw()
    yield window
    window.destroy()
    plt.close("all")
    gc.collect()


def _unknown_profile(name: str = "sample"):
    profile = read_sas_profile_file(
        DEMO / "sandstone_dry_reference.csv",
        technique=ScatteringTechnique.SANS,
        intensity_scale=IntensityScale.UNKNOWN,
    )
    profile.name = name
    profile.sld1_1e6_a2 = 4.17
    profile.sld2_1e6_a2 = 0.0
    return profile


def _descendants(widget: tk.Misc):
    for child in widget.winfo_children():
        yield child
        yield from _descendants(child)


@pytest.mark.parametrize("technique", list(ScatteringTechnique))
@pytest.mark.parametrize(
    ("three_phase", "include_densities"),
    ((False, False), (True, False), (False, True)),
)
def test_scale_column_follows_temperature_in_every_workspace(
    technique: ScatteringTechnique, three_phase: bool, include_densities: bool
) -> None:
    specs = _property_column_specs(technique, three_phase, include_densities)
    keys = [spec[0] for spec in specs]
    assert keys.index("intensity_scale") == keys.index("temperature") + 1
    spec = specs[keys.index("intensity_scale")]
    assert spec == ("intensity_scale", "Scale", SCALE_TOOLTIP, "intensity_scale")
    # Older paste layouts must not gain the new column.
    assert "intensity_scale" not in _previous_property_keys(
        technique, three_phase, include_densities
    )


def test_scale_aliases_parse() -> None:
    assert IntensityScale.parse("abs") is IntensityScale.ABSOLUTE
    assert IntensityScale.parse("rel") is IntensityScale.RELATIVE
    assert IntensityScale.parse("unknown") is IntensityScale.UNKNOWN
    assert [scale.value for scale in IntensityScale] == SCALE_LABELS


def test_scale_dropdown_shows_current_value_and_absolute_enables_fractions(
    root: tk.Tk,
) -> None:
    collection = ProfileCollectionFrame(
        root, three_phase=False, on_display_change=lambda _profiles: None
    )
    profile = _unknown_profile()
    collection.set_profiles([profile])
    collection.tree.selection_set("0")
    collection.apply_selection_to_properties()

    combos = [
        widget
        for widget in _descendants(collection.metadata_inner)
        if isinstance(widget, ttk.Combobox)
    ]
    assert len(combos) == 1
    assert list(combos[0].cget("values")) == SCALE_LABELS
    assert combos[0].get() == "Unknown/unverified"

    settings = AnalysisSettings()
    withheld = analyze_two_phase(profile, settings)
    assert withheld.results["absolute_fraction_inversion_performed"] is False
    profile.analysis = withheld

    row = collection._metadata_rows[id(profile)]
    row["vars"]["intensity_scale"].set("Absolute")
    collection.apply_metadata()
    assert profile.intensity_scale is IntensityScale.ABSOLUTE
    assert profile.analysis is None  # stale results invalidated

    analysis = analyze_two_phase(profile, settings)
    assert analysis.results["absolute_fraction_inversion_performed"] is True
    assert 0.0 <= analysis.results["phase2_volume_fraction"] <= 1.0

    # A blank cell keeps the current value; aliases are accepted.
    collection._metadata_rows[id(profile)]["vars"]["intensity_scale"].set("")
    collection.apply_metadata()
    assert profile.intensity_scale is IntensityScale.ABSOLUTE
    collection._metadata_rows[id(profile)]["vars"]["intensity_scale"].set("rel")
    collection.apply_metadata()
    assert profile.intensity_scale is IntensityScale.RELATIVE


def test_scale_copy_and_paste_round_trip(root: tk.Tk) -> None:
    collection = ProfileCollectionFrame(
        root, three_phase=False, on_display_change=lambda _profiles: None
    )
    profile = _unknown_profile()
    collection.set_profiles([profile])
    collection.tree.selection_set("0")

    # Current format: name, P, T, Scale, λ, SLD1, SLD2, ρ1, ρ2.
    collection._apply_metadata_text("sample\t3\t50\tabs\t6\t4.17\t0\t2.65\t1.0\n")
    assert profile.intensity_scale is IntensityScale.ABSOLUTE
    assert profile.wavelength_a == 6.0
    assert profile.density2_g_cm3 == 1.0

    table = collection._metadata_table_text([profile])
    header, row = table.splitlines()
    assert header.split("\t")[3] == "intensity_scale"
    assert row.split("\t")[3] == "Absolute"

    profile.intensity_scale = IntensityScale.UNKNOWN
    collection._apply_metadata_text(table)
    assert profile.intensity_scale is IntensityScale.ABSOLUTE

    # Blank scale cell keeps the current value.
    collection._apply_metadata_text("sample\t3\t50\t\t6\t4.17\t0\t2.65\t1.0\n")
    assert profile.intensity_scale is IntensityScale.ABSOLUTE


def test_pre_scale_paste_formats_still_work(root: tk.Tk) -> None:
    collection = ProfileCollectionFrame(
        root, three_phase=False, on_display_change=lambda _profiles: None
    )
    profile = _unknown_profile()
    collection.set_profiles([profile])
    collection.tree.selection_set("0")

    # R2026.3.12 layout without Scale: name, P, T, λ, SLD1, SLD2, ρ1, ρ2.
    collection._apply_metadata_text("sample\t3\t50\t6.5\t4.17\t0\t2.65\t1.0\n")
    assert profile.wavelength_a == 6.5
    assert profile.sld1_1e6_a2 == 4.17
    assert profile.density1_g_cm3 == 2.65
    assert profile.density2_g_cm3 == 1.0
    assert profile.intensity_scale is IntensityScale.UNKNOWN

    # R2026.3.10 layout: name, P, T, λ, SLD1, SLD2.
    collection._apply_metadata_text("sample\t4\t40\t7\t4.0\t0.5\n")
    assert profile.pressure_mpa == 4.0
    assert profile.wavelength_a == 7.0
    assert profile.sld2_1e6_a2 == 0.5
    assert profile.intensity_scale is IntensityScale.UNKNOWN


def test_reference_scale_field(root: tk.Tk) -> None:
    frame = ReferenceFrame(root, lambda: None)
    reference = _unknown_profile("reference")
    frame.set_reference(reference, False)
    assert frame.vars["intensity_scale"].get() == "Unknown/unverified"
    frame.vars["sld1"].set("4.17")
    frame.vars["sld2"].set("0")
    frame.vars["intensity_scale"].set("Absolute")
    frame.apply_metadata()
    assert reference.intensity_scale is IntensityScale.ABSOLUTE


def test_project_round_trip_keeps_intensity_scale(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    from gui.gui import SANSApplication

    absolute = _unknown_profile("absolute_sample")
    absolute.intensity_scale = IntensityScale.ABSOLUTE
    relative = _unknown_profile("relative_sample")
    relative.intensity_scale = IntensityScale.RELATIVE
    unknown = _unknown_profile("unknown_sample")
    reference = _unknown_profile("reference")
    reference.intensity_scale = IntensityScale.ABSOLUTE

    app = SANSApplication()
    app.withdraw()
    app.two_phase_tab.collection.set_profiles([absolute, relative, unknown])
    app.three_phase_tab.reference_frame.set_reference(reference, False)
    project = tmp_path / "scales.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(gui.filedialog, "askopenfilename", lambda **kwargs: str(project))
    restored.open_project()
    scales = {
        profile.name: profile.intensity_scale
        for profile in restored.two_phase_tab.collection.profiles
    }
    assert scales == {
        "absolute_sample": IntensityScale.ABSOLUTE,
        "relative_sample": IntensityScale.RELATIVE,
        "unknown_sample": IntensityScale.UNKNOWN,
    }
    frame = restored.three_phase_tab.reference_frame
    assert frame.reference is not None
    assert frame.reference.intensity_scale is IntensityScale.ABSOLUTE
    assert frame.vars["intensity_scale"].get() == "Absolute"
    restored.destroy()
