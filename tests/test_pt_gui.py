from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import PT_EXSOLUTION, PT_SORPTION
from gui.pt_fit import fit_pt_profiles
from gui.pt_media import (
    GAS_LAYER_DISPLAY,
    GAS_LAYER_ID,
    PTParameters,
    pt_intensity,
)


def test_pt_controls_and_state_restore():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(PT_SORPTION)
    f._family_selected()
    f.model_name.set(GAS_LAYER_DISPLAY)
    f._model_selected()
    f.pt_gas.set("CH4")
    f.pt_langmuir_pressure.set("4.5")
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert g.family_name.get() == PT_SORPTION and g.pt_langmuir_pressure.get() == "4.5"
    _pre, model_id, values, _fit = g.get_pt_settings()
    assert model_id == GAS_LAYER_ID and values["gas"] == "CH4"
    # Sorption has no liquid and no exsolution inputs; exsolution has no sorption inputs.
    assert "liquid_sld_1e6_a2" not in values and "onset_mpa" not in values
    g.family_name.set(PT_EXSOLUTION)
    g._family_selected()
    _pre, _model_id, exs, _fit = g.get_pt_settings()
    assert "liquid_sld_1e6_a2" in exs and "langmuir_pressure_mpa" not in exs
    labels = [
        w.cget("text")
        for host in g.model_settings_body.winfo_children()
        for w in host.winfo_children()
        if w.winfo_class() == "TLabel"
    ]
    assert not any("CO2" in text for text in labels)
    g.destroy()
    f.destroy()
    root.destroy()


def test_pt_project_round_trip_preserves_evaluated_properties():
    q = np.geomspace(0.002, 0.25, 90)
    p = PTParameters(gas="CO2")
    y, _ = pt_intensity(q, 1.2, 323.15, GAS_LAYER_ID, p)
    profile = SANSProfile(
        "pt",
        q,
        y,
        np.maximum(0.01 * y, 1e-4),
        q * 0.002,
        pressure_mpa=1.2,
        temperature_c=50,
    )
    fit_pt_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        GAS_LAYER_ID,
        GAS_LAYER_DISPLAY,
        {**p.__dict__},
        PDSPFitSettings(max_iterations=400, use_d_q=True, robust_loss="linear"),
    )
    saved = profile.model_analysis.settings["evaluated_property_state"].copy()
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    rec = app._profile_record(profile, "pt", arrays)
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    with np.load(io.BytesIO(buf.getvalue()), allow_pickle=False) as stored:
        restored = app._record_profile(json.loads(json.dumps(rec)), stored)
    app.destroy()
    assert restored.model_analysis.settings["evaluated_property_state"] == saved
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
