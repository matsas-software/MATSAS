from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.layered_fit import fit_layered_profiles
from gui.layered_media import (
    FINITE_STACK_DISPLAY,
    FINITE_STACK_ID,
    LAMELLA_DISPLAY,
    LayeredParameters,
    layered_intensity,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import LAYERED_CLAY


def test_layered_family_controls_and_state():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(LAYERED_CLAY)
    f._family_selected()
    assert f.model_name.get() == LAMELLA_DISPLAY
    f.model_name.set(FINITE_STACK_DISPLAY)
    f._model_selected()
    f.layered_global_series.set(True)
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert g.family_name.get() == LAYERED_CLAY and bool(g.layered_global_series.get())
    g.destroy()
    f.destroy()
    root.destroy()


def test_layered_project_round_trip_without_refit():
    q = np.geomspace(0.003, 0.25, 100)
    p = LayeredParameters(3, 5, 8, 0.02, 0.05, 4, 6, 0.08, 0.001)
    y, _ = layered_intensity(q, FINITE_STACK_ID, p)
    profile = SANSProfile("slit", q, y, np.maximum(0.01 * y, 1e-5), q * 0.003)
    fit_layered_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        FINITE_STACK_ID,
        FINITE_STACK_DISPLAY,
        {**p.__dict__},
        PDSPFitSettings(max_iterations=500, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    rec = app._profile_record(profile, "slit", arrays)
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    with np.load(io.BytesIO(buf.getvalue()), allow_pickle=False) as stored:
        restored = app._record_profile(json.loads(json.dumps(rec)), stored)
    app.destroy()
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
    assert restored.model_analysis.settings["family"] == LAYERED_CLAY
