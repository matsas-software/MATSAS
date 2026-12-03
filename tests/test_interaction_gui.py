from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.interaction_fit import fit_interaction_profiles
from gui.interaction_media import (
    HARD_SPHERE_DISPLAY,
    HARD_SPHERE_ID,
    InteractionParameters,
    coupled_intensity,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import INTERACTIONS


def test_interaction_controls_and_state_restore():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(INTERACTIONS)
    f._family_selected()
    assert f.model_name.get() == HARD_SPHERE_DISPLAY
    f.interaction_volume_fraction.set(".18")
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert (
        g.family_name.get() == INTERACTIONS
        and g.interaction_volume_fraction.get() == ".18"
    )
    g.destroy()
    f.destroy()
    root.destroy()


def test_interaction_project_round_trip_without_refit():
    q = np.geomspace(0.002, 0.3, 100)
    p = InteractionParameters(
        radius_nm=8, volume_fraction=0.15, scale_cm1=1.2, background_cm1=0.002
    )
    y, _ = coupled_intensity(q, HARD_SPHERE_ID, p)
    profile = SANSProfile("interaction", q, y, np.maximum(0.01 * y, 1e-5), q * 0.002)
    fit_interaction_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        HARD_SPHERE_ID,
        HARD_SPHERE_DISPLAY,
        {**p.__dict__},
        PDSPFitSettings(max_iterations=400, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    rec = app._profile_record(profile, "interaction", arrays)
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    with np.load(io.BytesIO(buf.getvalue()), allow_pickle=False) as stored:
        restored = app._record_profile(json.loads(json.dumps(rec)), stored)
    app.destroy()
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
    np.testing.assert_allclose(
        restored.model_analysis.results["structure_factor"],
        profile.model_analysis.results["structure_factor"],
    )
    assert restored.model_analysis.settings["family"] == INTERACTIONS
