from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.multicomponent_fit import fit_contrast_profiles
from gui.multicomponent_media import (
    JOINT_CONTRAST_DISPLAY,
    JOINT_CONTRAST_ID,
    ComponentState,
    dab_component_intensity,
)
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import CONTRAST_MEDIA


def test_contrast_controls_and_state_restore():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(CONTRAST_MEDIA)
    f._family_selected()
    f.model_name.set(JOINT_CONTRAST_DISPLAY)
    f._model_selected()
    f.contrast_correlation_nm.set("12.5")
    assert not hasattr(f, "contrast_sld_triplets")
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    # Projects saved with the former triplet/density fields still load.
    g.import_state({**state, "contrast_sld_triplets": "4,6,0", "contrast_densities": "2.5,1,0.1"})
    assert (
        g.family_name.get() == CONTRAST_MEDIA
        and g.contrast_correlation_nm.get() == "12.5"
    )
    _pre, _model, values, _fit = g.get_contrast_settings()
    assert values["sld_triplets"] == []
    g.destroy()
    f.destroy()
    root.destroy()


def test_contrast_project_round_trip_without_refit():
    q = np.geomspace(0.002, 0.3, 100)
    trip = [4, 6, 0]
    st = ComponentState(0.7, 0.1, 9, 1, 0.002, 0.01)
    y, _ = dab_component_intensity(q, st, tuple(trip))
    profile = SANSProfile("contrast", q, y, np.maximum(0.01 * y, 1e-4), q * 0.002)
    initial = {
        "solid_fraction": 0.7,
        "third_fraction": 0.1,
        "correlation_length_nm": 9,
        "calibration_scale": 1,
        "background_cm1": 0.002,
        "sld_uncertainty_1e6_a2": 0.01,
        "sld_triplets": [trip],
        "densities_g_cm3": [2.5, 1, 0.1],
        "reference_provenance": "dry reference",
    }
    fit_contrast_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        JOINT_CONTRAST_ID,
        JOINT_CONTRAST_DISPLAY,
        initial,
        PDSPFitSettings(max_iterations=500, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    rec = app._profile_record(profile, "contrast", arrays)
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
        restored.model_analysis.results["contrast_matrix_a4"],
        profile.model_analysis.results["contrast_matrix_a4"],
    )
    assert restored.model_analysis.settings["family"] == CONTRAST_MEDIA
