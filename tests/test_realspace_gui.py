from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPPreprocessingSettings
from gui.porous_registry import REALSPACE_MEDIA
from gui.realspace_fit import fit_realspace_profiles
from gui.realspace_media import FINITE_IFT_DISPLAY, FINITE_IFT_ID
from gui.shape_models import sphere_form_factor


def test_realspace_controls_and_state_restore():
    root = tk.Tk()
    root.withdraw()
    frame = PDSPAnalysisSettingsFrame(root, lambda: None)
    frame.family_name.set(REALSPACE_MEDIA)
    frame._family_selected()
    assert frame.model_name.get() == FINITE_IFT_DISPLAY
    frame.realspace_dmax_nm.set("24.0")
    frame.realspace_scan_dmax.set(True)
    state = frame.export_state()
    restored = PDSPAnalysisSettingsFrame(root, lambda: None)
    restored.import_state(state)
    assert restored.family_name.get() == REALSPACE_MEDIA
    assert restored.realspace_dmax_nm.get() == "24.0"
    assert restored.realspace_scan_dmax.get()
    restored.destroy()
    frame.destroy()
    root.destroy()


def test_realspace_project_round_trip_without_recalculation():
    q = np.geomspace(0.0015, 0.28, 120)
    y = sphere_form_factor(q, np.array([80.0]))[:, 0]
    profile = SANSProfile("real", q, y, np.full_like(q, 0.004), q * 0.001)
    fit_realspace_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        FINITE_IFT_ID,
        FINITE_IFT_DISPLAY,
        {
            "dmax_nm": 16.0,
            "r_bins": 64,
            "regularization": 1e-4,
            "positivity": True,
            "scan_dmax": False,
            "dmax_min_nm": 12.0,
            "dmax_max_nm": 20.0,
            "dmax_count": 5,
        },
    )
    saved = np.array(profile.model_analysis.results["p_r"], copy=True)
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(profile, "realspace", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as stored:
        reopened = app._record_profile(json.loads(json.dumps(record)), stored)
    app.destroy()
    np.testing.assert_allclose(reopened.model_analysis.results["p_r"], saved)
    np.testing.assert_allclose(
        reopened.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
