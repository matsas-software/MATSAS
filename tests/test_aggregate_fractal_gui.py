from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.aggregate_fractal import (
    MASS_FRACTAL_DISPLAY,
    MASS_FRACTAL_ID,
    MassFractalParameters,
    mass_fractal_intensity,
)
from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import fit_aggregate_fractal_profiles
from gui.porous_registry import FRACTAL_INTERFACES


def test_aggregate_controls_and_state_round_trip():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(FRACTAL_INTERFACES)
    f._family_selected()
    f.model_name.set(MASS_FRACTAL_DISPLAY)
    f._model_selected()
    assert f.mass_dimension.get() == "2.2"
    state = f.export_state()
    assert state["aggregate_primary_nm"] == "1.0"
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert g.model_name.get() == MASS_FRACTAL_DISPLAY
    g.destroy()
    f.destroy()
    root.destroy()


def test_aggregate_analysis_record_restores_without_refit():
    q = np.geomspace(5e-4, 0.3, 100)
    y = mass_fractal_intensity(q, MassFractalParameters(2.2, 1, 45, 2, 0.01))
    p = SANSProfile("m", q, y, np.maximum(0.01 * y, 1e-4), q * 0.01)
    fit_aggregate_fractal_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        MASS_FRACTAL_ID,
        MASS_FRACTAL_DISPLAY,
        {
            "mass_dimension": 2.1,
            "primary_unit_nm": 1.1,
            "correlation_length_nm": 40,
            "amplitude_cm1": 1.8,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=800, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(p, "agg", arrays)
    b = io.BytesIO()
    np.savez_compressed(b, **arrays)
    with np.load(io.BytesIO(b.getvalue()), allow_pickle=False) as z:
        restored = app._record_profile(json.loads(json.dumps(record)), z)
    app.destroy()
    assert restored.model_analysis is not None
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity, p.model_analysis.fitted_intensity
    )
    assert restored.model_analysis.settings["model_id"] == MASS_FRACTAL_ID
