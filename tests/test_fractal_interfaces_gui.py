import io
import json
import tkinter as tk

import numpy as np

from gui.fractal_media import (
    SURFACE_FRACTAL_ID,
    SurfaceFractalParameters,
    surface_fractal_intensity,
)
from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import fit_interface_profiles
from gui.porous_registry import FRACTAL_INTERFACES


def test_interface_family_dynamic_controls_and_state():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(FRACTAL_INTERFACES)
    f._family_selected()
    assert f.family_name.get() == FRACTAL_INTERFACES
    assert f.surface_dimension.get() == "2.5"
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert g.family_name.get() == FRACTAL_INTERFACES
    assert g.model_name.get() == f.model_name.get()
    g.destroy()
    f.destroy()
    root.destroy()


def test_interface_analysis_record_round_trip_without_refit():
    q = np.geomspace(5e-4, 0.3, 100)
    y = surface_fractal_intensity(q, SurfaceFractalParameters(2.5, 0.7, 40, 2, 0.01))
    p = SANSProfile("sf", q, y, np.maximum(y * 0.01, 1e-4), q * 0.01)
    fit_interface_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        SURFACE_FRACTAL_ID,
        "Finite-Domain Surface Fractal",
        {
            "surface_dimension": 2.4,
            "lower_cutoff_nm": 0.8,
            "upper_cutoff_nm": 35,
            "amplitude_cm1": 1.8,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=800, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(p, "sf", arrays)
    b = io.BytesIO()
    np.savez_compressed(b, **arrays)
    with np.load(io.BytesIO(b.getvalue()), allow_pickle=False) as z:
        restored = app._record_profile(json.loads(json.dumps(record)), z)
    app.destroy()
    assert restored.model_analysis is not None
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity, p.model_analysis.fitted_intensity
    )
    assert restored.model_analysis.settings["family"] == FRACTAL_INTERFACES
