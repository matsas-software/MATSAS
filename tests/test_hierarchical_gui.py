from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.hierarchical_fit import fit_hierarchical_profiles
from gui.hierarchical_media import (
    TEUBNER_STREY_DISPLAY,
    TEUBNER_STREY_ID,
    UNIFIED_DISPLAY,
    TeubnerStreyParameters,
    teubner_strey_intensity,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import HIERARCHICAL_BICONTINUOUS


def test_hierarchy_add_remove_controls_and_state():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(HIERARCHICAL_BICONTINUOUS)
    f._family_selected()
    assert f.model_name.get() == UNIFIED_DISPLAY
    f._hierarchy_level_delta(1)
    assert f.hierarchy_level_count.get() == "2"
    f._hierarchy_level_delta(-1)
    assert f.hierarchy_level_count.get() == "1"
    state = f.export_state()
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert g.family_name.get() == HIERARCHICAL_BICONTINUOUS
    g.destroy()
    f.destroy()
    root.destroy()


def test_hierarchical_record_round_trip_without_refit():
    q = np.geomspace(1e-3, 0.25, 100)
    y = teubner_strey_intensity(q, TeubnerStreyParameters(30, 8, 1.5, 0.01))
    p = SANSProfile("ts", q, y, np.maximum(0.01 * y, 1e-4), q * 0.01)
    fit_hierarchical_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        TEUBNER_STREY_ID,
        TEUBNER_STREY_DISPLAY,
        {
            "periodicity_nm": 29,
            "correlation_length_nm": 7.5,
            "amplitude_cm1": 1.4,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=900, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    rec = app._profile_record(p, "ts", arrays)
    b = io.BytesIO()
    np.savez_compressed(b, **arrays)
    with np.load(io.BytesIO(b.getvalue()), allow_pickle=False) as z:
        restored = app._record_profile(json.loads(json.dumps(rec)), z)
    app.destroy()
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity, p.model_analysis.fitted_intensity
    )
    assert restored.model_analysis.settings["family"] == HIERARCHICAL_BICONTINUOUS
