from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np
import pytest

from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import fit_random_profiles
from gui.porous_registry import RANDOM_MEDIA
from gui.random_media import (
    ABSOLUTE_MODE,
    DAB_DISPLAY,
    DAB_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    random_medium_intensity,
)


def test_random_family_dynamic_settings_hide_finite_geometry_controls():
    root = tk.Tk()
    root.withdraw()
    frame = PDSPAnalysisSettingsFrame(root, lambda: None)
    frame.family_name.set(RANDOM_MEDIA)
    frame._family_selected()
    assert frame.model_name.get() == DAB_DISPLAY
    assert hasattr(frame, "random_normalization_combo")
    texts = []

    def visit(widget):
        for child in widget.winfo_children():
            try:
                texts.append(str(child.cget("text")))
            except tk.TclError:
                pass
            visit(child)

    visit(frame.model_settings_body)
    assert "Distribution basis" not in texts
    frame.normalization_mode.set(ABSOLUTE_MODE)
    frame._normalization_selected()
    settings = frame.export_state()
    assert settings["family_name"] == RANDOM_MEDIA
    assert settings["normalization_mode"] == ABSOLUTE_MODE
    frame.destroy()
    root.destroy()


def test_random_analysis_serialization_round_trip_without_refit():
    q = np.geomspace(7e-4, 0.18, 80)
    truth = RandomMediumParameters(16.0, 2.4, 0.02)
    intensity = random_medium_intensity(DAB_MODEL_ID, q, truth, RELATIVE_MODE)
    profile = SANSProfile(
        "random_serialized",
        q,
        intensity,
        np.maximum(intensity * 0.015, 0.001),
        q * 0.015,
    )
    fit_random_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        DAB_MODEL_ID,
        DAB_DISPLAY,
        RELATIVE_MODE,
        {"correlation_length_nm": 12.0, "amplitude_cm1": 2.0, "background_cm1": 0.0},
        PDSPFitSettings(max_iterations=700, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(profile, "random_roundtrip", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as loaded:
        restored = app._record_profile(json.loads(json.dumps(record)), loaded)
    app.destroy()
    assert restored.model_analysis is not None
    assert restored.model_analysis.model_name == profile.model_analysis.model_name
    assert restored.model_analysis.results["correlation_length_nm"] == pytest.approx(
        profile.model_analysis.results["correlation_length_nm"]
    )
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
    assert (
        restored.model_analysis.results["correlation_gamma"]
        == profile.model_analysis.results["correlation_gamma"]
    )
