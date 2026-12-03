from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.core_shell_fit import fit_core_shell_profiles
from gui.core_shell_media import (
    CORE_SHELL_SPHERE_DISPLAY,
    CORE_SHELL_SPHERE_ID,
    THICKNESS_MODE,
    TOTAL_SIZE_MODE,
    CoreShellParameters,
    core_shell_intensity,
)
from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import CORE_SHELL_LAYERS


def test_core_shell_family_dynamic_settings_and_state():
    root = tk.Tk()
    root.withdraw()
    f = PDSPAnalysisSettingsFrame(root, lambda: None)
    f.family_name.set(CORE_SHELL_LAYERS)
    f._family_selected()
    assert f.model_name.get() == CORE_SHELL_SPHERE_DISPLAY
    f.core_shell_distribution_mode.set(THICKNESS_MODE)
    f._rebuild_model_settings()
    state = f.export_state()
    assert state["core_shell_distribution_mode"] == THICKNESS_MODE
    g = PDSPAnalysisSettingsFrame(root, lambda: None)
    g.import_state(state)
    assert (
        g.family_name.get() == CORE_SHELL_LAYERS
        and g.core_shell_distribution_mode.get() == THICKNESS_MODE
    )
    g.destroy()
    f.destroy()
    root.destroy()


def test_core_shell_project_record_round_trip_without_refit():
    q = np.geomspace(1e-3, 0.22, 100)
    p = CoreShellParameters(10, 2, 4, 1.5, 6, scale=0.08, distribution_width=0.04)
    y, _ = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
    profile = SANSProfile("coat", q, y, np.maximum(0.01 * y, 1e-5), q * 0.005)
    fit_core_shell_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        CORE_SHELL_SPHERE_ID,
        CORE_SHELL_SPHERE_DISPLAY,
        TOTAL_SIZE_MODE,
        {**p.__dict__},
        PDSPFitSettings(max_iterations=600, use_d_q=True, robust_loss="linear"),
    )
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(profile, "coat", arrays)
    buf = io.BytesIO()
    np.savez_compressed(buf, **arrays)
    with np.load(io.BytesIO(buf.getvalue()), allow_pickle=False) as stored:
        restored = app._record_profile(json.loads(json.dumps(record)), stored)
    app.destroy()
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
    assert restored.model_analysis.settings["family"] == CORE_SHELL_LAYERS
