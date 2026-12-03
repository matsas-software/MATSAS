from __future__ import annotations

import io
import json
import tkinter as tk

import numpy as np

from gui.composite_fit import fit_composite_profiles
from gui.composite_media import (
    SPHERE_KIND,
    TEMPLATE_PORE_BANDS,
    composition_intensity,
    graph_with_scales,
    template_graph,
)
from gui.gui import PDSPAnalysisSettingsFrame, SANSApplication
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_registry import COMPOSITE_MEDIA


def test_composite_builder_controls_and_state_restore():
    root = tk.Tk()
    root.withdraw()
    frame = PDSPAnalysisSettingsFrame(root, lambda: None)
    frame.family_name.set(COMPOSITE_MEDIA)
    frame._family_selected()
    assert frame.composite_template.get()
    frame.composite_template.set(TEMPLATE_PORE_BANDS)
    frame._composite_template_selected()
    assert frame.composite_kinds.get().split(";") == [
        SPHERE_KIND,
        SPHERE_KIND,
        SPHERE_KIND,
    ]
    frame.composite_kind_choice.set(SPHERE_KIND)
    frame._composite_add()
    assert len(frame.composite_kinds.get().split(";")) == 4
    state = frame.export_state()
    restored = PDSPAnalysisSettingsFrame(root, lambda: None)
    restored.import_state(state)
    assert restored.family_name.get() == COMPOSITE_MEDIA
    assert restored.composite_kinds.get() == frame.composite_kinds.get()
    restored.destroy()
    frame.destroy()
    root.destroy()


def test_composite_project_round_trip_preserves_topology_without_refit():
    q = np.geomspace(0.002, 0.28, 120)
    graph = graph_with_scales(
        template_graph(TEMPLATE_PORE_BANDS), np.array([1.0, 0.4, 0.2]), 0.002
    )
    y, _ = composition_intensity(q, graph)
    profile = SANSProfile("composite", q, y, np.maximum(0.01 * y, 1e-5), q * 0.001)
    fit_composite_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        "Bounded Composite Builder",
        (SPHERE_KIND, SPHERE_KIND, SPHERE_KIND),
        TEMPLATE_PORE_BANDS,
        0.0,
        PDSPFitSettings(use_d_q=True),
    )
    topology = json.loads(json.dumps(profile.model_analysis.results["graph_topology"]))
    app = SANSApplication()
    app.withdraw()
    arrays = {}
    record = app._profile_record(profile, "composite", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as stored:
        reopened = app._record_profile(json.loads(json.dumps(record)), stored)
    app.destroy()
    assert reopened.model_analysis.results["graph_topology"] == topology
    np.testing.assert_allclose(
        reopened.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
