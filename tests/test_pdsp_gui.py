from __future__ import annotations

import io
import json
import tkinter as tk
from pathlib import Path
from tkinter import ttk

import numpy as np
import pytest

from gui import gui
from gui.gui import SANSApplication, TwoPhaseModelsTab
from gui.models import SANSProfile
from gui.pdsp import (
    PDSPFitSettings,
    PDSPModelSettings,
    PDSPPreprocessingSettings,
    fit_pdsp_profile,
    sphere_form_factor,
)


def _profile(name: str = "model_sample") -> SANSProfile:
    q = np.logspace(-3, -0.4, 110)
    radius_nm = np.geomspace(1.2, 70.0, 48)
    radius_a = radius_nm * 10.0
    shape = np.exp(-0.5 * ((np.log(radius_nm) - np.log(13.0)) / 0.5) ** 2)
    phi = 0.10 * shape / np.sum(shape)
    intensity = (
        (4.17e-6) ** 2
        * 1.0e8
        * sphere_form_factor(q, radius_a)
        @ (phi * (4 * np.pi * radius_a**3 / 3))
    )
    return SANSProfile(
        name=name,
        q=q,
        intensity=intensity,
        d_intensity=np.maximum(0.02 * intensity, 1e-5),
        d_q=0.02 * q,
        pressure_mpa=5.0,
        temperature_c=25.0,
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
        density1_g_cm3=2.65,
        density2_g_cm3=1.0,
    )


@pytest.fixture
def root(monkeypatch: pytest.MonkeyPatch):
    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    window = tk.Tk()
    window.withdraw()
    yield window
    try:
        window.destroy()
    except tk.TclError:
        pass


def test_two_phase_models_tab_has_requested_workflow_and_defaults(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    assert [
        tab.inspector_tabs.tab(item, "text") for item in tab.inspector_tabs.tabs()
    ] == ["Data", "Properties", "Analysis"]
    assert tab.collection.include_densities is True
    assert tab.settings.cutoff_enabled.get() is False
    assert tab.settings.background_enabled.get() is True
    assert tab.settings.smoothing_enabled.get() is False
    assert tab.settings.use_d_intensity.get() is True
    assert tab.settings.use_d_q.get() is True
    assert tab.settings.ALGORITHM_OPTIONS == (
        "Trust-region least squares",
        "Nelder–Mead",
        "Bayesian MAP",
    )
    compact_grid = [
        child.grid_info() for child in tab.settings.preprocessing_frame.grid_slaves()
    ]
    assert max(int(item["column"]) for item in compact_grid) <= 2
    assert max(int(item["row"]) for item in compact_grid) <= 5
    assert [
        tab.plot_panel.workspace.tab(item, "text")
        for item in tab.plot_panel.workspace.tabs()
    ] == ["Compare", "Measured", "Analysed", "Results", "Report"]
    assert tab.plot_panel.analysis_mode == "two_phase_models"
    assert (
        tab.settings.model_name.get()
        == "Rezaeyan Analytical Polydisperse Sphere — RA-PDSP"
    )
    assert not hasattr(tab.settings, "geometry_preset")
    tab.destroy()


def test_density_properties_are_applied_to_model_profiles(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    profile = _profile()
    profile.density1_g_cm3 = None
    profile.density2_g_cm3 = None
    tab.collection.set_profiles([profile])
    tab.collection.tree.selection_set("0")
    tab.collection._rebuild_metadata_editor()
    row = tab.collection._metadata_rows[id(profile)]
    row["vars"]["density1"].set("2.64")
    row["vars"]["density2"].set("0.997")
    tab.collection.apply_metadata()
    assert profile.density1_g_cm3 == pytest.approx(2.64)
    assert profile.density2_g_cm3 == pytest.approx(0.997)
    tab.destroy()


def test_application_adds_two_phase_models_after_three_phase(root: tk.Tk) -> None:
    root.destroy()
    app = SANSApplication()
    app.withdraw()
    assert [app.notebook.tab(item, "text") for item in app.notebook.tabs()] == [
        "Two-phase Invariant",
        "Three-phase Invariant",
        "Scattering Models",
    ]
    assert app._results_profiles_for_source("Scattering Models") == []
    app.destroy()


def test_model_analysis_project_record_round_trip(root: tk.Tk) -> None:
    root.destroy()
    app = SANSApplication()
    app.withdraw()
    profile = _profile("saved_pdsp")
    fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=False),
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=80.0,
            bins=48,
            basis_functions=10,
            smoothness=0.05,
        ),
        PDSPFitSettings(max_iterations=900, posterior_draws=60, random_seed=4),
    )
    arrays: dict[str, np.ndarray] = {}
    record = app._profile_record(profile, "roundtrip", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as loaded:
        restored = app._record_profile(json.loads(json.dumps(record)), loaded)
    assert restored.density1_g_cm3 == pytest.approx(profile.density1_g_cm3)
    assert restored.model_analysis is not None
    assert restored.model_analysis.results["porosity"] == pytest.approx(
        profile.model_analysis.results["porosity"]
    )
    np.testing.assert_allclose(
        restored.model_analysis.volume_fraction_bin,
        profile.model_analysis.volume_fraction_bin,
    )
    app.destroy()


def test_complete_model_project_round_trip_preserves_fit_and_workspace(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    monkeypatch.setattr(gui.messagebox, "showinfo", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showwarning", lambda *args, **kwargs: None)
    monkeypatch.setattr(gui.messagebox, "showerror", lambda *args, **kwargs: None)
    profile = _profile("project_pdsp")
    fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=False),
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=80.0,
            bins=48,
            basis_functions=10,
            smoothness=0.05,
        ),
        PDSPFitSettings(max_iterations=900, posterior_draws=60, random_seed=11),
    )
    expected_phi = float(profile.model_analysis.results["porosity"])
    expected_distribution = profile.model_analysis.volume_fraction_bin.copy()

    app = SANSApplication()
    app.withdraw()
    app.two_phase_models_tab.collection.set_profiles([profile], [0])
    app.two_phase_models_tab.collection.restore_selection([0])
    app.two_phase_models_tab.inspector_tabs.select(2)
    app.two_phase_models_tab.plot_panel.workspace.select(3)
    app.two_phase_models_tab.settings.algorithm.set("Bayesian MAP")
    project = tmp_path / "pdsp_complete.matsas"
    assert app._write_project(project)
    app.destroy()

    restored = SANSApplication()
    restored.withdraw()
    monkeypatch.setattr(
        gui.filedialog, "askopenfilename", lambda **kwargs: str(project)
    )
    restored.open_project()
    restored_profile = restored.two_phase_models_tab.collection.profiles[0]
    assert restored_profile.model_analysis is not None
    assert restored_profile.model_analysis.results["porosity"] == pytest.approx(
        expected_phi
    )
    np.testing.assert_allclose(
        restored_profile.model_analysis.volume_fraction_bin, expected_distribution
    )
    assert restored.two_phase_models_tab.collection.selected_indices() == [0]
    assert (
        restored.two_phase_models_tab.inspector_tabs.index(
            restored.two_phase_models_tab.inspector_tabs.select()
        )
        == 2
    )
    assert (
        restored.two_phase_models_tab.plot_panel.workspace.index(
            restored.two_phase_models_tab.plot_panel.workspace.select()
        )
        == 3
    )
    assert restored.two_phase_models_tab.settings.algorithm.get() == "Bayesian MAP"
    assert "project_pdsp" in restored.two_phase_models_tab.plot_panel.report_text.get(
        "1.0", "end-1c"
    )
    restored.destroy()


def test_shape_model_selector_dynamic_settings(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    expected = (
        "Rezaeyan Analytical Polydisperse Sphere — RA-PDSP",
        "Polydisperse Sphere — PDSP",
        "Polydisperse Spheroid",
        "Polydisperse Cylinder",
        "Polydisperse Triaxial Ellipsoid",
        "Polydisperse Rectangular Prism — Finite Shale Pore",
    )
    assert tab.settings.MODEL_OPTIONS == expected
    assert tab.settings.model_name.get() == expected[0]
    assert tab.settings.model_box.cget("text") == "Model and settings"
    assert not hasattr(tab.settings, "preset_combo")

    sphere_labels = [
        str(child.cget("text"))
        for child in tab.settings.model_settings_body.winfo_children()
        if isinstance(child, ttk.Label)
    ]
    assert not any("aspect" in label.lower() for label in sphere_labels)

    tab.settings.model_name.set("Polydisperse Triaxial Ellipsoid")
    tab.settings._model_selected()
    assert tab.settings.aspect_ratio.get() == "0.65"
    assert tab.settings.secondary_aspect_ratio.get() == "0.25"
    descendant_labels = [
        str(child.cget("text"))
        for host in tab.settings.model_settings_body.winfo_children()
        for child in ([host] + list(host.winfo_children()))
        if isinstance(child, ttk.Label)
    ]
    assert "Intermediate/major ratio b/a" in descendant_labels
    assert "Minor/major ratio c/a" in descendant_labels
    _preprocessing, model, _fit = tab.settings.get_settings()
    assert model.model_name == "Polydisperse Triaxial Ellipsoid"
    assert model.aspect_ratio == pytest.approx(0.65)
    assert model.secondary_aspect_ratio == pytest.approx(0.25)
    tab.destroy()


def test_non_spherical_model_project_round_trip(root: tk.Tk) -> None:
    root.destroy()
    app = SANSApplication()
    app.withdraw()
    profile = _profile("saved_spheroid")
    fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=False),
        PDSPModelSettings(
            model_name="Polydisperse Spheroid",
            radius_min_nm=1.0,
            radius_max_nm=80.0,
            bins=36,
            basis_functions=8,
            smoothness=0.05,
            aspect_ratio=0.35,
            orientation_order=24,
        ),
        PDSPFitSettings(max_iterations=700, posterior_draws=50, random_seed=6),
    )
    arrays: dict[str, np.ndarray] = {}
    record = app._profile_record(profile, "shape_roundtrip", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as loaded:
        restored = app._record_profile(json.loads(json.dumps(record)), loaded)
    assert restored.model_analysis is not None
    assert restored.model_analysis.model_name == "Polydisperse Spheroid"
    assert restored.model_analysis.settings["model"]["aspect_ratio"] == pytest.approx(
        0.35
    )
    np.testing.assert_allclose(
        restored.model_analysis.fitted_intensity,
        profile.model_analysis.fitted_intensity,
    )
    app.destroy()


def test_joint_aspect_covariance_project_round_trip(root: tk.Tk) -> None:
    root.destroy()
    app = SANSApplication()
    app.withdraw()
    profile = _profile("joint_spheroid")
    fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=False),
        PDSPModelSettings(
            model_name="Polydisperse Spheroid",
            radius_min_nm=1.0,
            radius_max_nm=80.0,
            bins=28,
            basis_functions=6,
            smoothness=0.03,
            resolution_iterations=1,
            aspect_ratio=0.6,
            aspect_ratio_mode="Sample-specific",
            orientation_order=10,
            azimuth_order=14,
        ),
        PDSPFitSettings(
            max_iterations=250,
            posterior_draws=100,
            use_d_q=False,
            robust_loss="linear",
            random_seed=8,
        ),
    )
    arrays: dict[str, np.ndarray] = {}
    record = app._profile_record(profile, "joint_shape_roundtrip", arrays)
    buffer = io.BytesIO()
    np.savez_compressed(buffer, **arrays)
    with np.load(io.BytesIO(buffer.getvalue()), allow_pickle=False) as loaded:
        restored = app._record_profile(json.loads(json.dumps(record)), loaded)
    assert restored.model_analysis is not None
    joint = restored.model_analysis.settings["joint_aspect_fit"]
    assert joint["mode"] == "Sample-specific"
    assert np.asarray(joint["local_covariance"], dtype=float).shape == (7, 7)
    assert restored.model_analysis.results[
        "fitted_primary_aspect_ratio"
    ] == pytest.approx(profile.model_analysis.results["fitted_primary_aspect_ratio"])
    app.destroy()


def _all_descendants(widget: tk.Misc) -> list[tk.Misc]:
    result: list[tk.Misc] = []
    for child in widget.winfo_children():
        result.append(child)
        result.extend(_all_descendants(child))
    return result


def test_unified_analysis_controls_are_scrollable_consistent_and_model_specific(
    root: tk.Tk,
) -> None:
    tab = TwoPhaseModelsTab(root)
    descendants = _all_descendants(tab.settings)
    scrollbars = [child for child in descendants if isinstance(child, ttk.Scrollbar)]
    assert {str(scroll.cget("orient")) for scroll in scrollbars} == {"vertical"}

    preprocessing_labels = [
        str(child.cget("text"))
        for child in _all_descendants(tab.settings.preprocessing_frame)
        if isinstance(child, ttk.Label)
    ]
    assert "Q min" in preprocessing_labels
    assert "Q max" in preprocessing_labels
    assert not any(
        "Å" in label for label in preprocessing_labels if label.startswith("Q ")
    )

    q_entries = [
        child
        for child in _all_descendants(tab.settings.preprocessing_frame)
        if isinstance(child, ttk.Entry)
        and str(child.cget("textvariable"))
        in {
            str(tab.settings.cutoff_qmin),
            str(tab.settings.cutoff_qmax),
            str(tab.settings.smoothing_qmin),
            str(tab.settings.smoothing_qmax),
        }
    ]
    assert q_entries
    assert len({int(entry.cget("width")) for entry in q_entries}) == 1

    combos = [child for child in descendants if isinstance(child, ttk.Combobox)]
    assert combos
    assert all(str(combo.cget("postcommand")) for combo in combos)

    non_note_labels = [
        child
        for child in _all_descendants(tab.settings.model_box)
        if isinstance(child, ttk.Label) and child.cget("style") != "Quiet.TLabel"
    ]
    assert non_note_labels
    assert all(child.cget("style") in {"", "TLabel"} for child in non_note_labels)

    tab.settings.model_name.set("Polydisperse Cylinder")
    tab.settings._model_selected()
    labels = [
        str(child.cget("text"))
        for child in _all_descendants(tab.settings.model_settings_body)
        if isinstance(child, ttk.Label)
    ]
    assert "Length/diameter ratio L/(2R)" in labels
    assert "Intermediate/major ratio b/a" not in labels
    assert "Aperture/length ratio c/a" not in labels
    model_entries = [
        child
        for child in _all_descendants(tab.settings.model_settings_body)
        if isinstance(child, ttk.Entry)
    ]
    assert model_entries
    model_widths = {int(entry.cget("width")) for entry in model_entries}
    assert min(model_widths) == 12
    assert max(model_widths) <= 18
    tab.destroy()


def test_two_phase_models_use_mother_views_and_unified_results(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    profile = _profile("mother_views")
    tab.collection.set_profiles([profile], [0])
    tab.collection.display_profiles([profile])
    root.update_idletasks()

    assert len(tab.plot_panel.original_axis.lines) >= 1
    assert len(tab.plot_panel.corrected_axis.lines) == 0

    preprocessing = PDSPPreprocessingSettings(background_enabled=False)
    tab.plot_panel.show_model_preprocessed([profile], preprocessing)
    root.update_idletasks()
    assert len(tab.plot_panel.original_axis.lines) >= 1
    assert (
        tab.plot_panel.corrected_axis.lines or tab.plot_panel.corrected_axis.containers
    )

    fit_pdsp_profile(
        profile,
        preprocessing,
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=80.0,
            bins=32,
            basis_functions=7,
            smoothness=0.05,
            resolution_iterations=1,
        ),
        PDSPFitSettings(
            max_iterations=500,
            posterior_draws=40,
            use_d_q=False,
            random_seed=14,
        ),
    )
    tab.plot_panel.clear_model_preprocessed([profile])
    tab.plot_panel.set_results_data_provider(
        lambda source: [profile] if source == "Scattering Models" else []
    )
    tab.plot_panel.show_profiles([profile])
    root.update_idletasks()

    analysed_labels = [line.get_label() for line in tab.plot_panel.corrected_axis.lines]
    assert any("fitted" in label for label in analysed_labels)
    compare_measured_labels = [
        line.get_label() for line in tab.plot_panel.compare_original_axis.lines
    ]
    compare_analysed_labels = [
        line.get_label() for line in tab.plot_panel.compare_corrected_axis.lines
    ]
    assert profile.name in compare_measured_labels
    assert any("fitted" in label for label in compare_analysed_labels)

    tab.plot_panel.result_source_var.set("Scattering Models")
    tab.plot_panel.result_metric_var.set("dΦ/dlog₁₀R")
    tab.plot_panel._result_selector_changed()
    assert tab.plot_panel.result_property_var.get() == "Equivalent-volume radius (nm)"
    assert tab.plot_panel.results_axis.lines

    report = tab.plot_panel.report_text.get("1.0", "end-1c")
    assert "RESULTS" in report
    assert "STATISTICS" in report
    assert "Q_A-1" not in report
    assert "I_measured_cm-1" not in report
    tab.destroy()


def _descendant_labels(widget: tk.Misc) -> list[str]:
    return [
        str(child.cget("text"))
        for child in _all_descendants(widget)
        if isinstance(child, ttk.Label)
    ]


def test_distribution_basis_controls_dynamic_labels_and_initialisation(
    root: tk.Tk,
) -> None:
    tab = TwoPhaseModelsTab(root)
    assert tuple(tab.settings.distribution_basis_combo.cget("values")) == (
        "Equivalent-volume radius",
        "Equivalent-volume diameter",
    )
    labels = _descendant_labels(tab.settings.model_settings_body)
    assert "R_v,min (nm)" in labels
    assert "R_v,max (nm)" in labels
    assert "Initial distribution exponent (D₀)" in labels
    assert tuple(tab.settings.initialisation_combo.cget("values")) == (
        "Automatic",
        "Fractal-based",
    )

    tab.settings.distribution_basis.set("Equivalent-volume diameter")
    tab.settings._distribution_basis_selected()
    labels = _descendant_labels(tab.settings.model_settings_body)
    assert "D_v,min (nm)" in labels
    assert "D_v,max (nm)" in labels
    assert "R_v,min (nm)" not in labels
    tab.settings.radius_min_nm.set("2")
    tab.settings.radius_max_nm.set("200")
    tab.settings.initial_distribution_mode.set("Automatic")
    _pre, model, _fit = tab.settings.get_settings()
    assert model.distribution_basis == "Equivalent-volume diameter"
    assert model.radius_min_nm == pytest.approx(2.0)
    assert model.radius_max_nm == pytest.approx(200.0)
    assert model.initial_distribution_mode == "Automatic"
    tab.destroy()


def test_fitting_algorithm_shows_only_applicable_controls(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    labels = _descendant_labels(tab.settings.fitting_settings_body)
    assert "Robust loss" in labels
    assert "Uncertainty draws" in labels
    assert "Posterior draws" not in labels

    tab.settings.algorithm.set("Nelder–Mead")
    tab.settings._algorithm_selected()
    labels = _descendant_labels(tab.settings.fitting_settings_body)
    assert "Robust loss" not in labels
    assert "Uncertainty draws" in labels

    tab.settings.algorithm.set("Bayesian MAP")
    tab.settings._algorithm_selected()
    labels = _descendant_labels(tab.settings.fitting_settings_body)
    assert "Robust loss" not in labels
    assert "Posterior draws" in labels
    assert "Uncertainty draws" not in labels
    tab.destroy()


def test_diameter_basis_round_trips_in_settings_and_drives_results_axis(
    root: tk.Tk,
) -> None:
    tab = TwoPhaseModelsTab(root)
    profile = _profile("diameter_view")
    fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=False),
        PDSPModelSettings(
            radius_min_nm=2.0,
            radius_max_nm=160.0,
            bins=32,
            basis_functions=7,
            smoothness=0.05,
            distribution_basis="Equivalent-volume diameter",
            initial_distribution_mode="Fractal-based",
            resolution_iterations=1,
        ),
        PDSPFitSettings(
            max_iterations=500,
            posterior_draws=40,
            use_d_q=False,
            random_seed=18,
        ),
    )
    tab.plot_panel.set_results_data_provider(
        lambda source: [profile] if source == "Scattering Models" else []
    )
    tab.plot_panel.result_source_var.set("Scattering Models")
    tab.plot_panel.result_metric_var.set("dΦ/dR (nm⁻¹)")
    tab.plot_panel._result_selector_changed()
    assert tab.plot_panel.result_property_var.get() == "Equivalent-volume diameter (nm)"
    assert (
        tab.plot_panel.results_graph_options["x_label"].get()
        == "Equivalent-volume diameter (nm)"
    )
    assert "dΦ/dD_v" in tab.plot_panel.results_graph_options["y_label"].get()
    line = tab.plot_panel.results_axis.lines[0]
    np.testing.assert_allclose(line.get_xdata(), 2.0 * profile.model_analysis.radius_nm)

    state = tab.settings.export_state()
    assert state["distribution_basis"] == "Equivalent-volume radius"
    state["distribution_basis"] = "Equivalent-volume diameter"
    state["initial_distribution_mode"] = "Automatic"
    tab.settings.import_state(state)
    assert tab.settings.distribution_basis.get() == "Equivalent-volume diameter"
    assert tab.settings.initial_distribution_mode.get() == "Automatic"
    tab.destroy()


def test_gui4_resizable_inspector_is_bounded_and_shared(root: tk.Tk) -> None:
    from gui.gui import ThreePhaseTab, TwoPhaseTab

    two = TwoPhaseTab(root)
    three = ThreePhaseTab(root)
    models = TwoPhaseModelsTab(root)

    assert int(two.inspector.cget("width")) == 375
    assert int(three.inspector.cget("width")) == 375
    assert int(models.inspector.cget("width")) == 375

    assert two.inspector_resize_handle.set_width(410) == 410
    assert {int(tab.inspector.cget("width")) for tab in (two, three, models)} == {410}

    assert three.inspector_resize_handle.set_width(999) == 425
    assert {int(tab.inspector.cget("width")) for tab in (two, three, models)} == {425}

    assert models.inspector_resize_handle.set_width(1) == 325
    assert {int(tab.inspector.cget("width")) for tab in (two, three, models)} == {325}

    for tab in (two, three, models):
        tab.destroy()


def test_gui4_all_left_panel_comboboxes_keep_full_popdown(root: tk.Tk) -> None:
    from gui.gui import ThreePhaseTab, TwoPhaseTab

    tabs = (TwoPhaseTab(root), ThreePhaseTab(root), TwoPhaseModelsTab(root))
    try:
        for tab in tabs:
            combos = [
                child
                for child in _all_descendants(tab.inspector)
                if isinstance(child, ttk.Combobox)
            ]
            assert combos
            assert all(str(combo.cget("postcommand")) for combo in combos)
    finally:
        for tab in tabs:
            tab.destroy()


def test_gui5_full_dropdown_expands_the_real_popdown_window(root: tk.Tk) -> None:
    root.deiconify()
    root.geometry("640x240+20+20")
    combo = gui._configure_full_dropdown(
        ttk.Combobox(
            root,
            values=(
                "Short",
                "A very long selector value that must be displayed completely",
            ),
            state="readonly",
            width=12,
        )
    )
    combo.set("Short")
    combo.pack(padx=20, pady=20)
    root.update()
    control_width = combo.winfo_width()
    root.tk.call("ttk::combobox::Post", str(combo))
    root.after(40, root.quit)
    root.mainloop()
    popdown = str(root.tk.call("ttk::combobox::PopdownWindow", str(combo)))
    popup_width = int(str(root.tk.call("wm", "geometry", popdown)).split("x", 1)[0])
    assert combo.winfo_width() == control_width
    assert popup_width > control_width
    root.tk.call("ttk::combobox::Unpost", str(combo))
    combo.destroy()


def test_gui4_preprocessing_is_automatic_and_help_is_collapsible(
    root: tk.Tk, monkeypatch: pytest.MonkeyPatch
) -> None:
    tab = TwoPhaseModelsTab(root)
    settings = tab.settings

    preprocessing_buttons = [
        child
        for child in _all_descendants(settings.preprocessing_frame)
        if isinstance(child, ttk.Button)
    ]
    assert not any(str(button.cget("text")) == "Apply" for button in preprocessing_buttons)

    assert not hasattr(settings, "preprocessing_help_label")
    settings.cutoff_enabled.set(True)
    settings.smoothing_enabled.set(True)
    settings._toggle_help("preprocessing")
    root.update_idletasks()
    popup, label = settings._help_popups["preprocessing"]
    help_text = str(label.cget("text"))
    assert "Cut-off" in help_text
    assert "Smoothing" in help_text
    assert "No separate Apply step is required" in help_text
    assert str(label.cget("background")) == "#FFFFFF"
    assert str(label.cget("foreground")) == "#111111"
    assert popup.winfo_exists()
    settings._toggle_help("preprocessing")
    assert "preprocessing" not in settings._help_popups

    profile = _profile("automatic_preprocessing")
    tab.collection.set_profiles([profile], [0])
    tab.collection.tree.selection_set("0")
    captured: dict[str, object] = {}

    def fake_fit(profiles, preprocessing, model, fit):
        captured["profiles"] = profiles
        captured["preprocessing"] = preprocessing
        captured["model"] = model
        captured["fit"] = fit
        return []

    monkeypatch.setattr(gui, "fit_pdsp_profiles", fake_fit)
    tab.analyze_selected()
    preprocessing = captured["preprocessing"]
    assert preprocessing.cutoff_enabled is True
    assert preprocessing.smoothing_enabled is True
    tab.destroy()


def test_gui4_model_and_algorithm_notes_are_icon_toggled(root: tk.Tk) -> None:
    tab = TwoPhaseModelsTab(root)
    settings = tab.settings

    permanent_model_notes = [
        child
        for child in _all_descendants(settings.model_settings_body)
        if isinstance(child, ttk.Label)
        and child.cget("style") == "Quiet.TLabel"
        and int(float(child.cget("wraplength") or 0)) == gui.INSPECTOR_TEXT_WRAP
    ]
    assert permanent_model_notes == []

    help_asset = Path(gui.resource_path("assets/inspector_help.png"))
    assert help_asset.is_file()
    assert str(settings.model_help_button.cget("image"))
    assert settings.model_help_button.bind("<Enter>") == ""

    settings._toggle_help("model")
    root.update_idletasks()
    model_popup, model_label = settings._help_popups["model"]
    model_text = str(model_label.cget("text"))
    assert settings.model_name.get() in model_text
    assert "Qualified use:" in model_text
    assert "Scientific basis:" in model_text
    assert str(model_label.cget("background")) == "#FFFFFF"
    assert str(model_label.cget("foreground")) == "#111111"
    assert model_popup.winfo_exists()
    settings._toggle_help("model")
    assert "model" not in settings._help_popups

    settings._toggle_help("algorithm")
    root.update_idletasks()
    algorithm_popup, algorithm_label = settings._help_popups["algorithm"]
    algorithm_text = str(algorithm_label.cget("text"))
    assert settings.algorithm.get() in algorithm_text
    assert "Current weighting:" in algorithm_text
    assert algorithm_popup.winfo_exists()
    settings._toggle_help("algorithm")
    assert "algorithm" not in settings._help_popups
    tab.destroy()
