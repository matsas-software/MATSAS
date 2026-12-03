from __future__ import annotations

import numpy as np
import pytest

from gui.pdsp_classic import classic_matsas_outputs, write_classic_matsas_report
from tests.test_pdsp import _fit, _synthetic_pdsp_profile


def test_classic_outputs_follow_equations_16_to_18() -> None:
    profile = _synthetic_pdsp_profile()
    analysis = _fit(profile)
    profile.model_analysis = analysis
    out = classic_matsas_outputs(profile, analysis)
    s, a = out["scalars"], out["arrays"]
    phi_k = np.asarray(analysis.volume_fraction_bin)
    rho = profile.density1_g_cm3
    # Eq. (17): porosity is the sum of bin volume fractions and equals the R2026 porosity.
    assert s["porosity_eq17"] == pytest.approx(float(np.sum(phi_k)), rel=1e-12)
    assert s["porosity_eq17"] == pytest.approx(analysis.results["porosity"], rel=1e-9)
    # Eq. (18): V_p = (1/rho_g) sum phi_k / (1 - phi_k).
    assert s["pore_volume_eq18_cm3_g"] == pytest.approx(float(np.sum(phi_k / (1 - phi_k))) / rho, rel=1e-12)
    # Eq. (16) SSA per gram of grain is close to the R2026 SSA (which divides by rho_g (1 - phi)).
    r2026 = analysis.results["specific_surface_area_m2_g_phase1"]
    assert s["SSA_eq16_m2_g"] == pytest.approx(r2026 * (1 - s["porosity_eq17"]), rel=1e-6)
    # micro + meso + macro partition the totals
    for total, part in (("porosity_eq17", "porosity_{}"), ("pore_volume_eq18_cm3_g", "pore_volume_{}_cm3_g"),
                        ("SSA_eq16_m2_g", "SSA_{}_m2_g")):
        assert sum(s[part.format(c)] for c in ("micro", "meso", "macro")) == pytest.approx(s[total], rel=1e-9)
    # cumulative distributions end at the totals; f(r) is a normalised probability density
    assert a["pore_volume_cumulative_cm3_g"][-1] == pytest.approx(s["pore_volume_eq18_cm3_g"], rel=1e-12)
    assert a["pore_area_cumulative_m2_g"][-1] == pytest.approx(s["SSA_eq16_m2_g"], rel=1e-12)
    widths = np.diff(np.asarray(analysis.radius_edges_nm))
    assert float(np.sum(a["f_r_per_nm"] * widths)) == pytest.approx(1.0, rel=1e-9)
    # dV/dD and dA/dD integrate (over D = 2r) back to the totals
    assert float(np.sum(a["dV_dD_cm3_g_nm"] * 2 * widths)) == pytest.approx(s["pore_volume_eq18_cm3_g"], rel=1e-9)
    assert float(np.sum(a["dA_dD_m2_g_nm"] * 2 * widths)) == pytest.approx(s["SSA_eq16_m2_g"], rel=1e-9)
    # the error sensitivity is finite for every bin
    assert np.all(np.isfinite(a["error_sensitivity_dSSQ_dlogIQ0"]))
    assert s["incoherent_background_cm1"] == pytest.approx(analysis.background_cm1)


def test_classic_report_files(tmp_path) -> None:
    profile = _synthetic_pdsp_profile()
    profile.model_analysis = _fit(profile)
    files = write_classic_matsas_report(profile, tmp_path)
    assert len(files) == 2 and all(f.exists() for f in files)
    assert "specific_surface_area_m2_g_grain" in files[0].read_text(encoding="utf-8")


def test_classic_outputs_are_attached_to_fit_results_and_reports(tmp_path) -> None:
    from gui.pdsp import pdsp_summary_items, write_pdsp_batch_summary

    profile = _synthetic_pdsp_profile()
    analysis = _fit(profile)
    assert analysis.results["specific_surface_area_m2_g_grain"] > 0
    assert analysis.results["pore_volume_cm3_g_grain"] > 0
    keys = dict(pdsp_summary_items(profile))
    assert "fractal_dimension_Df" in keys and "porosity_meso" in keys
    summary = write_pdsp_batch_summary([profile], tmp_path)
    assert "specific_surface_area_m2_g_grain" in summary.read_text(encoding="utf-8").splitlines()[0]


def test_classic_metrics_are_plotted_in_the_results_tab(monkeypatch) -> None:
    import tkinter as tk

    from gui import gui
    from gui.gui import RESULT_METRIC_SPECS, TwoPhaseModelsTab
    from tests.test_pdsp_gui import _profile

    for name in ("showinfo", "showwarning", "showerror"):
        monkeypatch.setattr(gui.messagebox, name, lambda *args, **kwargs: None)
    from gui.gui import _CLASSIC_CURVES, _CLASSIC_SCALARS

    assert len(_CLASSIC_SCALARS) == 18 and len(_CLASSIC_CURVES) == 10
    assert all(label in RESULT_METRIC_SPECS for label, *_ in (*_CLASSIC_SCALARS, *_CLASSIC_CURVES))
    assert not any("MATSAS 2021" in k for k in RESULT_METRIC_SPECS)
    root = tk.Tk()
    root.withdraw()
    try:
        tab = TwoPhaseModelsTab(root)
        profile = _profile("classic_gui")
        from gui.pdsp import PDSPFitSettings, PDSPModelSettings, PDSPPreprocessingSettings, fit_pdsp_profile

        fit_pdsp_profile(
            profile, PDSPPreprocessingSettings(background_enabled=False),
            PDSPModelSettings(radius_min_nm=1.0, radius_max_nm=80.0, bins=32, basis_functions=7, smoothness=0.05,
                              resolution_iterations=1),
            PDSPFitSettings(max_iterations=500, posterior_draws=40, use_d_q=False, random_seed=14),
        )
        tab.plot_panel.set_results_data_provider(lambda source: [profile] if source == "Scattering Models" else [])
        tab.plot_panel.result_source_var.set("Scattering Models")
        tab.plot_panel.result_metric_var.set("dV/dlog D (cm³ g⁻¹)")
        tab.plot_panel._result_selector_changed()
        assert tab.plot_panel.result_property_var.get() == "Equivalent-volume diameter (nm)"
        assert tab.plot_panel.results_axis.lines
        tab.plot_panel.result_metric_var.set("Specific surface area per gram grain (m² g⁻¹)")
        tab.plot_panel._result_selector_changed()
        rows = tab.plot_panel._collect_results_graph_rows()
        assert rows and rows[0]["y"] > 0
        tab.plot_panel.show_profiles([profile])
        root.update_idletasks()
        report = tab.plot_panel.report_text.get("1.0", "end-1c")
        assert "specific_surface_area_m2_g_grain" in report
        tab.destroy()
    finally:
        root.destroy()
