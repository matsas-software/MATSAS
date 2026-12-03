from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.pdsp import (
    PDSPFitSettings,
    PDSPModelSettings,
    PDSPPreprocessingSettings,
    fit_pdsp_profile,
    sphere_form_factor,
    write_pdsp_batch_summary,
    write_pdsp_profile_reports,
)


def _synthetic_pdsp_profile() -> SANSProfile:
    q = np.logspace(-3.0, -0.35, 150)
    radius_nm = np.geomspace(1.2, 95.0, 60)
    radius_a = radius_nm * 10.0
    log_r = np.log(radius_nm)
    shape = np.exp(-0.5 * ((log_r - np.log(16.0)) / 0.48) ** 2)
    phi_bin = 0.12 * shape / np.sum(shape)
    contrast = 4.17e-6
    volume_a3 = 4.0 * np.pi * radius_a**3 / 3.0
    kernel = contrast**2 * 1.0e8 * sphere_form_factor(q, radius_a) * volume_a3[None, :]
    intensity = kernel @ phi_bin + 0.006
    d_i = np.maximum(0.015 * intensity, 1.0e-5)
    d_q = 0.025 * q
    return SANSProfile(
        name="synthetic_pdsp",
        q=q,
        intensity=intensity,
        d_intensity=d_i,
        d_q=d_q,
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
        density1_g_cm3=2.65,
        density2_g_cm3=1.0,
    )


def _fit(profile: SANSProfile):
    return fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(
            background_enabled=True, background_method="manual", manual_background=0.006
        ),
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=110.0,
            bins=60,
            basis_functions=12,
            smoothness=0.04,
        ),
        PDSPFitSettings(max_iterations=1200, posterior_draws=80, random_seed=7),
    )


def test_sphere_form_factor_has_correct_zero_angle_limit() -> None:
    q = np.array([0.0, 1.0e-12, 1.0e-3])
    form = sphere_form_factor(q, np.array([10.0, 100.0]))
    np.testing.assert_allclose(form[:2], 1.0, rtol=1e-10, atol=1e-12)
    assert np.all(np.isfinite(form))
    assert np.all(form >= 0)


def test_pdsp_fit_recovers_absolute_phase_fraction_and_distributions() -> None:
    profile = _synthetic_pdsp_profile()
    analysis = _fit(profile)
    assert analysis is profile.model_analysis
    assert math.isclose(float(analysis.results["porosity"]), 0.12, rel_tol=0.12)
    assert float(analysis.statistics["r_squared"]) > 0.995
    assert analysis.radius_nm.size == 60
    assert analysis.volume_fraction_bin.shape == analysis.radius_nm.shape
    assert analysis.logarithmic_volume_distribution.shape == analysis.radius_nm.shape
    assert analysis.logarithmic_area_distribution.shape == analysis.radius_nm.shape
    assert np.all(analysis.volume_fraction_bin >= 0)
    assert np.isfinite(analysis.results["specific_surface_area_m2_g_phase1"])
    assert np.isfinite(analysis.results["pore_volume_cm3_g_phase1"])
    assert np.isfinite(analysis.results["IQ0_cm-1"])
    assert "porosity_uncertainty" in analysis.results


def test_pdsp_effective_variance_uses_dq() -> None:
    with_dq = _synthetic_pdsp_profile()
    without_dq = _synthetic_pdsp_profile()
    analysis_with = _fit(with_dq)
    analysis_without = fit_pdsp_profile(
        without_dq,
        PDSPPreprocessingSettings(
            background_enabled=True, background_method="manual", manual_background=0.006
        ),
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=110.0,
            bins=60,
            basis_functions=12,
            smoothness=0.04,
        ),
        PDSPFitSettings(
            max_iterations=1200, posterior_draws=60, random_seed=8, use_d_q=False
        ),
    )
    assert np.any(
        analysis_with.effective_uncertainty > analysis_with.processed_uncertainty
    )
    np.testing.assert_allclose(
        analysis_without.effective_uncertainty,
        analysis_without.processed_uncertainty,
        rtol=1e-10,
        atol=1e-12,
    )


def test_pdsp_reports_contain_curve_distribution_and_batch_outputs(
    tmp_path: Path,
) -> None:
    profile = _synthetic_pdsp_profile()
    _fit(profile)
    report, curve, distribution = write_pdsp_profile_reports(profile, tmp_path)
    batch = write_pdsp_batch_summary([profile], tmp_path)
    for path in (report, curve, distribution, batch):
        assert path.exists()
        assert path.stat().st_size > 0
    assert "specific_surface_area_m2_g_phase1" in report.read_text(encoding="utf-8")
    assert "dPhi_dlog10r" in distribution.read_text(encoding="utf-8")


def test_all_declared_pdsp_algorithms_execute() -> None:
    for algorithm in ("Nelder–Mead", "Bayesian MAP"):
        profile = _synthetic_pdsp_profile()
        analysis = fit_pdsp_profile(
            profile,
            PDSPPreprocessingSettings(
                background_enabled=True,
                background_method="manual",
                manual_background=0.006,
            ),
            PDSPModelSettings(
                radius_min_nm=1.0,
                radius_max_nm=110.0,
                bins=48,
                basis_functions=8,
                smoothness=0.05,
                resolution_iterations=2,
            ),
            PDSPFitSettings(
                algorithm=algorithm,
                max_iterations=2500,
                posterior_draws=50,
                random_seed=3,
            ),
        )
        assert analysis.algorithm == algorithm
        assert float(analysis.statistics["r_squared"]) > 0.99
        assert 0.0 < float(analysis.results["porosity"]) < 1.0


def test_radius_and_diameter_distribution_bases_are_physically_equivalent(
    tmp_path: Path,
) -> None:
    radius_profile = _synthetic_pdsp_profile()
    diameter_profile = _synthetic_pdsp_profile()
    preprocessing = PDSPPreprocessingSettings(
        background_enabled=True,
        background_method="manual",
        manual_background=0.006,
    )
    fit = PDSPFitSettings(
        max_iterations=900,
        posterior_draws=60,
        random_seed=11,
        use_d_q=False,
    )
    radius_analysis = fit_pdsp_profile(
        radius_profile,
        preprocessing,
        PDSPModelSettings(
            radius_min_nm=1.0,
            radius_max_nm=110.0,
            bins=48,
            basis_functions=10,
            smoothness=0.04,
            initial_distribution_mode="Fractal-based",
            distribution_basis="Equivalent-volume radius",
        ),
        fit,
    )
    diameter_analysis = fit_pdsp_profile(
        diameter_profile,
        preprocessing,
        PDSPModelSettings(
            radius_min_nm=2.0,
            radius_max_nm=220.0,
            bins=48,
            basis_functions=10,
            smoothness=0.04,
            initial_distribution_mode="Fractal-based",
            distribution_basis="Equivalent-volume diameter",
        ),
        fit,
    )
    np.testing.assert_allclose(diameter_analysis.radius_nm, radius_analysis.radius_nm)
    np.testing.assert_allclose(
        diameter_analysis.fitted_intensity,
        radius_analysis.fitted_intensity,
        rtol=1e-10,
        atol=1e-12,
    )
    assert diameter_analysis.results["porosity"] == pytest.approx(
        radius_analysis.results["porosity"], rel=1e-10
    )
    assert diameter_analysis.results["mean_selected_size_volume_nm"] == pytest.approx(
        2.0 * radius_analysis.results["mean_selected_size_volume_nm"]
    )
    from gui.pdsp import (
        distribution_differential_volume_per_nm,
        distribution_size_centres_nm,
    )

    np.testing.assert_allclose(
        distribution_size_centres_nm(diameter_analysis),
        2.0 * distribution_size_centres_nm(radius_analysis),
    )
    np.testing.assert_allclose(
        distribution_differential_volume_per_nm(diameter_analysis),
        0.5 * distribution_differential_volume_per_nm(radius_analysis),
    )
    _report, _curve, distribution = write_pdsp_profile_reports(
        diameter_profile, tmp_path
    )
    header = distribution.read_text(encoding="utf-8").splitlines()[0]
    assert "representative_equivalent_volume_diameter_nm" in header
    assert "dPhi_dDv_nm-1" in header


def test_automatic_size_range_converts_q_from_inverse_angstrom_to_inverse_nm() -> None:
    from gui.pdsp import _resolve_size_range

    q = np.array([0.001, 0.1])
    radius = _resolve_size_range(q, PDSPModelSettings())
    assert radius["q_min_nm-1"] == pytest.approx(0.01)
    assert radius["q_max_nm-1"] == pytest.approx(1.0)
    assert radius["resolved_selected_minimum_nm"] == pytest.approx(0.5)
    assert radius["resolved_selected_maximum_nm"] == pytest.approx(449.3409457909064)
    diameter = _resolve_size_range(
        q,
        PDSPModelSettings(distribution_basis="Equivalent-volume diameter"),
    )
    assert diameter["resolved_selected_minimum_nm"] == pytest.approx(1.0)
    assert diameter["resolved_selected_maximum_nm"] == pytest.approx(898.6818915818128)
    assert diameter["resolved_radius_minimum_nm"] == pytest.approx(
        radius["resolved_radius_minimum_nm"]
    )


def test_automatic_initialisation_and_size_range_are_recorded() -> None:
    profile = _synthetic_pdsp_profile()
    analysis = fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(
            background_enabled=True,
            background_method="manual",
            manual_background=0.006,
        ),
        PDSPModelSettings(
            radius_min_nm=None,
            radius_max_nm=None,
            bins=42,
            basis_functions=8,
            smoothness=0.05,
            initial_distribution_mode="Automatic",
            initial_fractal_dimension=2.8,
        ),
        PDSPFitSettings(
            max_iterations=700,
            posterior_draws=50,
            random_seed=12,
            use_d_q=False,
        ),
    )
    assert analysis.results["size_range_mode"] == "Automatic"
    assert analysis.results["resolved_size_minimum_nm"] > 0
    assert (
        analysis.results["resolved_size_maximum_nm"]
        > analysis.results["resolved_size_minimum_nm"]
    )
    assert analysis.results["initial_distribution_mode"] == "Automatic"
    assert "selected_initial_distribution_exponent_D0" in analysis.results
    assert analysis.statistics["initialisation"]["qualified_multistart_count"] >= 2
    assert "size_range_sensitivity" in analysis.statistics
