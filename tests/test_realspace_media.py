from __future__ import annotations

import math

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.pdsp import PDSPPreprocessingSettings
from gui.random_media import (
    DAB_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    random_medium_intensity,
)
from gui.realspace_fit import fit_realspace_profiles, write_realspace_reports
from gui.realspace_media import (
    CORRELATION_ID,
    FINITE_IFT_ID,
    IFTSettings,
    finite_object_ift,
    forward_pr,
    isotropic_correlation,
    scan_dmax,
    sphere_pair_distribution,
)
from gui.shape_models import sphere_form_factor


def test_analytical_sphere_pair_distribution_matches_sealed_form_factor():
    radius = 10.0
    r = np.linspace(0.0, 2.0 * radius, 2400)
    p = sphere_pair_distribution(radius, r)
    q = np.geomspace(1e-4, 0.45, 260)
    transformed = forward_pr(q, r, p)
    expected = sphere_form_factor(q, np.array([radius * 10.0]))[:, 0]
    np.testing.assert_allclose(transformed, expected, rtol=8e-8, atol=2e-11)
    assert 4.0 * math.pi * np.trapezoid(p, r) == pytest.approx(1.0, rel=2e-10)


def test_regularized_inverse_recovers_sphere_rg_i0_and_boundaries():
    radius = 10.0
    q = np.geomspace(0.001, 0.32, 180)
    intensity = sphere_form_factor(q, np.array([radius * 10.0]))[:, 0]
    sigma = np.full_like(q, 0.003)
    result = finite_object_ift(
        q, intensity, sigma, q * 0.001, IFTSettings(20.0, 96, 1e-4, True)
    )
    assert result["i0"] == pytest.approx(1.0, rel=0.01)
    assert result["rg_nm"] == pytest.approx(math.sqrt(3.0 / 5.0) * radius, rel=0.02)
    assert result["p_r"][0] == 0 and result["p_r"][-1] == 0
    assert np.min(result["p_r"]) >= -1e-14
    assert np.sqrt(np.mean((result["reconstructed_intensity"] - intensity) ** 2)) < 2e-3
    assert result["d_q_used"]


def test_auto_regularization_and_dmax_scan_are_deterministic():
    q = np.geomspace(0.0015, 0.28, 130)
    intensity = sphere_form_factor(q, np.array([80.0]))[:, 0]
    sigma = np.full_like(q, 0.004)
    first = finite_object_ift(
        q, intensity, sigma, np.zeros_like(q), IFTSettings(16.0, 64, None, True)
    )
    second = finite_object_ift(
        q, intensity, sigma, np.zeros_like(q), IFTSettings(16.0, 64, None, True)
    )
    assert first["regularization"] == second["regularization"]
    np.testing.assert_allclose(first["p_r"], second["p_r"], rtol=0, atol=0)
    scan = scan_dmax(
        q, intensity, sigma, np.zeros_like(q), np.array([14.0, 16.0, 19.0]), 64, True
    )
    assert len(scan["dmax_scan"]) == 3
    assert 14.0 <= scan["dmax_nm"] <= 19.0


def test_isotropic_dab_transform_recovers_exponential_correlation_and_surface_relation():
    xi = 8.0
    q = np.geomspace(1e-5, 2.0, 1100)
    intensity = random_medium_intensity(
        DAB_MODEL_ID, q, RandomMediumParameters(xi, 1.0, 0.0), RELATIVE_MODE
    )
    sigma = np.full_like(q, 1e-4)
    phi = 0.30
    result = isotropic_correlation(
        q, intensity, sigma, np.zeros_like(q), 40.0, 200, phi
    )
    expected = np.exp(-np.asarray(result["r_nm"]) / xi)
    assert np.max(np.abs(np.asarray(result["gamma_r"]) - expected)) < 0.025
    assert result["characteristic_length_nm"] == pytest.approx(xi, rel=0.08)
    expected_surface = 4.0 * phi * (1.0 - phi) / xi
    assert result["specific_surface_nm_inv"] == pytest.approx(
        expected_surface, rel=0.20
    )


def test_transform_uncertainty_and_invalid_domains_fail_closed():
    q = np.geomspace(0.002, 0.3, 90)
    intensity = sphere_form_factor(q, np.array([60.0]))[:, 0]
    sigma = np.full_like(q, 0.005)
    result = finite_object_ift(
        q, intensity, sigma, q * 0.002, IFTSettings(12.0, 64, 3e-4, False)
    )
    assert np.all(np.isfinite(result["p_sigma"]))
    assert np.all(np.asarray(result["p_sigma"]) >= 0)
    with pytest.raises(ValueError):
        finite_object_ift(
            q, intensity, sigma, q * 0.002, IFTSettings(-1.0, 64, 1e-4, True)
        )
    with pytest.raises(ValueError):
        isotropic_correlation(
            q[::-1], intensity, sigma, np.zeros_like(q), 30.0, 100, 0.3
        )
    with pytest.raises(ValueError):
        isotropic_correlation(q, intensity, sigma, np.zeros_like(q), 30.0, 100, 1.2)


def test_fit_wrapper_exports_and_undercoverage_warning(tmp_path):
    q = np.geomspace(0.02, 0.35, 100)
    intensity = sphere_form_factor(q, np.array([100.0]))[:, 0]
    profile = SANSProfile("finite", q, intensity, np.full_like(q, 0.004), q * 0.001)
    analysis = fit_realspace_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        FINITE_IFT_ID,
        "Regularized Finite-Object p(r)",
        {
            "dmax_nm": 20.0,
            "r_bins": 64,
            "regularization": 1e-4,
            "positivity": True,
            "scan_dmax": False,
            "dmax_min_nm": 15.0,
            "dmax_max_nm": 25.0,
            "dmax_count": 5,
        },
    )[0]
    assert any("low-Q" in item for item in analysis.warnings)
    files = write_realspace_reports(profile, tmp_path)
    assert len(files) == 4
    assert "Chord-length" in files[0].read_text()

    q2 = np.geomspace(0.001, 0.5, 160)
    y2 = random_medium_intensity(
        DAB_MODEL_ID, q2, RandomMediumParameters(6.0, 1.0, 0.0), RELATIVE_MODE
    )
    profile2 = SANSProfile("correlation", q2, y2, np.full_like(q2, 0.002), q2 * 0.001)
    out2 = fit_realspace_profiles(
        [profile2],
        PDSPPreprocessingSettings(background_enabled=False),
        CORRELATION_ID,
        "Isotropic Two-Point Correlation",
        {"r_max_nm": 30.0, "r_bins": 120, "volume_fraction": ""},
    )[0]
    assert out2.results["specific_surface_nm_inv"] is None
    assert any("Specific surface is omitted" in item for item in out2.warnings)
