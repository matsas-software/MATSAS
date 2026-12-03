from __future__ import annotations

import math

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import fit_random_profiles, write_random_profile_reports
from gui.random_media import (
    ABSOLUTE_MODE,
    DAB_MODEL_ID,
    GAUSSIAN_MODEL_ID,
    RELATIVE_MODE,
    RandomMediumParameters,
    absolute_zero_intensity,
    q_support_warnings,
    random_medium_correlation,
    random_medium_intensity,
)


def _profile(
    model_id: str, length: float, amplitude: float, background: float, seed: int = 2
) -> SANSProfile:
    rng = np.random.default_rng(seed)
    q = np.geomspace(7e-4, 0.22, 140)
    p = RandomMediumParameters(length, amplitude, background)
    truth = random_medium_intensity(model_id, q, p, RELATIVE_MODE)
    di = np.maximum(0.012 * truth, 8e-4)
    dq = 0.012 * q
    noisy = truth + rng.normal(0, di)
    return SANSProfile("synthetic_random", q, noisy, di, dq)


def test_dab_matches_independent_analytical_transform():
    q = np.array([0.0, 0.001, 0.01, 0.1])
    p = RandomMediumParameters(12.0, 3.4, 0.07)
    length_a = 120.0
    expected = 3.4 / (1 + (q * length_a) ** 2) ** 2 + 0.07
    np.testing.assert_allclose(
        random_medium_intensity(DAB_MODEL_ID, q, p), expected, rtol=2e-14, atol=1e-14
    )
    r = np.array([0.0, 12.0, 24.0])
    np.testing.assert_allclose(
        random_medium_correlation(DAB_MODEL_ID, r, 12.0), np.exp(-r / 12.0)
    )


def test_gaussian_matches_independent_analytical_transform():
    q = np.array([0.0, 0.001, 0.01, 0.1])
    p = RandomMediumParameters(9.0, 2.1, 0.03)
    x = q * 90.0
    np.testing.assert_allclose(
        random_medium_intensity(GAUSSIAN_MODEL_ID, q, p),
        2.1 * np.exp(-x * x / 4) + 0.03,
        rtol=2e-14,
        atol=1e-14,
    )
    r = np.array([0.0, 9.0, 18.0])
    np.testing.assert_allclose(
        random_medium_correlation(GAUSSIAN_MODEL_ID, r, 9.0), np.exp(-((r / 9.0) ** 2))
    )


def test_absolute_normalization_q_zero_and_limits():
    p = RandomMediumParameters(10.0, 1.0, 0.0, 0.2, 3.0)
    expected = 0.2 * 0.8 * (3e-6) ** 2 * (8 * math.pi * (100.0**3)) * 1e8
    assert absolute_zero_intensity(DAB_MODEL_ID, p) == pytest.approx(
        expected, rel=1e-14
    )
    q = np.array([0.0, 1e-4, 1.0])
    values = random_medium_intensity(DAB_MODEL_ID, q, p, ABSOLUTE_MODE)
    assert values[0] == pytest.approx(expected)
    assert values[-1] >= 0
    assert values[-1] < values[1]
    zero = RandomMediumParameters(10, 1, 0, 0.0, 3.0)
    np.testing.assert_allclose(
        random_medium_intensity(DAB_MODEL_ID, q, zero, ABSOLUTE_MODE), 0.0
    )


@pytest.mark.parametrize("model_id", [DAB_MODEL_ID, GAUSSIAN_MODEL_ID])
def test_synthetic_recovery_with_noise_di_and_dq(model_id: str):
    profile = _profile(model_id, 14.0, 2.7, 0.015, seed=7)
    analysis = fit_random_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        model_id,
        "random",
        RELATIVE_MODE,
        {"correlation_length_nm": 10.0, "amplitude_cm1": 2.0, "background_cm1": 0.0},
        PDSPFitSettings(max_iterations=900, use_d_q=True, robust_loss="linear"),
    )[0]
    assert analysis.results["correlation_length_nm"] == pytest.approx(14.0, rel=0.08)
    assert analysis.results["amplitude_cm1"] == pytest.approx(2.7, rel=0.08)
    assert analysis.statistics["d_q_used"] is True
    assert np.all(np.isfinite(analysis.effective_uncertainty))
    assert np.all(analysis.fitted_intensity >= analysis.fitted_intensity_lower)


def test_absolute_property_inputs_are_not_fitted_and_uncertainty_propagates():
    q = np.geomspace(8e-4, 0.15, 120)
    truth = RandomMediumParameters(11.0, 1.0, 0.02, 0.32, 2.8)
    y = random_medium_intensity(DAB_MODEL_ID, q, truth, ABSOLUTE_MODE)
    di = np.maximum(y * 0.01, 5e-4)
    p = SANSProfile("abs", q, y, di, q * 0.01)
    a = fit_random_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        DAB_MODEL_ID,
        "DAB",
        ABSOLUTE_MODE,
        {
            "correlation_length_nm": 9.0,
            "background_cm1": 0.0,
            "volume_fraction": 0.32,
            "contrast_1e6_a2": 2.8,
            "volume_fraction_uncertainty": 0.02,
            "contrast_1e6_a2_uncertainty": 0.1,
        },
        PDSPFitSettings(max_iterations=600, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results["volume_fraction"] == pytest.approx(0.32)
    assert a.results["contrast_1e6_a2"] == pytest.approx(2.8)
    assert a.statistics["parameter_names"] == [
        "correlation_length_nm",
        "background_cm1",
    ]
    assert np.any((a.fitted_intensity_upper - a.fitted_intensity_lower) > 0)


def test_invalid_domains_and_q_support_warnings_fail_closed():
    with pytest.raises(ValueError):
        random_medium_intensity(
            DAB_MODEL_ID, np.array([-0.1]), RandomMediumParameters(2.0)
        )
    with pytest.raises(ValueError):
        random_medium_intensity(
            DAB_MODEL_ID, np.array([0.1]), RandomMediumParameters(-2.0)
        )
    with pytest.raises(ValueError):
        random_medium_intensity(
            DAB_MODEL_ID,
            np.array([0.1]),
            RandomMediumParameters(2.0, volume_fraction=1.1),
            ABSOLUTE_MODE,
        )
    assert q_support_warnings(np.geomspace(0.02, 0.03, 10), 20.0)


def test_report_export_is_tidy_and_reproducible(tmp_path):
    profile = _profile(DAB_MODEL_ID, 12.0, 2.2, 0.01, seed=21)
    fit_random_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        DAB_MODEL_ID,
        "DAB",
        RELATIVE_MODE,
        {"correlation_length_nm": 10.0, "amplitude_cm1": 2.0, "background_cm1": 0.0},
        PDSPFitSettings(max_iterations=700, use_d_q=True, robust_loss="linear"),
    )
    created = write_random_profile_reports(profile, tmp_path)
    assert len(created) == 4
    assert all(x.exists() and x.stat().st_size > 0 for x in created)
    assert "r_nm,gamma_normalized" in created[2].read_text()
    assert "correlation_r_nm" in created[3].read_text()
