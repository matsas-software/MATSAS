from __future__ import annotations

import math

import numpy as np

from gui.analysis import (
    TWO_PI_SQUARED,
    invert_three_phase,
    invert_two_phase,
    three_phase_forward_invariant,
)
from gui.io import parse_numeric_text


def test_two_phase_inversion_recovers_low_fraction() -> None:
    phi2 = 0.23
    phi1 = 1.0 - phi2
    rho1 = 4.17e-6
    rho2 = 0.0
    invariant = TWO_PI_SQUARED * phi1 * phi2 * (rho1 - rho2) ** 2
    result = invert_two_phase(invariant, 4.17, 0.0, True)
    assert math.isclose(result["phase2_volume_fraction"], phi2, rel_tol=1e-10)
    assert math.isclose(result["phase1_volume_fraction"], phi1, rel_tol=1e-10)


def test_two_phase_high_root() -> None:
    invariant = TWO_PI_SQUARED * 0.2 * 0.8 * (4.17e-6) ** 2
    result = invert_two_phase(invariant, 4.17, 0.0, False)
    assert math.isclose(result["phase2_volume_fraction"], 0.8, rel_tol=1e-10)


def test_three_phase_inversion_recovers_phase3() -> None:
    phi1, phi2, phi3 = 0.76, 0.16, 0.08
    invariant = three_phase_forward_invariant(phi1, phi2, phi3, 4.17, 6.20, 0.30)
    result = invert_three_phase(invariant, phi1, phi2 + phi3, 4.17, 6.20, 0.30)
    assert math.isclose(
        result["phase3_volume_fraction"], phi3, rel_tol=1e-9, abs_tol=1e-12
    )
    assert math.isclose(
        result["phase2_volume_fraction"], phi2, rel_tol=1e-9, abs_tol=1e-12
    )
    assert math.isclose(result["phase3_saturation"], phi3 / (phi2 + phi3), rel_tol=1e-9)


def test_parser_skips_header_unit_numbers() -> None:
    text = "Q (1/A), I (1/cm), dI (1/cm), dQ (1/A)\n0.01, 100, 2, 0.001\n0.02, 50, 1, 0.001\n0.03, 30, 1, 0.001\n"
    q, intensity, d_i, d_q = parse_numeric_text(text)
    np.testing.assert_allclose(q, [0.01, 0.02, 0.03])
    np.testing.assert_allclose(intensity, [100, 50, 30])
    np.testing.assert_allclose(d_i, [2, 1, 1])
    np.testing.assert_allclose(d_q, [0.001, 0.001, 0.001])


def test_cutoff_excludes_points_before_all_analysis() -> None:
    from gui.analysis import analyze_profile
    from gui.models import AnalysisSettings, SANSProfile

    q = np.logspace(-3, -1, 80)
    intensity = 2.0e-6 * q**-4
    profile = SANSProfile(
        name="cutoff",
        q=q,
        intensity=intensity,
        d_intensity=np.full_like(q, 0.01),
        d_q=np.full_like(q, np.nan),
    )
    settings = AnalysisSettings(
        background_method="none",
        cutoff_qmin=0.005,
        cutoff_qmax=0.05,
        porod_qmin=0.02,
        porod_qmax=0.05,
    )
    result = analyze_profile(profile, settings)
    kept = (q >= 0.005) & (q <= 0.05)
    assert result.results["cutoff_points_kept"] == int(np.count_nonzero(kept))
    assert np.all(np.isnan(result.corrected_intensity[~kept]))
    assert np.all(np.isfinite(result.corrected_intensity[kept]))


def _synthetic_complete_profile():
    from gui.models import SANSProfile

    q = np.logspace(-3, -1, 220)
    i0 = 120.0
    rg = 55.0
    transition = 0.018
    guinier = i0 * np.exp(-((q * rg) ** 2) / 3.0)
    amplitude = float(i0 * np.exp(-((transition * rg) ** 2) / 3.0) * transition**4)
    intensity = np.where(q <= transition, guinier, amplitude * q**-4)
    d_i = 0.02 * intensity
    return SANSProfile(
        name="complete",
        q=q,
        intensity=intensity,
        d_intensity=d_i,
        d_q=np.full_like(q, np.nan),
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
    )


def test_fit_ranges_outside_cutoff_are_rejected() -> None:
    import pytest

    from gui.analysis import analyze_profile
    from gui.models import AnalysisSettings

    profile = _synthetic_complete_profile()
    settings = AnalysisSettings(
        background_method="none",
        cutoff_qmin=0.002,
        cutoff_qmax=0.08,
        guinier_qmin=0.001,
        guinier_qmax=0.008,
    )
    with pytest.raises(ValueError, match="Guinier fit Q min"):
        analyze_profile(profile, settings)


def test_validation_diagnostics_statistics_and_uncertainty_are_reported() -> None:
    from gui.analysis import analyze_two_phase
    from gui.models import AnalysisSettings

    profile = _synthetic_complete_profile()
    settings = AnalysisSettings(
        background_method="none",
        guinier_qmin=0.001,
        guinier_qmax=0.008,
        fractal_qmin=0.010,
        fractal_qmax=0.025,
        porod_qmin=0.025,
        porod_qmax=0.1,
        porod_mode="fixed_4",
    )
    result = analyze_two_phase(profile, settings)
    assert result.results["fit_range_validation"] == "passed"
    assert result.guinier_fit.statistics["qmax_Rg_validation"] == "pass"
    assert np.isfinite(result.guinier_fit.statistics["linear_r_squared"])
    assert np.isfinite(result.porod_fit.statistics["r_squared"])
    assert "low_q_boundary_fractional_mismatch" in result.results
    assert "high_q_boundary_fractional_mismatch" in result.results
    assert result.results["invariant_status"] == "complete"
    assert np.isfinite(result.q_guinier_uncertainty)
    assert np.isfinite(result.q_measured_uncertainty)
    assert np.isfinite(result.q_porod_uncertainty)
    assert np.isfinite(result.q_total_uncertainty)
    assert np.isfinite(result.results["phase2_volume_fraction_uncertainty"])


def test_qmax_rg_warning_is_generated() -> None:
    from gui.analysis import analyze_profile
    from gui.models import AnalysisSettings, SANSProfile

    q = np.linspace(0.001, 0.025, 80)
    rg = 100.0
    intensity = 50.0 * np.exp(-((q * rg) ** 2) / 3.0)
    profile = SANSProfile(
        name="guinier_warning",
        q=q,
        intensity=intensity,
        d_intensity=np.maximum(intensity * 0.01, 1e-12),
        d_q=np.full_like(q, np.nan),
    )
    settings = AnalysisSettings(
        background_method="none",
        guinier_qmin=0.001,
        guinier_qmax=0.020,
        porod_qmin=0.020,
        porod_qmax=0.025,
    )
    result = analyze_profile(profile, settings)
    assert result.guinier_fit.statistics["qmax_Rg_validation"] == "warning"
    assert any("qmax·Rg" in warning for warning in result.warnings)


def test_partial_invariant_is_explicitly_flagged() -> None:
    from gui.analysis import analyze_profile
    from gui.models import AnalysisSettings

    profile = _synthetic_complete_profile()
    settings = AnalysisSettings(
        background_method="none",
        guinier_qmin=0.001,
        guinier_qmax=0.00101,
        porod_qmin=0.025,
        porod_qmax=0.1,
    )
    result = analyze_profile(profile, settings)
    assert result.results["invariant_is_partial"] is True
    assert result.results["invariant_status"] == "partial"
    assert any("PARTIAL INVARIANT" in warning for warning in result.warnings)


def test_three_phase_uncertainty_propagates_reference_and_profile_errors() -> None:
    from gui.analysis import invert_three_phase, three_phase_forward_invariant

    invariant = three_phase_forward_invariant(0.76, 0.16, 0.08, 4.17, 6.20, 0.30)
    result = invert_three_phase(
        invariant,
        0.76,
        0.24,
        4.17,
        6.20,
        0.30,
        invariant_uncertainty_a4=abs(invariant) * 0.01,
        reference_pore_uncertainty=0.005,
    )
    assert np.isfinite(result["phase3_volume_fraction_uncertainty"])
    assert np.isfinite(result["phase2_volume_fraction_uncertainty"])
    assert np.isfinite(result["phase3_saturation_uncertainty"])


def test_local_polynomial_denoising_reduces_noise_and_records_settings() -> None:
    from gui.analysis import analyze_profile
    from gui.models import AnalysisSettings, SANSProfile

    rng = np.random.default_rng(42)
    q = np.logspace(-3, -1, 220)
    clean = 30.0 * np.exp(-((q * 40.0) ** 2) / 3.0) + 2.0e-6 * q**-4
    noise = rng.normal(0.0, 0.10, q.size) * clean
    measured = clean + noise
    profile = SANSProfile(
        name="denoise",
        q=q,
        intensity=measured,
        d_intensity=np.maximum(0.10 * clean, 1e-12),
        d_q=np.full_like(q, np.nan),
    )
    settings = AnalysisSettings(
        background_method="none",
        denoise_enabled=True,
        denoise_qmin=0.01,
        denoise_qmax=0.1,
        denoise_strength=70,
        guinier_qmin=0.001,
        guinier_qmax=0.006,
        porod_qmin=0.03,
        porod_qmax=0.1,
    )
    result = analyze_profile(profile, settings)
    interval = (q >= 0.01) & (q <= 0.1)
    before = np.sqrt(np.mean((measured[interval] - clean[interval]) ** 2))
    after = np.sqrt(
        np.mean((result.corrected_intensity[interval] - clean[interval]) ** 2)
    )
    assert after < before
    assert result.results["denoising_applied"] == "yes"
    assert result.results["denoising_strength_percent"] == 70
    assert result.background_corrected_intensity is not None
    assert result.analysed_uncertainty is not None
    assert any("correlations" in warning for warning in result.warnings)
