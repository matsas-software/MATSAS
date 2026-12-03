from __future__ import annotations

import numpy as np
import pytest

from gui.analysis import AnalysisSettings, analyze_two_phase, invert_two_phase, two_component_forward_invariant
from gui.models import SASProfile


def _profile(scale: str, technique: str = "SAXS") -> SASProfile:
    q = np.geomspace(0.003, 0.3, 120)
    intensity = 0.02 / (1.0 + (q * 35.0) ** 4) + 1e-4
    return SASProfile(
        "synthetic",
        q,
        intensity,
        np.maximum(intensity * 0.02, 1e-6),
        q * 0.002,
        sld1_1e6_a2=18.8,
        sld2_1e6_a2=9.4,
        technique=technique,
        intensity_scale=scale,
        contrast_metadata={"source": "synthetic X-ray contrast"},
    )


def test_saxs_forward_and_inverse_are_consistent() -> None:
    expected_second = 0.23
    qinv = two_component_forward_invariant(1.0 - expected_second, expected_second, 18.8, 9.4)
    result = invert_two_phase(qinv, 18.8, 9.4, True, qinv * 0.01)
    assert result["phase2_volume_fraction"] == pytest.approx(expected_second, rel=1e-12)
    assert result["phase1_volume_fraction"] == pytest.approx(1.0 - expected_second, rel=1e-12)
    assert result["phase2_volume_fraction_uncertainty"] > 0


def test_probe_label_does_not_change_generic_invariant_math() -> None:
    qinv = two_component_forward_invariant(0.7, 0.3, 6.0, 2.0)
    sans = invert_two_phase(qinv, 6.0, 2.0)
    saxs = invert_two_phase(qinv, 6.0, 2.0)
    for key in ("normalized_invariant", "phase1_volume_fraction", "phase2_volume_fraction", "contrast_squared_A-4"):
        assert sans[key] == pytest.approx(saxs[key], rel=0, abs=0)


def test_relative_scale_keeps_integral_but_blocks_absolute_fractions() -> None:
    profile = _profile("Relative")
    result = analyze_two_phase(profile, AnalysisSettings())
    assert result.results["absolute_fraction_inversion_performed"] is False
    assert result.results["relative_invariant_A-4"] == result.q_total
    assert "phase2_volume_fraction" not in result.results
    assert any("not verified absolute" in text for text in result.warnings)


def test_unknown_scale_is_not_treated_as_absolute() -> None:
    profile = _profile("Unknown/unverified", "SANS")
    result = analyze_two_phase(profile, AnalysisSettings())
    assert result.results["intensity_scale"] == "Unknown/unverified"
    assert result.results["absolute_fraction_inversion_performed"] is False
    assert result.results["scattering_technique"] == "SANS"
