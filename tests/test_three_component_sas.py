from __future__ import annotations

import numpy as np
import pytest

from gui.analysis import (
    AnalysisSettings,
    analyze_three_phase_profile,
    invert_three_phase,
    three_component_forward_invariant,
)
from gui.models import SASProfile


def test_saxs_three_component_forward_inverse_recovers_known_fractions() -> None:
    fractions = (0.65, 0.22, 0.13)
    slds = (18.8, 9.4, 1.1)
    qinv = three_component_forward_invariant(*fractions, *slds)
    result = invert_three_phase(qinv, fractions[0], fractions[1] + fractions[2], *slds)
    assert result["phase1_volume_fraction"] == pytest.approx(fractions[0])
    assert result["phase2_volume_fraction"] == pytest.approx(fractions[1], abs=1e-10)
    assert result["phase3_volume_fraction"] == pytest.approx(fractions[2], abs=1e-10)
    assert sum(result[k] for k in ("phase1_volume_fraction", "phase2_volume_fraction", "phase3_volume_fraction")) == pytest.approx(1.0)


def test_equal_component_contrast_is_rejected() -> None:
    with pytest.raises(ValueError):
        invert_three_phase(1e-9, 0.7, 0.3, 18.0, 9.0, 9.0)


def test_near_equal_component_contrast_is_flagged() -> None:
    slds = (18.0, 9.0, 9.000001)
    qinv = three_component_forward_invariant(0.7, 0.2, 0.1, *slds)
    result = invert_three_phase(qinv, 0.7, 0.3, *slds)
    assert result["contrast_condition"] == "ill-conditioned"
    assert result["contrast_condition_ratio"] < 1e-6


def test_relative_saxs_profile_keeps_integral_without_quantitative_partition() -> None:
    q = np.geomspace(0.003, 0.25, 140)
    intensity = 0.03 / (1 + (q * 45) ** 4) + 1e-4
    profile = SASProfile(
        "relative_saxs",
        q,
        intensity,
        np.maximum(0.02 * intensity, 1e-6),
        q * 0.002,
        sld1_1e6_a2=18.8,
        sld2_1e6_a2=9.4,
        sld3_1e6_a2=1.1,
        technique="SAXS",
        intensity_scale="Relative",
    )
    result = analyze_three_phase_profile(profile, AnalysisSettings(), 0.7, 0.3)
    assert result.results["absolute_fraction_inversion_performed"] is False
    assert result.results["relative_invariant_A-4"] == result.q_total
    assert "phase3_volume_fraction" not in result.results
