from __future__ import annotations

import numpy as np
import pytest

from gui.analysis import AnalysisSettings, analyze_two_phase
from gui.models import SANSProfile
from gui.sas import SASContext, ScatteringTechnique


def _curve(technique: str) -> SANSProfile:
    q = np.geomspace(0.004, 0.3, 180)
    intensity = 0.07 / (1 + (q * 45) ** 4) + 0.001
    di = np.full_like(q, 2e-4)
    dq = q * 0.002
    return SANSProfile(
        "generic",
        q,
        intensity,
        di,
        dq,
        sld1_1e6_a2=4.0,
        sld2_1e6_a2=1.0,
        technique=technique,
    )


def test_technique_values_are_strict_and_normalised():
    assert ScatteringTechnique.parse("sans") is ScatteringTechnique.SANS
    assert ScatteringTechnique.parse("SAXS") is ScatteringTechnique.SAXS
    with pytest.raises(ValueError):
        ScatteringTechnique.parse("light")


def test_context_round_trip_and_probe_validation():
    context = SASContext(ScatteringTechnique.SAXS, wavelength_a=1.0, xray_energy_kev=12.39842)
    restored = SASContext.from_record(context.as_record())
    assert restored == context
    with pytest.raises(ValueError):
        SASContext(ScatteringTechnique.SANS, xray_energy_kev=12.0)


def test_generic_invariant_core_is_probe_independent_for_matched_inputs():
    settings = AnalysisSettings(background_method="manual", manual_background=0.001)
    left = _curve("SANS")
    right = _curve("SAXS")
    analyze_two_phase(left, settings)
    analyze_two_phase(right, settings)
    assert left.analysis is not None and right.analysis is not None
    assert left.analysis.q_total == pytest.approx(right.analysis.q_total, rel=1e-13)
    assert left.analysis.results["phase2_volume_fraction"] == pytest.approx(
        right.analysis.results["phase2_volume_fraction"], rel=1e-13
    )
