from __future__ import annotations

import numpy as np
import pytest

from gui.models import SASProfile
from gui.pdsp import PDSPFitSettings, PDSPModelSettings, PDSPPreprocessingSettings, fit_pdsp_profile
from gui.sas import IntensityScale, intensity_operation_policy, operation_allowed, require_absolute_intensity


def test_operation_matrix_distinguishes_relative_safe_and_absolute_only() -> None:
    for operation in ("guinier", "porod_exponent", "fractal_exponent", "shape_fit", "relative_invariant"):
        assert operation_allowed("Relative", operation)
        assert operation_allowed("Unknown", operation)
    for operation in ("invariant_volume_fraction", "absolute_number_density", "absolute_surface_area", "absolute_model_volume_fraction"):
        assert operation_allowed("Absolute", operation)
        assert not operation_allowed("Relative", operation)
        assert not operation_allowed("Unknown/unverified", operation)
        with pytest.raises(ValueError, match="requires verified absolute intensity"):
            require_absolute_intensity("Relative", operation)
    assert intensity_operation_policy("shape_fit").absolute_required is False


def test_relative_model_fit_suppresses_absolute_physical_outputs() -> None:
    q = np.logspace(-3.0, -0.4, 80)
    intensity = 20.0 * np.exp(-(q * 80.0) ** 2 / 5.0) + 0.01
    profile = SASProfile(
        "relative",
        q,
        intensity,
        np.maximum(intensity * 0.03, 1e-4),
        q * 0.001,
        technique="SAXS",
        intensity_scale="Relative",
        sld1_1e6_a2=10.0,
        sld2_1e6_a2=2.0,
        density1_g_cm3=2.2,
        density2_g_cm3=1.0,
    )
    analysis = fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(background_enabled=True, background_method="manual", manual_background=0.01),
        PDSPModelSettings(radius_min_nm=1.0, radius_max_nm=30.0, bins=24, basis_functions=6),
        PDSPFitSettings(max_iterations=200, posterior_draws=20, random_seed=4, use_d_q=False),
    )
    assert np.isnan(float(analysis.results["porosity"]))
    assert np.isnan(float(analysis.results["total_number_density_cm-3"]))
    assert np.all(np.isnan(analysis.number_density_cm3))
    assert analysis.statistics["absolute_quantities_available"] is False
    assert any("requires verified absolute intensity" in item for item in analysis.warnings)
