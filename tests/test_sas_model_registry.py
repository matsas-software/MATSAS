from __future__ import annotations

import numpy as np
import pytest

from gui.models import SASProfile
from gui.pdsp import PDSPFitSettings, PDSPModelSettings, PDSPPreprocessingSettings, fit_pdsp_profile, sphere_form_factor
from gui.porous_registry import families, model_technique_classification, models_for_family, models_for_technique


def test_all_registered_models_are_shared_by_conventional_sans_and_saxs() -> None:
    sans = models_for_technique("SANS")
    saxs = models_for_technique("SAXS")
    assert len(families()) == 12
    assert len(sans) == len(saxs) == 33
    assert {m.model_id for m in sans} == {m.model_id for m in saxs}
    classification = model_technique_classification()
    assert set(classification) == {m.model_id for m in sans}
    assert all(value == ("SANS", "SAXS") for value in classification.values())


def _synthetic(technique: str) -> SASProfile:
    q = np.logspace(-3.0, -0.4, 100)
    radius_nm = np.geomspace(2.0, 70.0, 36)
    radius_a = radius_nm * 10.0
    shape = np.exp(-0.5 * ((np.log(radius_nm) - np.log(14.0)) / 0.45) ** 2)
    bins = 0.09 * shape / np.sum(shape)
    volume = 4.0 * np.pi * radius_a**3 / 3.0
    kernel = (4.0e-6) ** 2 * 1e8 * sphere_form_factor(q, radius_a) * volume[None, :]
    intensity = kernel @ bins + 0.004
    return SASProfile(
        technique.lower(), q, intensity, np.maximum(intensity * 0.02, 1e-5), q * 0.001,
        sld1_1e6_a2=4.0, sld2_1e6_a2=0.0, density1_g_cm3=2.65, density2_g_cm3=1.0, technique=technique,
    )


def test_matched_contrast_sans_saxs_fit_uses_same_geometry_engine() -> None:
    prep = PDSPPreprocessingSettings(background_enabled=True, background_method="manual", manual_background=0.004)
    model = PDSPModelSettings(radius_min_nm=1.5, radius_max_nm=80.0, bins=36, basis_functions=8, smoothness=0.05)
    fit = PDSPFitSettings(max_iterations=700, posterior_draws=30, random_seed=17, use_d_q=False)
    sans = fit_pdsp_profile(_synthetic("SANS"), prep, model, fit)
    saxs = fit_pdsp_profile(_synthetic("SAXS"), prep, model, fit)
    np.testing.assert_allclose(sans.fitted_intensity, saxs.fitted_intensity, rtol=1e-12, atol=1e-14)
    assert sans.results["porosity"] == pytest.approx(saxs.results["porosity"], rel=1e-12)
