from __future__ import annotations

import math

import numpy as np
import pytest

from gui.aggregate_fractal import (
    COMBINED_FRACTAL_ID,
    MASS_FRACTAL_ID,
    CombinedFractalParameters,
    MassFractalParameters,
    aggregate_support_warnings,
    combined_fractal_components,
    combined_fractal_intensity,
    mass_fractal_intensity,
)
from gui.fractal_media import local_log_slope
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import (
    fit_aggregate_fractal_profiles,
    write_aggregate_fractal_reports,
)


def _mass_reference(q, p):
    q = np.asarray(q, float)
    r = 10 * p.primary_unit_nm
    xi = 10 * p.correlation_length_nm
    d = p.mass_dimension
    o = d - 1
    x = q * r
    f = np.ones_like(q)
    m = np.abs(x) >= 1e-4
    xs = x[~m]
    f[~m] = 1 - xs * xs / 10 + xs**4 / 280 - xs**6 / 15120
    xl = x[m]
    f[m] = 3 * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    s = np.empty_like(q)
    z = q == 0
    s[z] = math.gamma(o) * o * xi**d
    qp = q[~z]
    s[~z] = (
        math.gamma(o)
        * xi**o
        * (1 + (qp * xi) ** 2) ** (-o / 2)
        * np.sin(o * np.arctan(qp * xi))
        / qp
    )
    return (
        p.amplitude_cm1 * f * f * np.maximum(s, 0) / (math.gamma(o) * o * xi**d)
        + p.background_cm1
    )


def test_mass_fractal_matches_independent_formula_and_limits():
    p = MassFractalParameters(2.25, 0.8, 60, 3, 0.02)
    q = np.r_[0.0, np.geomspace(2e-4, 0.4, 300)]
    y = mass_fractal_intensity(q, p)
    np.testing.assert_allclose(y, _mass_reference(q, p), rtol=2e-13, atol=1e-13)
    assert y[0] == pytest.approx(3.02)
    assert np.all(y >= 0.02)
    y2 = mass_fractal_intensity(q, MassFractalParameters(2.25, 0.8, 60, 6, 0.02))
    np.testing.assert_allclose(y2 - 0.02, 2 * (y - 0.02), rtol=5e-12)


def test_combined_matches_modified_ornstein_zernike_and_slopes():
    p = CombinedFractalParameters(2.2, 2.45, 1.0, 70, 2.0, 0.01)
    q = np.geomspace(1e-4, 1.0, 600)
    mass, surface, y = combined_fractal_components(q, p)
    a = (700**2) / (1.5 * 2.2)
    b = (10**2) / (1.5 * (6 - 2.45 - 2.2))
    ref = (
        2.0 * (1 + q * q * a) ** (-2.2 / 2) * (1 + q * q * b) ** (-(6 - 2.45 - 2.2) / 2)
        + 0.01
    )
    np.testing.assert_allclose(y, ref, rtol=1e-14)
    np.testing.assert_allclose(y, combined_fractal_intensity(q, p))
    assert np.all((mass > 0) & (surface > 0))
    assert combined_fractal_intensity(np.array([0.0]), p)[0] == pytest.approx(2.01)
    slope = local_log_slope(q, y, 0.01)
    mid = (q > 0.004) & (q < 0.025)
    high = (q > 0.2) & (q < 0.5)
    assert np.median(slope[mid]) == pytest.approx(-2.2, abs=0.35)
    assert np.median(slope[high]) == pytest.approx(-(6 - 2.45), abs=0.35)


def test_domains_and_reductions_fail_closed_or_converge():
    with pytest.raises(ValueError):
        mass_fractal_intensity(np.array([0.1]), MassFractalParameters(3.1, 1, 50, 1, 0))
    with pytest.raises(ValueError):
        combined_fractal_intensity(
            np.array([0.1]), CombinedFractalParameters(2.9, 3.1, 1, 50, 1, 0)
        )
    q = np.geomspace(1e-4, 0.2, 100)
    p = CombinedFractalParameters(2.2, 2.5, 1e-4, 50, 1, 0)
    mass, _surface, total = combined_fractal_components(q, p)
    np.testing.assert_allclose(total, mass, rtol=2e-7, atol=1e-12)


@pytest.mark.parametrize(
    "model_id,truth,initial,key,rel",
    [
        (
            MASS_FRACTAL_ID,
            {
                "mass_dimension": 2.25,
                "primary_unit_nm": 0.8,
                "correlation_length_nm": 45,
                "amplitude_cm1": 3,
                "background_cm1": 0.005,
            },
            {
                "mass_dimension": 2.1,
                "primary_unit_nm": 1.0,
                "correlation_length_nm": 40,
                "amplitude_cm1": 2.6,
                "background_cm1": 0,
            },
            "mass_dimension",
            0.08,
        ),
        (
            COMBINED_FRACTAL_ID,
            {
                "mass_dimension": 2.1,
                "surface_dimension": 2.4,
                "primary_unit_rg_nm": 1.1,
                "aggregate_rg_nm": 60,
                "amplitude_cm1": 2.5,
                "background_cm1": 0.003,
            },
            {
                "mass_dimension": 2.0,
                "surface_dimension": 2.3,
                "primary_unit_rg_nm": 1.0,
                "aggregate_rg_nm": 55,
                "amplitude_cm1": 2.2,
                "background_cm1": 0,
            },
            "mass_dimension",
            0.10,
        ),
    ],
)
def test_noisy_recovery_and_identifiability(model_id, truth, initial, key, rel):
    rng = np.random.default_rng(21)
    q = np.geomspace(3e-4, 0.5, 220)
    y = (
        mass_fractal_intensity(q, MassFractalParameters(**truth))
        if model_id == MASS_FRACTAL_ID
        else combined_fractal_intensity(q, CombinedFractalParameters(**truth))
    )
    di = np.maximum(0.006 * y, 2e-6)
    p = SANSProfile("agg", q, y + rng.normal(0, di), di, q * 0.007)
    a = fit_aggregate_fractal_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        model_id,
        "Aggregate",
        initial,
        PDSPFitSettings(max_iterations=1600, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results[key] == pytest.approx(truth[key], rel=rel)
    assert a.statistics["d_q_used"]
    assert np.isfinite(a.statistics["aicc"])
    assert np.isfinite(a.statistics["bic"])
    assert np.asarray(a.statistics["covariance"]).shape[0] == len(
        a.statistics["parameter_names"]
    )
    if model_id == COMBINED_FRACTAL_ID:
        assert set(a.statistics["profile_likelihood"]) == {
            "mass_dimension",
            "surface_dimension",
        }
        assert "mass_component" in a.results and "surface_component" in a.results


def test_underidentified_case_warns_and_report_is_complete(tmp_path):
    pars = {
        "mass_dimension": 2.2,
        "surface_dimension": 2.5,
        "primary_unit_rg_nm": 5.0,
        "aggregate_rg_nm": 12.0,
        "amplitude_cm1": 1.0,
        "background_cm1": 0.0,
    }
    warnings = aggregate_support_warnings(
        COMBINED_FRACTAL_ID, np.geomspace(0.01, 0.04, 30), pars
    )
    assert warnings
    q = np.geomspace(4e-4, 0.35, 140)
    t = MassFractalParameters(2.2, 1.0, 50, 2, 0.01)
    y = mass_fractal_intensity(q, t)
    p = SANSProfile("mass_report", q, y, np.maximum(0.01 * y, 1e-4), q * 0.01)
    fit_aggregate_fractal_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        MASS_FRACTAL_ID,
        "Mass Fractal",
        {
            "mass_dimension": 2.1,
            "primary_unit_nm": 1.2,
            "correlation_length_nm": 45,
            "amplitude_cm1": 1.8,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=1000, use_d_q=True, robust_loss="linear"),
    )
    files = write_aggregate_fractal_reports(p, tmp_path)
    text = files[0].read_text()
    assert len(files) == 3
    for token in (
        "Equation:",
        "Q window",
        "Uncertainty:",
        "Covariance condition:",
        "Model complexity:",
        "Warnings:",
    ):
        assert token in text
