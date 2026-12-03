from __future__ import annotations

import math

import numpy as np
import pytest

from gui.fractal_media import (
    DIFFUSE_INTERFACE_ID,
    SURFACE_FRACTAL_ID,
    DiffuseInterfaceParameters,
    SurfaceFractalParameters,
    diffuse_interface_intensity,
    local_log_slope,
    support_warnings,
    surface_fractal_intensity,
    surface_fractal_validity_window,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.porous_fit import fit_interface_profiles, write_interface_reports


def _published_surface_reference(q, p):
    q = np.asarray(q, dtype=float)
    r = 10 * p.lower_cutoff_nm
    xi = 10 * p.upper_cutoff_nm
    x = q * r
    f = np.ones_like(q)
    mask = np.abs(x) >= 1e-4
    xs = x[~mask]
    f[~mask] = 1 - xs * xs / 10 + xs**4 / 280 - xs**6 / 15120
    xl = x[mask]
    f[mask] = 3 * (np.sin(xl) - xl * np.cos(xl)) / xl**3
    order = 5 - p.surface_dimension
    s = np.zeros_like(q)
    pos = q > 0
    qp = q[pos]
    s[pos] = (
        math.gamma(order)
        * xi**order
        * (1 + (qp * xi) ** 2) ** (-order / 2)
        * np.sin(-order * np.arctan(qp * xi))
        / qp
    )
    raw = np.maximum(f * f * s, 0)
    qlo = 5 / ((3 - p.surface_dimension) * xi)
    qhi = 1 / r
    qref = math.sqrt(qlo * qhi)
    xr = qref * r
    fr = 3 * (math.sin(xr) - xr * math.cos(xr)) / xr**3
    sr = (
        math.gamma(order)
        * xi**order
        * (1 + (qref * xi) ** 2) ** (-order / 2)
        * math.sin(-order * math.atan(qref * xi))
        / qref
    )
    return p.amplitude_cm1 * raw / (fr * fr * sr) + p.background_cm1


def test_surface_fractal_matches_independent_published_formula_and_slope():
    p = SurfaceFractalParameters(2.5, 0.5, 50.0, 3.0, 0.02)
    q = np.geomspace(0.021, 0.18, 180)
    y = surface_fractal_intensity(q, p)
    np.testing.assert_allclose(
        y, _published_surface_reference(q, p), rtol=2e-13, atol=1e-13
    )
    slope = local_log_slope(q, y, p.background_cm1)
    mask = (q > 0.035) & (q < 0.09)
    assert np.median(slope[mask]) == pytest.approx(-3.5, abs=0.25)
    assert surface_fractal_intensity(np.array([0.0]), p)[0] == pytest.approx(
        p.background_cm1
    )
    qlo, qhi = surface_fractal_validity_window(p)
    assert qlo == pytest.approx(0.02)
    assert qhi == pytest.approx(0.2)
    assert np.all(y >= p.background_cm1)


def test_diffuse_interface_smooth_limit_and_damping():
    q = np.geomspace(1e-4, 0.5, 300)
    sharp = DiffuseInterfaceParameters(30.0, 0.0, 2.0, 0.01)
    diffuse = DiffuseInterfaceParameters(30.0, 1.2, 2.0, 0.01)
    ys = diffuse_interface_intensity(q, sharp)
    yd = diffuse_interface_intensity(q, diffuse)
    assert ys[0] == pytest.approx(2.01, rel=1e-5)
    assert yd[-1] < ys[-1]
    x = q * 300.0
    np.testing.assert_allclose(ys, 2.0 / (1 + x**4) + 0.01, rtol=1e-14)
    high = (q > 0.03) & (q < 0.08)
    slope = local_log_slope(q, ys, 0.01)
    assert np.median(slope[high]) == pytest.approx(-4.0, abs=0.08)


def test_invalid_domains_fail_closed():
    with pytest.raises(ValueError):
        surface_fractal_intensity(
            np.array([0.1]), SurfaceFractalParameters(1.9, 1, 10, 1, 0)
        )
    with pytest.raises(ValueError):
        surface_fractal_intensity(
            np.array([0.1]), SurfaceFractalParameters(2.5, 10, 1, 1, 0)
        )
    with pytest.raises(ValueError):
        surface_fractal_intensity(
            np.array([0.1]), SurfaceFractalParameters(2.99, 1, 10, 1, 0)
        )
    with pytest.raises(ValueError):
        diffuse_interface_intensity(
            np.array([0.1]), DiffuseInterfaceParameters(10, -1, 1, 0)
        )


@pytest.mark.parametrize(
    "model_id,truth,initial,key,tolerance,qmin,qmax",
    [
        (
            SURFACE_FRACTAL_ID,
            {
                "surface_dimension": 2.45,
                "lower_cutoff_nm": 0.5,
                "upper_cutoff_nm": 70.0,
                "amplitude_cm1": 2.5,
                "background_cm1": 0.01,
            },
            {
                "surface_dimension": 2.4,
                "lower_cutoff_nm": 0.55,
                "upper_cutoff_nm": 65.0,
                "amplitude_cm1": 2.2,
                "background_cm1": 0.0,
            },
            "surface_dimension",
            0.08,
            0.016,
            0.16,
        ),
        (
            DIFFUSE_INTERFACE_ID,
            {
                "domain_scale_nm": 10.0,
                "interface_width_nm": 0.9,
                "amplitude_cm1": 10.0,
                "background_cm1": 0.0,
            },
            {
                "domain_scale_nm": 8.0,
                "interface_width_nm": 0.6,
                "amplitude_cm1": 8.0,
                "background_cm1": 0.0,
            },
            "interface_width_nm",
            0.10,
            4e-4,
            0.45,
        ),
    ],
)
def test_synthetic_recovery_with_di_dq(
    model_id, truth, initial, key, tolerance, qmin, qmax
):
    rng = np.random.default_rng(17)
    q = np.geomspace(qmin, qmax, 220)
    y = (
        surface_fractal_intensity(q, SurfaceFractalParameters(**truth))
        if model_id == SURFACE_FRACTAL_ID
        else diffuse_interface_intensity(q, DiffuseInterfaceParameters(**truth))
    )
    di = np.maximum(0.005 * y, 1e-8)
    profile = SANSProfile(
        "interface_synthetic", q, y + rng.normal(0, di), di, q * 0.008
    )
    a = fit_interface_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        model_id,
        "test",
        initial,
        PDSPFitSettings(max_iterations=1800, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results[key] == pytest.approx(truth[key], rel=tolerance)
    assert a.statistics["d_q_used"] is True
    assert len(a.results["local_log_slope"]) == len(a.q)
    assert len(a.q) <= len(q)


def test_insufficient_support_warns_and_export_is_tidy(tmp_path):
    pars = {
        "surface_dimension": 2.5,
        "lower_cutoff_nm": 0.5,
        "upper_cutoff_nm": 70.0,
        "amplitude_cm1": 1.0,
        "background_cm1": 0.0,
    }
    assert support_warnings(SURFACE_FRACTAL_ID, np.geomspace(0.03, 0.05, 30), pars)
    q = np.geomspace(5e-4, 0.3, 120)
    truth = DiffuseInterfaceParameters(30, 0.8, 2.0, 0.01)
    y = diffuse_interface_intensity(q, truth)
    p = SANSProfile("diffuse", q, y, np.maximum(y * 0.01, 1e-4), q * 0.01)
    fit_interface_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        DIFFUSE_INTERFACE_ID,
        "Diffuse",
        {
            "domain_scale_nm": 25,
            "interface_width_nm": 0.6,
            "amplitude_cm1": 1.8,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=800, use_d_q=True, robust_loss="linear"),
    )
    created = write_interface_reports(p, tmp_path)
    assert len(created) == 3
    assert "local_log_slope" in created[2].read_text()
    assert "specific surface area" in created[0].read_text()


def test_surface_boundary_stability_and_underidentified_warning():
    p = SurfaceFractalParameters(2.94, 0.1, 500.0, 1.0, 0.0)
    qlo, qhi = surface_fractal_validity_window(p)
    q = np.array(
        [
            0.0,
            qlo * (1 - 1e-8),
            qlo,
            qlo * (1 + 1e-8),
            qhi * (1 - 1e-8),
            qhi,
            qhi * (1 + 1e-8),
        ]
    )
    y = surface_fractal_intensity(q, p)
    assert np.all(np.isfinite(y))
    assert np.all(y >= 0)
    pars = {
        "surface_dimension": p.surface_dimension,
        "lower_cutoff_nm": p.lower_cutoff_nm,
        "upper_cutoff_nm": p.upper_cutoff_nm,
        "amplitude_cm1": p.amplitude_cm1,
        "background_cm1": p.background_cm1,
    }
    warnings = support_warnings(
        SURFACE_FRACTAL_ID, np.geomspace(qlo * 1.2, qlo * 2.0, 25), pars
    )
    assert any("less than one decade" in item for item in warnings)


def test_interface_report_contains_reproducibility_contract(tmp_path):
    q = np.geomspace(5e-4, 0.3, 120)
    truth = DiffuseInterfaceParameters(30, 0.8, 2.0, 0.01)
    y = diffuse_interface_intensity(q, truth)
    p = SANSProfile("report_case", q, y, np.maximum(y * 0.01, 1e-4), q * 0.01)
    fit_interface_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        DIFFUSE_INTERFACE_ID,
        "Diffuse",
        {
            "domain_scale_nm": 25,
            "interface_width_nm": 0.6,
            "amplitude_cm1": 1.8,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=800, use_d_q=True, robust_loss="linear"),
    )
    report = write_interface_reports(p, tmp_path)[0].read_text()
    for token in (
        "Equation:",
        "Provenance:",
        "Constraints:",
        "Q window",
        "Uncertainty method:",
        "Numerical covariance condition:",
        "Non-uniqueness:",
        "Warnings:",
    ):
        assert token in report
