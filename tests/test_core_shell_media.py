from __future__ import annotations

# ruff: noqa: B023  # Loop-local closures are consumed synchronously before loop variables advance.
import math

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import j1

from gui.core_shell_fit import fit_core_shell_profiles, write_core_shell_reports
from gui.core_shell_media import (
    CORE_SHELL_CYLINDER_ID,
    CORE_SHELL_SPHERE_ID,
    CORE_SHELL_SPHEROID_ID,
    THICKNESS_MODE,
    TOTAL_SIZE_MODE,
    CoreShellParameters,
    core_shell_intensity,
    core_shell_warnings,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings


def _sphere_reference(q, core_nm, thick_nm, core_sld, shell_sld, matrix_sld, scale, bg):
    rc = 10 * core_nm
    rs = 10 * (core_nm + thick_nm)
    vc = 4 * math.pi * rc**3 / 3
    vs = 4 * math.pi * rs**3 / 3

    def term(x):
        if abs(x) < 1e-8:
            return 1.0
        return 3 * (math.sin(x) - x * math.cos(x)) / x**3

    return np.array(
        [
            scale
            * 1e-4
            * (
                (core_sld - shell_sld) * vc * term(x * rc)
                + (shell_sld - matrix_sld) * vs * term(x * rs)
            )
            ** 2
            / vs
            + bg
            for x in q
        ]
    )


def test_sphere_matches_published_excess_amplitude_and_q_zero():
    q = np.r_[0.0, np.geomspace(1e-4, 0.35, 180)]
    p = CoreShellParameters(
        12, 2.5, 4.2, 1.7, 6.1, scale=0.08, background_cm1=0.003, distribution_width=0
    )
    y, d = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
    ref = _sphere_reference(q, 12, 2.5, 4.2, 1.7, 6.1, 0.08, 0.003)
    np.testing.assert_allclose(y, ref, rtol=2e-13, atol=2e-14)
    assert np.isfinite(y[0]) and d["shell_volume_a3"] > 0


def test_zero_shell_and_equal_sld_limits_are_exact():
    q = np.geomspace(1e-4, 0.4, 160)
    p = CoreShellParameters(
        10, 0, 4, 2, 6, scale=0.12, background_cm1=0.004, distribution_width=0
    )
    y, _ = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, THICKNESS_MODE)
    ref = _sphere_reference(q, 10, 0, 4, 2, 6, 0.12, 0.004)
    np.testing.assert_allclose(y, ref, rtol=2e-13, atol=2e-14)
    match = CoreShellParameters(
        10, 2, 4, 4, 4, scale=0.3, background_cm1=0.007, distribution_width=0.1
    )
    for model in (CORE_SHELL_SPHERE_ID, CORE_SHELL_SPHEROID_ID, CORE_SHELL_CYLINDER_ID):
        ym, _ = core_shell_intensity(q, model, match, TOTAL_SIZE_MODE)
        np.testing.assert_allclose(ym, 0.007, atol=1e-14)


def test_spheroid_and_cylinder_orientation_quadrature_converges_to_direct_integral():
    q = np.array([0.004, 0.025, 0.12])
    for model, p in [
        (
            CORE_SHELL_SPHEROID_ID,
            CoreShellParameters(
                8,
                1.5,
                4,
                2,
                6,
                scale=0.1,
                background_cm1=0,
                distribution_width=0,
                aspect_ratio=2.3,
                shell_polar_ratio=0.8,
                orientation_order=96,
            ),
        ),
        (
            CORE_SHELL_CYLINDER_ID,
            CoreShellParameters(
                5,
                1.2,
                4,
                2,
                6,
                scale=0.1,
                background_cm1=0,
                distribution_width=0,
                cylinder_length_ratio=4.5,
                orientation_order=96,
            ),
        ),
    ]:
        y, _ = core_shell_intensity(q, model, p, TOTAL_SIZE_MODE)
        refs = []
        for qq in q:
            if model == CORE_SHELL_SPHEROID_ID:
                re = 80.0
                rp = re * p.aspect_ratio
                te = 15.0
                res = re + te
                rps = rp + te * p.shell_polar_ratio
                vc = 4 * math.pi * re * re * rp / 3
                vs = 4 * math.pi * res * res * rps / 3

                def f(mu):
                    rc = math.sqrt(re * re * (1 - mu * mu) + rp * rp * mu * mu)
                    rs = math.sqrt(res * res * (1 - mu * mu) + rps * rps * mu * mu)

                    def shape(x):
                        return (
                            1
                            if abs(x) < 1e-9
                            else 3 * (math.sin(x) - x * math.cos(x)) / x**3
                        )

                    a = (p.core_sld_1e6_a2 - p.shell_sld_1e6_a2) * vc * shape(
                        qq * rc
                    ) + (p.shell_sld_1e6_a2 - p.matrix_sld_1e6_a2) * vs * shape(qq * rs)
                    return a * a

            else:
                r = 50.0
                length = 2 * r * p.cylinder_length_ratio
                t = 12.0
                rs = r + t
                ls = length + 2 * t
                vc = math.pi * r * r * length
                vs = math.pi * rs * rs * ls

                def f(mu):
                    sa = math.sqrt(max(1 - mu * mu, 0))
                    xc = qq * r * sa
                    xs = qq * rs * sa
                    radial_c = 1 if abs(xc) < 1e-9 else 2 * j1(xc) / xc
                    radial_s = 1 if abs(xs) < 1e-9 else 2 * j1(xs) / xs
                    zc = qq * 0.5 * length * mu
                    zs = qq * 0.5 * ls * mu
                    axial_c = 1 if abs(zc) < 1e-9 else math.sin(zc) / zc
                    axial_s = 1 if abs(zs) < 1e-9 else math.sin(zs) / zs
                    a = (
                        p.core_sld_1e6_a2 - p.shell_sld_1e6_a2
                    ) * vc * axial_c * radial_c + (
                        p.shell_sld_1e6_a2 - p.matrix_sld_1e6_a2
                    ) * vs * axial_s * radial_s
                    return a * a

            vs_local = (
                (
                    4
                    * math.pi
                    * (80 + 15) ** 2
                    * (80 * p.aspect_ratio + 15 * p.shell_polar_ratio)
                    / 3
                )
                if model == CORE_SHELL_SPHEROID_ID
                else math.pi * (50 + 12) ** 2 * (2 * 50 * p.cylinder_length_ratio + 24)
            )
            refs.append(
                p.scale
                * 1e-4
                * quad(f, 0, 1, epsabs=1e-7, epsrel=1e-10, limit=300)[0]
                / vs_local
            )
        np.testing.assert_allclose(y, refs, rtol=3e-9, atol=2e-11)


def test_both_distribution_modes_are_normalized_and_distinct():
    q = np.geomspace(1e-3, 0.3, 130)
    p = CoreShellParameters(10, 2.0, 4, 1.5, 6, scale=0.08, distribution_width=0.08)
    a, da = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
    b, db = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, THICKNESS_MODE)
    assert sum(da["distribution_weights"]) == pytest.approx(1)
    assert sum(db["distribution_weights"]) == pytest.approx(1)
    assert da["distribution_coordinate"] == "outer_radius_nm"
    assert db["distribution_coordinate"] == "shell_thickness_nm"
    assert not np.allclose(a, b)


def test_noisy_sphere_recovery_with_dq_and_covariance():
    rng = np.random.default_rng(44)
    q = np.geomspace(8e-4, 0.28, 200)
    truth = CoreShellParameters(
        11.5,
        2.2,
        4.0,
        1.7,
        6.0,
        scale=0.09,
        background_cm1=0.002,
        distribution_width=0.06,
    )
    y, _ = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, truth, TOTAL_SIZE_MODE)
    di = np.maximum(0.006 * y, 2e-5)
    profile = SANSProfile("coat", q, y + rng.normal(0, di), di, q * 0.004)
    initial = {
        "core_radius_nm": 10.8,
        "shell_thickness_nm": 2.0,
        "core_sld_1e6_a2": 4.0,
        "shell_sld_1e6_a2": 1.85,
        "matrix_sld_1e6_a2": 6.0,
        "distribution_width": 0.05,
        "scale": 0.085,
        "background_cm1": 0.001,
    }
    analysis = fit_core_shell_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        CORE_SHELL_SPHERE_ID,
        "Core shell",
        TOTAL_SIZE_MODE,
        initial,
        PDSPFitSettings(max_iterations=1600, use_d_q=True, robust_loss="linear"),
    )[0]
    assert analysis.results["core_radius_nm"] == pytest.approx(
        truth.core_radius_nm, rel=0.10
    )
    assert analysis.results["shell_thickness_nm"] == pytest.approx(
        truth.shell_thickness_nm, rel=0.20
    )
    assert analysis.statistics["d_q_used"]
    assert np.asarray(analysis.statistics["covariance"]).shape == (6, 6)
    assert len(analysis.fitted_intensity_lower) == len(analysis.q)


def test_weak_contrast_and_q_support_warnings_and_report(tmp_path):
    q = np.geomspace(0.02, 0.06, 50)
    p = CoreShellParameters(12, 1, 4, 4.01, 6, distribution_width=0.35)
    warnings = core_shell_warnings(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
    assert len(warnings) >= 2
    y, _ = core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
    profile = SANSProfile("weak", q, y, np.maximum(0.01 * y, 1e-5), q * 0.01)
    fit_core_shell_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        CORE_SHELL_SPHERE_ID,
        "Core shell",
        TOTAL_SIZE_MODE,
        {**p.__dict__},
        PDSPFitSettings(max_iterations=500, use_d_q=True, robust_loss="linear"),
    )
    files = write_core_shell_reports(profile, tmp_path)
    assert len(files) == 4
    assert "Porous-media interpretation" in files[0].read_text()
    assert files[2].read_text().splitlines()[0].endswith(",probability")


def test_invalid_total_distribution_fails_closed():
    q = np.array([0.01, 0.02])
    p = CoreShellParameters(1, 5, 4, 2, 6, distribution_width=0.45)
    with pytest.raises(ValueError):
        core_shell_intensity(q, CORE_SHELL_SPHERE_ID, p, TOTAL_SIZE_MODE)
