from __future__ import annotations

import math

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.pdsp import (
    PDSPFitSettings,
    PDSPModelSettings,
    PDSPPreprocessingSettings,
    fit_pdsp_profile,
)
from gui.shape_models import (
    ANALYTICAL_SPHERE,
    CYLINDER,
    SHALE_PORE,
    SPHEROID,
    TRIAXIAL,
    analytical_sphere_bin_kernel,
    analytical_sphere_bin_kernel_reference,
    cylinder_form_factor,
    geometry_arrays,
    midpoint_kernel,
    rectangular_prism_form_factor,
    sphere_form_factor,
    spheroid_form_factor,
    triaxial_form_factor,
)


def test_analytical_sphere_bin_kernel_matches_quadrature_oracle() -> None:
    q = np.array([0.0, 1.0e-6, 2.0e-3, 0.015, 0.06, 0.16])
    edges = np.geomspace(8.0, 900.0, 7)
    contrast = 4.17e-6
    production = analytical_sphere_bin_kernel(q, edges, contrast)
    reference = analytical_sphere_bin_kernel_reference(q, edges, contrast)
    np.testing.assert_allclose(production, reference, rtol=1.2e-4, atol=2e-8)
    assert np.all(production >= 0)


def test_analytical_bin_narrows_to_classic_sphere() -> None:
    q = np.logspace(-4, -0.2, 80)
    center = 180.0
    contrast = 3.2e-6
    edges = np.array([center * (1 - 1e-5), center * (1 + 1e-5)])
    analytical = analytical_sphere_bin_kernel(q, edges, contrast)[:, 0]
    classic = midpoint_kernel(
        "Polydisperse Sphere — PDSP", q, np.array([center]), contrast, 1.0, 1.0, 32, 48
    )[:, 0]
    np.testing.assert_allclose(analytical, classic, rtol=3e-5, atol=1e-10)


def test_spheroid_spherical_reduction_and_extreme_limits() -> None:
    q = np.concatenate(([0.0], np.logspace(-4, -0.2, 70)))
    rv = np.geomspace(10.0, 800.0, 8)
    sphere = sphere_form_factor(q, rv)
    np.testing.assert_allclose(spheroid_form_factor(q, rv, 1.0, 48), sphere, rtol=2e-12)
    for kappa in (0.08, 12.0):
        values = spheroid_form_factor(q, rv, kappa, 64)
        assert np.all(np.isfinite(values))
        assert np.all(values >= 0)
        np.testing.assert_allclose(values[0], 1.0, atol=2e-14)


def test_cylinder_bessel_sinc_limits_are_stable() -> None:
    q = np.array([0.0, 1e-12, 1e-7, 1e-3, 0.1])
    rv = np.geomspace(10.0, 500.0, 7)
    for aspect in (0.05, 1.0, 30.0):
        values = cylinder_form_factor(q, rv, aspect, 64)
        assert np.all(np.isfinite(values))
        assert np.all(values >= 0)
        np.testing.assert_allclose(values[0], 1.0, atol=2e-14)


def test_triaxial_nested_reductions_and_repeatability() -> None:
    q = np.concatenate(([0.0], np.logspace(-3.5, -0.3, 50)))
    rv = np.geomspace(15.0, 400.0, 6)
    sphere = sphere_form_factor(q, rv)
    first = triaxial_form_factor(q, rv, 1.0, 1.0, 24, 36)
    second = triaxial_form_factor(q, rv, 1.0, 1.0, 24, 36)
    np.testing.assert_allclose(first, sphere, rtol=3e-12, atol=3e-14)
    np.testing.assert_array_equal(first, second)
    axisymmetric = triaxial_form_factor(q, rv, 1.0, 0.35, 64, 24)
    spheroid = spheroid_form_factor(q, rv, 0.35, 64)
    np.testing.assert_allclose(axisymmetric, spheroid, rtol=2e-5, atol=2e-7)


def test_finite_shale_pore_is_prior_art_rectangular_prism() -> None:
    q = np.array([0.0, 1e-8, 0.002, 0.04])
    rv = np.geomspace(10.0, 300.0, 5)
    form = rectangular_prism_form_factor(q, rv, 0.4, 0.08, 28, 40)
    assert np.all(np.isfinite(form))
    assert np.all(form >= 0)
    np.testing.assert_allclose(form[0], 1.0, atol=2e-14)
    geometry = geometry_arrays(SHALE_PORE, rv / 10.0, 0.4, 0.08)
    assert geometry.geometry_note.startswith("Exact rectangular-prism")
    np.testing.assert_allclose(
        geometry.volume_A3,
        4.0 * math.pi * rv**3 / 3.0,
        rtol=2e-14,
    )


@pytest.mark.parametrize(
    ("model_name", "aspect", "secondary"),
    [
        (ANALYTICAL_SPHERE, 1.0, 1.0),
        (SPHEROID, 0.35, 1.0),
        (CYLINDER, 5.0, 1.0),
        (TRIAXIAL, 0.65, 0.22),
        (SHALE_PORE, 0.4, 0.08),
    ],
)
def test_synthetic_distribution_recovery_for_each_model(
    model_name: str,
    aspect: float,
    secondary: float,
) -> None:
    q = np.logspace(-3.0, -0.35, 90)
    edges = np.geomspace(1.2, 70.0, 37)
    radius_nm = np.sqrt(edges[:-1] * edges[1:])
    shape = np.exp(-0.5 * ((np.log(radius_nm) - np.log(12.0)) / 0.45) ** 2)
    phi = 0.09 * shape / np.sum(shape)
    contrast = 4.17e-6
    if model_name == ANALYTICAL_SPHERE:
        kernel = analytical_sphere_bin_kernel(q, edges * 10.0, contrast)
    else:
        kernel = midpoint_kernel(
            model_name,
            q,
            radius_nm * 10.0,
            contrast,
            aspect,
            secondary,
            20,
            28,
        )
    intensity = kernel @ phi + 0.001
    profile = SANSProfile(
        name=model_name,
        q=q,
        intensity=intensity,
        d_intensity=np.maximum(0.02 * intensity, 1e-8),
        d_q=0.015 * q,
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
        density1_g_cm3=2.65,
        density2_g_cm3=1.0,
    )
    analysis = fit_pdsp_profile(
        profile,
        PDSPPreprocessingSettings(
            background_enabled=True,
            background_method="manual",
            manual_background=0.001,
        ),
        PDSPModelSettings(
            model_name=model_name,
            radius_min_nm=1.2,
            radius_max_nm=70.0,
            bins=36,
            basis_functions=10,
            smoothness=0.04,
            resolution_iterations=2,
            aspect_ratio=aspect,
            secondary_aspect_ratio=secondary,
            orientation_order=20,
            azimuth_order=28,
        ),
        PDSPFitSettings(max_iterations=1000, posterior_draws=50, random_seed=19),
    )
    assert analysis.model_name == model_name
    assert float(analysis.statistics["r_squared"]) > 0.99
    assert float(analysis.results["porosity"]) == pytest.approx(0.09, rel=0.18)
    assert np.all(analysis.volume_fraction_bin >= 0)
    assert "morphology" in " ".join(analysis.warnings).lower()
