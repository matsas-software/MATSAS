from __future__ import annotations

import numpy as np
import pytest

from gui import pdsp
from gui.models import SANSProfile
from gui.shape_models import SPHEROID, TRIAXIAL, midpoint_kernel


def _synthetic_profile(
    name: str,
    model_name: str,
    primary: float,
    secondary: float,
    coefficients: np.ndarray,
    *,
    q: np.ndarray,
    edges_nm: np.ndarray,
    orientation_order: int,
    azimuth_order: int,
) -> SANSProfile:
    radius_nm = np.sqrt(edges_nm[:-1] * edges_nm[1:])
    basis = pdsp._hat_basis(np.log(radius_nm), coefficients.size)
    phi = basis @ coefficients
    kernel = midpoint_kernel(
        model_name,
        q,
        radius_nm * 10.0,
        4.0e-6,
        primary,
        secondary,
        orientation_order,
        azimuth_order,
    )
    intensity = kernel @ phi
    return SANSProfile(
        name=name,
        q=q,
        intensity=intensity,
        d_intensity=np.maximum(0.005 * intensity, 1.0e-10),
        d_q=np.zeros_like(q),
        sld1_1e6_a2=4.0,
        sld2_1e6_a2=0.0,
        density1_g_cm3=2.65,
        density2_g_cm3=1.0,
    )


def _settings(model_name: str, mode: str, primary: float, secondary: float = 1.0):
    return pdsp.PDSPModelSettings(
        model_name=model_name,
        radius_min_nm=2.0,
        radius_max_nm=60.0,
        bins=24,
        basis_functions=6,
        smoothness=0.0,
        resolution_iterations=1,
        aspect_ratio=primary,
        secondary_aspect_ratio=secondary,
        aspect_ratio_mode=mode,
        orientation_order=10,
        azimuth_order=14,
    )


def _fit_settings() -> pdsp.PDSPFitSettings:
    return pdsp.PDSPFitSettings(
        max_iterations=300,
        tolerance=1.0e-6,
        posterior_draws=100,
        use_d_q=False,
        robust_loss="linear",
        random_seed=27,
    )


def test_sample_specific_aspect_ratios_are_fitted_independently() -> None:
    q = np.logspace(-3.3, -0.15, 120)
    edges = np.geomspace(2.0, 60.0, 25)
    first = _synthetic_profile(
        "oblate_035",
        SPHEROID,
        0.35,
        1.0,
        np.array([0.001, 0.008, 0.025, 0.020, 0.006, 0.001]),
        q=q,
        edges_nm=edges,
        orientation_order=10,
        azimuth_order=14,
    )
    second = _synthetic_profile(
        "oblate_065",
        SPHEROID,
        0.65,
        1.0,
        np.array([0.002, 0.006, 0.015, 0.026, 0.010, 0.002]),
        q=q,
        edges_nm=edges,
        orientation_order=10,
        azimuth_order=14,
    )
    analyses = pdsp.fit_pdsp_profiles(
        [first, second],
        pdsp.PDSPPreprocessingSettings(background_enabled=False),
        _settings(SPHEROID, "Sample-specific", 0.55),
        _fit_settings(),
    )
    assert analyses[0].results["fitted_primary_aspect_ratio"] == pytest.approx(
        0.35, rel=0.01
    )
    assert analyses[1].results["fitted_primary_aspect_ratio"] == pytest.approx(
        0.65, rel=0.01
    )
    assert analyses[0].settings["joint_aspect_fit"]["mode"] == "Sample-specific"
    assert analyses[1].settings["joint_aspect_fit"]["mode"] == "Sample-specific"


def test_global_aspect_ratio_is_shared_and_covariance_is_persisted() -> None:
    q = np.logspace(-3.3, -0.15, 120)
    edges = np.geomspace(2.0, 60.0, 25)
    profiles = [
        _synthetic_profile(
            "global_a",
            SPHEROID,
            0.42,
            1.0,
            np.array([0.001, 0.007, 0.024, 0.021, 0.006, 0.001]),
            q=q,
            edges_nm=edges,
            orientation_order=10,
            azimuth_order=14,
        ),
        _synthetic_profile(
            "global_b",
            SPHEROID,
            0.42,
            1.0,
            np.array([0.002, 0.004, 0.012, 0.028, 0.012, 0.002]),
            q=q,
            edges_nm=edges,
            orientation_order=10,
            azimuth_order=14,
        ),
    ]
    analyses = pdsp.fit_pdsp_profiles(
        profiles,
        pdsp.PDSPPreprocessingSettings(background_enabled=False),
        _settings(SPHEROID, "Globally fitted", 0.60),
        _fit_settings(),
    )
    ratios = [float(item.results["fitted_primary_aspect_ratio"]) for item in analyses]
    assert ratios[0] == pytest.approx(0.42, rel=0.01)
    assert ratios[1] == pytest.approx(ratios[0], rel=1.0e-12)
    for analysis in analyses:
        joint = analysis.settings["joint_aspect_fit"]
        covariance = np.asarray(joint["covariance"], dtype=float)
        assert covariance.shape == (13, 13)
        assert np.all(np.isfinite(covariance))
        assert analysis.results["primary_aspect_ratio_lower_95"] < ratios[0]
        assert analysis.results["primary_aspect_ratio_upper_95"] > ratios[0]
        assert analysis.statistics["global_joint_parameter_count"] == 13


def test_triaxial_two_ratio_recovery_and_size_shape_covariance() -> None:
    q = np.logspace(-3.3, -0.15, 120)
    edges = np.geomspace(2.0, 60.0, 25)
    profile = _synthetic_profile(
        "triaxial_joint",
        TRIAXIAL,
        0.70,
        0.22,
        np.array([0.001, 0.008, 0.025, 0.020, 0.006, 0.001]),
        q=q,
        edges_nm=edges,
        orientation_order=10,
        azimuth_order=14,
    )
    analysis = pdsp.fit_pdsp_profile(
        profile,
        pdsp.PDSPPreprocessingSettings(background_enabled=False),
        _settings(TRIAXIAL, "Sample-specific", 0.75, 0.30),
        _fit_settings(),
    )
    assert analysis.results["fitted_primary_aspect_ratio"] == pytest.approx(
        0.70, rel=0.015
    )
    assert analysis.results["fitted_secondary_aspect_ratio"] == pytest.approx(
        0.22, rel=0.02
    )
    fitted_secondary = float(analysis.results["fitted_secondary_aspect_ratio"])
    assert analysis.results["secondary_aspect_ratio_lower_95"] <= fitted_secondary
    assert analysis.results["secondary_aspect_ratio_upper_95"] >= fitted_secondary
    assert analysis.results["secondary_aspect_ratio_uncertainty"] >= 0.0
    local_covariance = np.asarray(
        analysis.settings["joint_aspect_fit"]["local_covariance"], dtype=float
    )
    assert local_covariance.shape == (8, 8)
    assert np.any(np.abs(local_covariance[:6, 6:]) > 0.0)
    assert analysis.statistics["r_squared"] > 0.99999


def test_restricted_q_range_produces_identifiability_warning() -> None:
    q = np.logspace(-2.0, -1.0, 45)
    edges = np.geomspace(2.0, 60.0, 25)
    profile = _synthetic_profile(
        "restricted_q",
        SPHEROID,
        0.45,
        1.0,
        np.array([0.001, 0.008, 0.025, 0.020, 0.006, 0.001]),
        q=q,
        edges_nm=edges,
        orientation_order=10,
        azimuth_order=14,
    )
    analysis = pdsp.fit_pdsp_profile(
        profile,
        pdsp.PDSPPreprocessingSettings(background_enabled=False),
        _settings(SPHEROID, "Sample-specific", 0.60),
        _fit_settings(),
    )
    assert "underidentified" in " ".join(analysis.warnings).lower()


@pytest.mark.parametrize(
    "algorithm",
    ["Trust-region least squares", "Nelder–Mead", "Bayesian MAP"],
)
def test_joint_aspect_fit_supports_all_declared_algorithms(algorithm: str) -> None:
    q = np.logspace(-3.0, -0.3, 70)
    edges = np.geomspace(2.0, 40.0, 19)
    profile = _synthetic_profile(
        algorithm,
        SPHEROID,
        0.40,
        1.0,
        np.array([0.004, 0.030, 0.015, 0.002]),
        q=q,
        edges_nm=edges,
        orientation_order=8,
        azimuth_order=12,
    )
    model = pdsp.PDSPModelSettings(
        model_name=SPHEROID,
        radius_min_nm=2.0,
        radius_max_nm=40.0,
        bins=18,
        basis_functions=4,
        smoothness=0.0,
        resolution_iterations=1,
        aspect_ratio=0.60,
        aspect_ratio_mode="Sample-specific",
        orientation_order=8,
        azimuth_order=12,
    )
    fit = pdsp.PDSPFitSettings(
        algorithm=algorithm,
        max_iterations=1000,
        tolerance=1.0e-6,
        posterior_draws=100,
        use_d_q=False,
        robust_loss="linear",
        random_seed=31,
    )
    analysis = pdsp.fit_pdsp_profile(
        profile,
        pdsp.PDSPPreprocessingSettings(background_enabled=False),
        model,
        fit,
    )
    assert analysis.results["fitted_primary_aspect_ratio"] == pytest.approx(
        0.40, rel=0.01
    )
    assert analysis.statistics["r_squared"] > 0.99999
    assert analysis.statistics["inner_distribution_optimizer"] == algorithm
