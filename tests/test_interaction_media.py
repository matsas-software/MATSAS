from __future__ import annotations

import math

import numpy as np
import pytest

from gui.interaction_fit import fit_interaction_profiles, write_interaction_reports
from gui.interaction_media import (
    HARD_SPHERE_ID,
    InteractionParameters,
    compatible_interactions,
    coupled_intensity,
    hard_sphere_sq,
    screened_charge_sq,
    square_well_sq,
    sticky_hard_sphere_sq,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings
from gui.shape_models import sphere_form_factor


def _hard_reference(q, r, phi):
    x = 2 * np.asarray(q) * r * 10
    d = 1 / (1 - phi) ** 2
    a = ((1 + 2 * phi) * d) ** 2
    b = -6 * phi * ((1 + 0.5 * phi) * d) ** 2
    g = 0.5 * phi * a
    out = []
    for z in x:
        if abs(z) < 5e-6:
            out.append(1 / a)
            continue
        if abs(z) < 0.05:
            ff = (
                8 * a
                + 6 * b
                + 4 * g
                + (
                    -0.8 * a
                    - b / 1.5
                    - 0.5 * g
                    + (a / 35 + 0.0125 * b + 0.02 * g) * z * z
                )
                * z
                * z
            )
            out.append(1 / (1 + phi * ff))
            continue
        s = math.sin(z)
        c = math.cos(z)
        ff = (
            (
                g
                * ((4 * z * z - 24) * z * s - (z**4 - 12 * z * z + 24) * c + 24)
                / z**2
                + b * (2 * z * s - (z * z - 2) * c - 2)
            )
            / z
            + a * (s - z * c)
        ) / z
        out.append(1 / (1 + 24 * phi * ff / z**2))
    return np.asarray(out)


def test_hard_sphere_matches_independent_reference_and_limits():
    q = np.geomspace(1e-6, 1, 300)
    y = hard_sphere_sq(q, 8, 0.22)
    ref = _hard_reference(q, 8, 0.22)
    np.testing.assert_allclose(y, ref, rtol=3e-13, atol=2e-13)
    assert hard_sphere_sq(np.array([1e-12]), 8, 0.22)[0] == pytest.approx(
        (1 - 0.22) ** 4 / (1 + 2 * 0.22) ** 2, rel=2e-10
    )
    assert hard_sphere_sq(np.array([10.0]), 8, 0.22)[0] == pytest.approx(1, rel=2e-4)
    np.testing.assert_allclose(hard_sphere_sq(q, 8, 0), 1)


def test_sticky_square_well_and_screened_models_are_positive_and_reduce():
    q = np.geomspace(2e-4, 0.8, 240)
    base = InteractionParameters(
        radius_nm=7,
        volume_fraction=0.05,
        stickiness=0.3,
        perturbation=0.05,
        well_depth_kbt=0.4,
        well_width_ratio=1.18,
        charge_e=4,
        screening_length_nm=5,
    )
    for fn in (sticky_hard_sphere_sq, square_well_sq, screened_charge_sq):
        y = fn(q, base)
        assert np.all(np.isfinite(y)) and np.all(y > 0)
    dilute = InteractionParameters(**{**base.__dict__, "volume_fraction": 0})
    np.testing.assert_allclose(sticky_hard_sphere_sq(q, dilute), 1)
    np.testing.assert_allclose(square_well_sq(q, dilute), 1)
    np.testing.assert_allclose(screened_charge_sq(q, dilute), 1)
    uncharged = InteractionParameters(**{**base.__dict__, "charge_e": 0})
    np.testing.assert_allclose(
        screened_charge_sq(q, uncharged), hard_sphere_sq(q, 7, 0.05), rtol=2e-14
    )
    assert sticky_hard_sphere_sq(np.array([2.0]), base)[0] == pytest.approx(1, rel=0.03)
    assert square_well_sq(np.array([2.0]), base)[0] == pytest.approx(1, rel=0.03)


def test_screened_charge_matches_direct_rpa_construction():
    q = np.geomspace(0.001, 0.5, 100)
    p = InteractionParameters(
        radius_nm=6,
        volume_fraction=0.08,
        charge_e=3,
        screening_length_nm=4,
        temperature_k=310,
        dielectric_relative=70,
    )
    hs = hard_sphere_sq(q, p.radius_nm, p.volume_fraction)
    e = 1.602176634e-19
    eps = 8.8541878128e-12
    kb = 1.380649e-23
    lb = e**2 / (4 * math.pi * eps * p.dielectric_relative * kb * p.temperature_k) * 1e9
    k = 1 / p.screening_length_nm
    rho = 3 * p.volume_fraction / (4 * math.pi * p.radius_nm**3)
    c = p.charge_e**2 * lb * math.exp(2 * p.radius_nm * k) / (1 + p.radius_nm * k) ** 2
    ref = 1 / (1 / hs + rho * 4 * math.pi * c / ((q * 10) ** 2 + k * k))
    np.testing.assert_allclose(screened_charge_sq(q, p), ref, rtol=3e-14)


def test_form_factor_is_sealed_and_compatibility_fails_closed():
    q = np.geomspace(0.001, 0.5, 80)
    p = InteractionParameters(
        radius_nm=9, volume_fraction=0.15, scale_cm1=2, background_cm1=0.01
    )
    total, d = coupled_intensity(q, HARD_SPHERE_ID, p)
    sealed = sphere_form_factor(q, np.array([90.0]))[:, 0]
    np.testing.assert_allclose(d["form_factor"], sealed, rtol=0, atol=0)
    np.testing.assert_allclose(total, 2 * sealed * d["structure_factor"] + 0.01)
    assert (
        HARD_SPHERE_ID in compatible_interactions("pdsp")
        and compatible_interactions("finite_shale_pore") == ()
    )


def test_synthetic_concentration_recovery_with_di_dq_and_identifiability(tmp_path):
    rng = np.random.default_rng(81)
    q = np.geomspace(0.001, 0.45, 220)
    truth = InteractionParameters(
        radius_nm=8.5, volume_fraction=0.19, scale_cm1=1.6, background_cm1=0.003
    )
    y, _ = coupled_intensity(q, HARD_SPHERE_ID, truth)
    di = np.maximum(0.007 * y, 2e-5)
    profile = SANSProfile("corr", q, y + rng.normal(0, di), di, q * 0.002)
    a = fit_interaction_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        HARD_SPHERE_ID,
        "Hard sphere",
        {**truth.__dict__, "radius_nm": 8, "volume_fraction": 0.15},
        PDSPFitSettings(max_iterations=1400, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results["volume_fraction"] == pytest.approx(
        truth.volume_fraction, rel=0.12
    )
    assert a.results["radius_nm"] == pytest.approx(truth.radius_nm, rel=0.08)
    assert a.statistics["d_q_used"]
    files = write_interaction_reports(profile, tmp_path)
    assert (
        len(files) == 3 and "structure_factor" in files[1].read_text().splitlines()[0]
    )


def test_invalid_domains_rejected():
    q = np.array([0.01, 0.1])
    with pytest.raises(ValueError):
        hard_sphere_sq(q, 1, 0.7)
    with pytest.raises(ValueError):
        sticky_hard_sphere_sq(
            q, InteractionParameters(volume_fraction=0.3, stickiness=0.001)
        )
    with pytest.raises(ValueError):
        square_well_sq(q, InteractionParameters(volume_fraction=0.1))
    with pytest.raises(ValueError):
        screened_charge_sq(q, InteractionParameters(screening_length_nm=-1))


def test_radius_polydispersity_zero_is_monodisperse_and_normalised() -> None:
    from gui.interaction_media import polydisperse_sphere_form_factor

    q = np.geomspace(1e-4, 0.5, 300)
    mono = sphere_form_factor(q, np.array([80.0]))[:, 0]
    np.testing.assert_allclose(polydisperse_sphere_form_factor(q, 8.0, 0.0), mono, rtol=0, atol=0)
    poly = polydisperse_sphere_form_factor(q, 8.0, 0.15)
    assert poly[0] == pytest.approx(1.0, rel=1e-4)  # q_min > 0, so P is just below 1
    first_min = np.argmin(mono[(q > 0.04) & (q < 0.07)])
    assert poly[(q > 0.04) & (q < 0.07)][first_min] > 10 * mono[(q > 0.04) & (q < 0.07)][first_min]
    with pytest.raises(ValueError):
        coupled_intensity(q, HARD_SPHERE_ID, InteractionParameters(radius_polydispersity=0.7))


def test_radius_polydispersity_is_recovered_by_the_fit() -> None:
    rng = np.random.default_rng(5)
    q = np.geomspace(0.004, 0.3, 160)
    truth = InteractionParameters(radius_nm=7.0, volume_fraction=0.18, scale_cm1=40.0,
                                  background_cm1=0.02, radius_polydispersity=0.12)
    y, _ = coupled_intensity(q, HARD_SPHERE_ID, truth)
    dy = np.maximum(0.01 * y, 1e-3)
    profile = SANSProfile("pd", q, y + rng.normal(0, dy), dy, q * 0.0)
    a = fit_interaction_profiles(
        [profile], PDSPPreprocessingSettings(background_enabled=False), HARD_SPHERE_ID, "Hard sphere",
        {"radius_nm": 6.5, "volume_fraction": 0.15, "scale_cm1": 35.0, "background_cm1": 0.0,
         "radius_polydispersity": 0.05},
        PDSPFitSettings(max_iterations=2000, use_d_q=False, robust_loss="linear"),
    )[0]
    assert a.results["radius_polydispersity"] == pytest.approx(0.12, abs=0.02)
    assert a.results["radius_nm"] == pytest.approx(7.0, rel=0.03)
    assert "radius_polydispersity" in a.statistics["parameter_names"]
