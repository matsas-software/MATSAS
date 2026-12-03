from __future__ import annotations

import math

import numpy as np
import pytest

from gui.layered_fit import (
    fit_layered_profiles,
    fit_swelling_series,
    write_layered_reports,
)
from gui.layered_media import (
    CAILLE_ID,
    FINITE_STACK_ID,
    PARACRYSTAL_ID,
    LayeredParameters,
    caille_factor,
    finite_coherent_factor,
    finite_stack_factor,
    lamella_intensity,
    layered_intensity,
    layered_warnings,
    select_layer_count,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings


def test_single_lamella_matches_published_formula_and_low_q_scaling():
    q = np.geomspace(1e-4, 0.3, 180)
    t = 35.0
    drho = -2.4
    scale = 0.12
    y = lamella_intensity(q, t / 10, drho, scale)
    x = q * t
    ref = (
        scale
        * 1e-4
        * 2
        * math.pi
        * (4 * drho**2 * np.sin(x / 2) ** 2 / q**2)
        / (q**2 * t)
    )
    np.testing.assert_allclose(y, ref, rtol=2e-13, atol=1e-13)
    ylow = lamella_intensity(np.array([1e-5, 2e-5]), t / 10, drho, scale)
    assert ylow[0] / ylow[1] == pytest.approx(4, rel=2e-7)
    with pytest.raises(ValueError):
        lamella_intensity(np.array([0.0]), 3, 2, 0.1)


def test_finite_zero_disorder_peak_positions_and_one_layer_reduction():
    spacing = 8.0
    q1 = 2 * math.pi / (10 * spacing)
    q = np.array([q1, 2 * q1, 3 * q1])
    sf = finite_coherent_factor(q, spacing, 12, 0)
    assert np.all(sf > 10.5)
    np.testing.assert_allclose(
        finite_coherent_factor(np.geomspace(0.001, 0.3, 20), spacing, 1, 0), 1
    )
    p = LayeredParameters(3, 5, 1, 0, 0.05, 4, 6, 0.1, 0)
    y, _ = layered_intensity(np.geomspace(0.001, 0.3, 80), FINITE_STACK_ID, p)
    single = lamella_intensity(np.geomspace(0.001, 0.3, 80), 3, -2, 0.1)
    np.testing.assert_allclose(y, single)


def test_paracrystal_matches_independent_pair_sum_and_differs_from_coherent_disorder():
    q = np.geomspace(0.002, 0.25, 100)
    d = 9.0
    n = 17
    cv = 0.08
    sf = finite_stack_factor(q, d, n, cv)
    k = np.arange(1, n)
    ref = 1 + 2 * np.sum(
        (1 - k / n)[None, :]
        * np.cos(q[:, None] * (10 * d) * k[None, :])
        * np.exp(-0.5 * (q[:, None] * (10 * d) * cv) ** 2 * k[None, :]),
        axis=1,
    )
    np.testing.assert_allclose(sf, ref, rtol=2e-14)
    coherent = finite_coherent_factor(q, d, n, cv)
    assert np.max(np.abs(coherent - sf)) > 1e-3


def test_caille_matches_published_sum_and_validity_boundary():
    q = np.geomspace(0.002, 0.25, 120)
    d = 8.0
    n = 15
    eta = 0.15
    sf = caille_factor(q, d, n, eta)
    k = np.arange(1, n)
    alpha = eta / (4 * math.pi**2) * (np.log(math.pi * k) + 0.5772156649015329)
    ref = 1 + 2 * np.sum(
        (1 - k / n)[None, :]
        * np.cos(q[:, None] * (10 * d) * k[None, :])
        * np.exp(-((q[:, None] * (10 * d)) ** 2) * alpha[None, :]),
        axis=1,
    )
    np.testing.assert_allclose(sf, ref, rtol=2e-14)
    with pytest.raises(ValueError):
        caille_factor(q, d, n, 0.81)


def test_noisy_aperture_recovery_dq_count_scan_and_warnings():
    rng = np.random.default_rng(51)
    q = np.geomspace(0.003, 0.35, 220)
    truth = LayeredParameters(3.2, 5.8, 9, 0.025, 0.05, 4, 6, 0.08, 0.002)
    y, _ = layered_intensity(q, FINITE_STACK_ID, truth)
    di = np.maximum(0.006 * y, 1e-5)
    profile = SANSProfile("slit", q, y + rng.normal(0, di), di, q * 0.003)
    initial = {**truth.__dict__, "thickness_nm": 3.0, "gap_nm": 5.4}
    a = fit_layered_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        FINITE_STACK_ID,
        "Finite stack",
        initial,
        PDSPFitSettings(max_iterations=1400, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results["gap_nm"] == pytest.approx(truth.gap_nm, rel=0.08)
    assert a.statistics["d_q_used"]
    chosen, scores = select_layer_count(q, y, di, truth, FINITE_STACK_ID, range(6, 13))
    assert chosen == truth.n_layers and len(scores) == 7
    assert layered_warnings(
        np.geomspace(0.06, 0.09, 20),
        CAILLE_ID,
        LayeredParameters(3, 5, 10, 0.02, 0.7, 4, 6, 0.1, 0),
    )


def test_global_swelling_series_shared_wall_and_state_apertures():
    q = np.geomspace(0.004, 0.3, 160)
    rng = np.random.default_rng(52)
    profiles = []
    for i, gap in enumerate((4.0, 5.5, 7.0)):
        p = LayeredParameters(3.0, gap, 10, 0.02, 0.05, 4, 6, 0.08, 0.001)
        y, _ = layered_intensity(q, FINITE_STACK_ID, p)
        di = np.maximum(0.005 * y, 1e-5)
        profiles.append(SANSProfile(f"s{i}", q, y + rng.normal(0, di), di, q * 0.002))
    initial = {
        "thickness_nm": 2.8,
        "gap_nm": 5.0,
        "n_layers": 10,
        "disorder": 0.02,
        "layer_sld_1e6_a2": 4,
        "gap_sld_1e6_a2": 6,
        "scale": 0.08,
        "background_cm1": 0.001,
    }
    out = fit_swelling_series(
        profiles,
        PDSPPreprocessingSettings(background_enabled=False),
        "Swelling",
        initial,
        PDSPFitSettings(max_iterations=1200, use_d_q=True, robust_loss="linear"),
    )
    links = [a.settings["global_series_link"] for a in out]
    assert len(out) == 3
    assert all(
        x["shared_wall_thickness_nm"]
        == pytest.approx(links[0]["shared_wall_thickness_nm"])
        for x in links
    )
    assert (
        links[0]["state_specific_aperture_nm"][0]
        < links[0]["state_specific_aperture_nm"][-1]
    )


def test_report_and_invalid_domains(tmp_path):
    q = np.geomspace(0.003, 0.25, 100)
    p = LayeredParameters(3, 5, 8, 0.03, 0.05, 4, 6, 0.08, 0.001)
    y, _ = layered_intensity(q, PARACRYSTAL_ID, p)
    profile = SANSProfile("clay", q, y, np.maximum(0.01 * y, 1e-5), q * 0.003)
    fit_layered_profiles(
        [profile],
        PDSPPreprocessingSettings(background_enabled=False),
        PARACRYSTAL_ID,
        "Paracrystal",
        {**p.__dict__},
        PDSPFitSettings(max_iterations=500, use_d_q=True, robust_loss="linear"),
    )
    files = write_layered_reports(profile, tmp_path)
    assert len(files) == 3 and "Pore aperture" in files[0].read_text()
    with pytest.raises(ValueError):
        layered_intensity(
            q, CAILLE_ID, LayeredParameters(3, 5, 10, 0.1, 0.9, 4, 6, 0.1, 0)
        )
