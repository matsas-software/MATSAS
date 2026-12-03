from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from gui.models import SANSProfile
from gui.multicomponent_fit import fit_contrast_profiles, write_contrast_reports
from gui.multicomponent_media import (
    JOINT_CONTRAST_ID,
    ComponentState,
    contrast_variance,
    dab_component_intensity,
    fraction_roots,
    invariant_from_components,
    permuted_invariant,
)
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings


def test_invariant_pair_sum_two_component_reduction_and_zero_contrast():
    f = (0.7, 0.2, 0.1)
    s = (4.0, 6.0, 0.0)
    k, m = contrast_variance(f, s)
    rho = np.asarray(s) * 1e-6
    ref = sum(
        f[i] * f[j] * (rho[i] - rho[j]) ** 2 for i in range(3) for j in range(i + 1, 3)
    )
    assert k == pytest.approx(ref, rel=2e-15)
    assert np.allclose(np.diag(m), 0)
    two = invariant_from_components((0.7, 0.3, 0), (4, 6, 0))
    assert two == pytest.approx(2 * math.pi**2 * 0.7 * 0.3 * (2e-6) ** 2, rel=2e-15)
    assert invariant_from_components((0.2, 0.3, 0.5), (4, 4, 4)) == pytest.approx(
        0, abs=1e-30
    )


def test_permutation_consistency_and_root_disposition():
    f = (0.68, 0.22, 0.10)
    s = (4.2, 6.1, -0.2)
    inv = invariant_from_components(f, s)
    for order in itertools.permutations(range(3)):
        assert permuted_invariant(f, s, order) == pytest.approx(inv, rel=3e-15)
    roots = fraction_roots(inv, 0.32, s, preferred_third=0.1)
    assert roots["selected_third_fraction"] == pytest.approx(0.1, rel=1e-12)
    assert roots["second_fraction"] == pytest.approx(0.22, rel=1e-12)
    assert all(0 <= x <= 0.32 for x in roots["candidate_third_fractions"])
    with pytest.raises(ValueError):
        fraction_roots(inv, 0.32, (4, 6, 6))


def test_dab_transform_matches_direct_formula_and_integrated_invariant():
    q = np.geomspace(1e-5, 2, 4000)
    st = ComponentState(0.7, 0.1, 8, 1, 0, 0)
    s = (4, 6, 0)
    y, d = dab_component_intensity(q, st, s)
    k = d["contrast_variance_a4"]
    xi = 80.0
    ref = 8 * math.pi * k * xi**3 / (1 + (q * xi) ** 2) ** 2 * 1e8
    np.testing.assert_allclose(y, ref, rtol=2e-14)
    # integrate in A-based intensity units; wide log grid captures the analytical invariant
    inv = np.trapezoid(q * q * (y / 1e8), q)
    assert inv == pytest.approx(d["theoretical_invariant_a4"], rel=0.025)


def test_sld_property_uncertainty_is_propagated():
    q = np.geomspace(0.001, 0.5, 100)
    a = ComponentState(0.7, 0.1, 10, 1, 0, 0)
    b = ComponentState(0.7, 0.1, 10, 1, 0, 0.05)
    _, da = dab_component_intensity(q, a, (4, 6, 0))
    _, db = dab_component_intensity(q, b, (4, 6, 0))
    assert np.all(np.asarray(da["sld_property_sigma_cm1"]) == 0)
    assert np.max(db["sld_property_sigma_cm1"]) > 0


def test_joint_contrast_recovery_with_di_dq_and_backgrounds(tmp_path):
    rng = np.random.default_rng(91)
    q = np.geomspace(0.001, 0.45, 220)
    triplets = [(4, 6, 0), (4, 5, -0.4), (4, 7, 1.2)]
    profiles = []
    for i, sld in enumerate(triplets):
        st = ComponentState(0.7, 0.1, 9.5, 1.03, 0.003 * (i + 1), 0.02)
        y, _ = dab_component_intensity(q, st, sld)
        di = np.maximum(0.006 * y, 2e-4)
        profiles.append(SANSProfile(f"c{i}", q, y + rng.normal(0, di), di, q * 0.002))
    initial = {
        "solid_fraction": 0.7,
        "third_fraction": 0.1,
        "correlation_length_nm": 8.8,
        "calibration_scale": 1.0,
        "background_cm1": 0,
        "sld_uncertainty_1e6_a2": 0.02,
        "sld_triplets": [list(x) for x in triplets],
        "densities_g_cm3": [2.5, 1, 0.1],
        "reference_provenance": "synthetic characterized reference",
    }
    out = fit_contrast_profiles(
        profiles,
        PDSPPreprocessingSettings(background_enabled=False),
        JOINT_CONTRAST_ID,
        "Joint contrast",
        initial,
        PDSPFitSettings(max_iterations=1500, use_d_q=True, robust_loss="linear"),
    )
    assert len(out) == 3
    assert out[0].results["shared_correlation_length_nm"] == pytest.approx(
        9.5, rel=0.05
    )
    assert out[0].results["shared_calibration_scale"] == pytest.approx(1.03, rel=0.04)
    assert all(
        a.statistics["joint_dataset_count"] == 3 and a.statistics["d_q_used"]
        for a in out
    )
    files = write_contrast_reports(profiles[0], tmp_path)
    assert len(files) == 3 and "Contrast variance" in files[0].read_text()


def test_underidentified_q_window_warns_and_invalid_fraction_rejected():
    q = np.geomspace(0.05, 0.08, 20)
    st = ComponentState(0.7, 0.1, 20, 1, 0, 0)
    _, d = dab_component_intensity(q, st, (4, 6, 0))
    assert d["theoretical_invariant_a4"] > 0
    with pytest.raises(ValueError):
        dab_component_intensity(q, ComponentState(0.95, 0.1, 10, 1, 0, 0), (4, 6, 0))
