from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.special import erf

from gui.hierarchical_fit import fit_hierarchical_profiles, write_hierarchical_reports
from gui.hierarchical_media import (
    BROAD_PEAK_ID,
    TEUBNER_STREY_ID,
    UNIFIED_ID,
    BroadPeakParameters,
    TeubnerStreyParameters,
    UnifiedLevel,
    broad_peak_intensity,
    hierarchy_warnings,
    teubner_strey_intensity,
    teubner_strey_metrics,
    unified_intensity,
)
from gui.models import SANSProfile
from gui.pdsp import PDSPFitSettings, PDSPPreprocessingSettings


def test_unified_matches_independent_beaucage_formula_and_reductions():
    q = np.r_[0.0, np.geomspace(1e-4, 0.4, 250)]
    levels = (UnifiedLevel(80, 2.2, 1.5, 1e-4), UnifiedLevel(12, 2.7, 0.4, 4e-5))
    y, terms = unified_intensity(q, levels, 0.01)
    ref = np.full_like(q, 0.01)
    for i, L in enumerate(levels):
        rg = 10 * L.rg_nm
        nxt = 10 * levels[i + 1].rg_nm if i + 1 < len(levels) else 0.0
        e = erf(q * rg / math.sqrt(6))
        inv = np.zeros_like(q)
        pos = q > 0
        inv[pos] = e[pos] ** 3 / q[pos]
        ref += (
            L.guinier_cm1 * np.exp(-((q * rg) ** 2) / 3)
            + L.power_scale * np.exp(-((q * nxt) ** 2) / 3) * inv**L.power
        )
    np.testing.assert_allclose(y, ref, rtol=2e-13, atol=1e-14)
    assert len(terms) == 2
    single, _ = unified_intensity(q, (levels[0],), 0.01)
    removed, _ = unified_intensity(
        q, (UnifiedLevel(levels[0].rg_nm, levels[0].power, 0, 0),), 0.01
    )
    assert np.allclose(removed, 0.01)
    assert np.all(single >= 0.01)
    with pytest.raises(ValueError):
        unified_intensity(
            q, (UnifiedLevel(10, 2, 1, 1e-4), UnifiedLevel(20, 2, 1, 1e-4)), 0
        )


def test_teubner_strey_matches_coefficients_and_peak_metrics():
    p = TeubnerStreyParameters(30, 8, 2, 0.01)
    q = np.geomspace(1e-4, 0.4, 300)
    y = teubner_strey_intensity(q, p)
    d = 300
    xi = 80
    r = 2 * math.pi * xi / d
    a = (1 + r * r) ** 2
    c1 = 2 * xi * xi * (1 - r * r)
    c2 = xi**4
    ref = 2 * a / (a + c1 * q * q + c2 * q**4) + 0.01
    np.testing.assert_allclose(y, ref, rtol=1e-14)
    m = teubner_strey_metrics(p)
    assert m["peak_q_a_inv"] == pytest.approx(math.sqrt(-c1 / (2 * c2)))
    with pytest.raises(ValueError):
        teubner_strey_intensity(q, TeubnerStreyParameters(100, 2, 1, 0))


def test_broad_peak_matches_restricted_reference_and_limits():
    p = BroadPeakParameters(0.06, 12, 1.5, 2e-7, 0.02)
    q = np.geomspace(1e-3, 0.4, 250)
    y = broad_peak_intensity(q, p)
    ref = 1.5 / (1 + (np.abs(q - 0.06) * 120) ** 2) + 2e-7 / q**4 + 0.02
    np.testing.assert_allclose(y, ref, rtol=1e-14)
    assert np.all(y >= 0.02)
    y0 = broad_peak_intensity(np.array([0.0]), p)
    assert np.isfinite(y0[0])


@pytest.mark.parametrize(
    "model_id,initial,truth,key,rel",
    [
        (
            TEUBNER_STREY_ID,
            {
                "periodicity_nm": 28,
                "correlation_length_nm": 7,
                "amplitude_cm1": 1.7,
                "background_cm1": 0,
            },
            {
                "periodicity_nm": 32,
                "correlation_length_nm": 9,
                "amplitude_cm1": 2,
                "background_cm1": 0.01,
            },
            "periodicity_nm",
            0.06,
        ),
        (
            BROAD_PEAK_ID,
            {
                "peak_q_a_inv": 0.045,
                "correlation_length_nm": 8,
                "peak_scale_cm1": 1.6,
                "porod_scale": 1e-7,
                "background_cm1": 0,
            },
            {
                "peak_q_a_inv": 0.052,
                "correlation_length_nm": 11,
                "peak_scale_cm1": 2,
                "porod_scale": 2e-7,
                "background_cm1": 0.005,
            },
            "peak_q_a_inv",
            0.05,
        ),
    ],
)
def test_peak_models_noisy_recovery(model_id, initial, truth, key, rel):
    rng = np.random.default_rng(31)
    q = np.geomspace(1e-3, 0.3, 180)
    y = (
        teubner_strey_intensity(q, TeubnerStreyParameters(**truth))
        if model_id == TEUBNER_STREY_ID
        else broad_peak_intensity(q, BroadPeakParameters(**truth))
    )
    di = np.maximum(0.008 * y, 1e-5)
    p = SANSProfile("peak", q, y + rng.normal(0, di), di, q * 0.006)
    a = fit_hierarchical_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        model_id,
        "Peak",
        initial,
        PDSPFitSettings(max_iterations=1300, use_d_q=True, robust_loss="linear"),
    )[0]
    assert a.results[key] == pytest.approx(truth[key], rel=rel)
    assert a.statistics["d_q_used"]
    assert np.isfinite(a.statistics["aicc"])


def test_unified_one_two_three_level_recovery_and_complexity_evidence():
    rng = np.random.default_rng(32)
    q = np.geomspace(2e-4, 0.45, 220)
    for count, levels in [
        (1, (UnifiedLevel(40, 2.1, 1.4, 8e-5),)),
        (2, (UnifiedLevel(80, 2.0, 1.2, 8e-5), UnifiedLevel(10, 2.6, 0.45, 2e-5))),
        (
            3,
            (
                UnifiedLevel(120, 2.0, 1.1, 7e-5),
                UnifiedLevel(20, 2.4, 0.4, 2e-5),
                UnifiedLevel(3, 3.0, 0.15, 5e-6),
            ),
        ),
    ]:
        y, _ = unified_intensity(q, levels, 0.002)
        di = np.maximum(0.006 * y, 2e-5)
        p = SANSProfile(f"u{count}", q, y + rng.normal(0, di), di, q * 0.004)
        init = {"level_count": count, "background_cm1": 0}
        for i, L in enumerate(levels, 1):
            init.update(
                {
                    f"rg{i}_nm": L.rg_nm * 0.95,
                    f"power{i}": L.power * 0.98,
                    f"guinier{i}_cm1": L.guinier_cm1 * 0.95,
                    f"power_scale{i}": L.power_scale * 0.95,
                }
            )
        a = fit_hierarchical_profiles(
            [p],
            PDSPPreprocessingSettings(background_enabled=False),
            UNIFIED_ID,
            "Unified",
            init,
            PDSPFitSettings(max_iterations=1800, use_d_q=True, robust_loss="linear"),
        )[0]
        assert a.results["level_count"] == count
        assert len(a.results["level_components"]) == count
        assert len(a.statistics["level_removal_delta_chi_square"]) == count
        assert all(
            a.results[f"rg{i}_nm"] > a.results[f"rg{i+1}_nm"] for i in range(1, count)
        )


def test_support_warning_and_report(tmp_path):
    assert hierarchy_warnings(
        UNIFIED_ID,
        np.geomspace(0.01, 0.03, 20),
        {"level_count": 2, "rg1_nm": 10, "rg2_nm": 8},
    )
    q = np.geomspace(1e-3, 0.25, 100)
    t = TeubnerStreyParameters(30, 8, 1.5, 0.01)
    y = teubner_strey_intensity(q, t)
    p = SANSProfile("ts", q, y, np.maximum(0.01 * y, 1e-4), q * 0.01)
    fit_hierarchical_profiles(
        [p],
        PDSPPreprocessingSettings(background_enabled=False),
        TEUBNER_STREY_ID,
        "TS",
        {
            "periodicity_nm": 29,
            "correlation_length_nm": 7.5,
            "amplitude_cm1": 1.4,
            "background_cm1": 0,
        },
        PDSPFitSettings(max_iterations=900, use_d_q=True, robust_loss="linear"),
    )
    files = write_hierarchical_reports(p, tmp_path)
    assert len(files) == 3
    text = files[0].read_text()
    assert "AICc:" in text and "phenomenological" in text
