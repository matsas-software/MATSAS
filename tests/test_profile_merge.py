from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from gui.models import SASProfile
from gui.profile_merge import (
    CUT_MIDPOINT,
    FIT_MULTIPLICATIVE,
    KEEP_SCALES,
    MANUAL_FACTOR,
    WEIGHTED_BLEND,
    allowed_instrument_modes,
    export_merged_profile,
    merge_profiles,
)
from gui.sas import IntensityScale


def _profile(name: str, q: np.ndarray, intensity: np.ndarray, *, probe: str = "SANS", scale: str = "Absolute") -> SASProfile:
    sigma = np.maximum(np.abs(intensity) * 0.02, 1e-9)
    return SASProfile(
        name=name,
        q=q,
        intensity=intensity,
        d_intensity=sigma,
        d_q=np.full_like(q, np.nan),
        technique=probe,
        intensity_scale=scale,
        pressure_mpa=10.0,
        temperature_c=25.0,
    )


def test_sans_usans_merge_recovers_overlap_scale_and_q_extent() -> None:
    truth = lambda q: 2.0e-5 * q ** -2.2 + 0.015
    q_low = np.geomspace(1e-5, 4e-3, 90)
    q_high = np.geomspace(1e-3, 0.25, 120)
    low = _profile("sample_USANS", q_low, truth(q_low))
    high = _profile("sample_SANS", q_high, truth(q_high) / 1.15)
    result = merge_profiles(
        low,
        high,
        output_name="sample_merged",
        reference="A",
        scaling_method=FIT_MULTIPLICATIVE,
        overlap_method=WEIGHTED_BLEND,
        mode_a="USANS",
        mode_b="SANS",
    )
    assert result.diagnostics.scale_b == pytest.approx(1.15, rel=5e-3)
    assert result.profile.q[0] == pytest.approx(q_low[0])
    assert result.profile.q[-1] == pytest.approx(q_high[-1])
    assert np.all(np.diff(result.profile.q) > 0)
    assert result.profile.intensity_scale is IntensityScale.ABSOLUTE
    assert result.profile.reduction_state == "merged_reduced_1d"
    assert result.profile.acquisition_metadata["merge"]["mode_a"] == "USANS"


def test_saxs_usaxs_modes_and_manual_cut_merge() -> None:
    truth = lambda q: 0.08 * q ** -1.5 + 0.02
    a = _profile("sample_USAXS", np.geomspace(2e-5, 8e-3, 70), truth(np.geomspace(2e-5, 8e-3, 70)), probe="SAXS")
    q_b = np.geomspace(2e-3, 0.5, 100)
    b = _profile("sample_SAXS", q_b, truth(q_b), probe="SAXS")
    result = merge_profiles(
        a,
        b,
        output_name="saxs_merged",
        reference="B",
        scaling_method=KEEP_SCALES,
        overlap_method=CUT_MIDPOINT,
        mode_a="USAXS",
        mode_b="SAXS",
    )
    assert allowed_instrument_modes("SAXS") == ("SAXS", "WSAXS", "USAXS")
    assert result.profile.technique.value == "SAXS"
    assert result.diagnostics.transition_q is not None


def test_merge_rejects_cross_probe_no_overlap_and_mismatched_sample_state() -> None:
    q1 = np.geomspace(1e-4, 1e-2, 20)
    q2 = np.geomspace(5e-3, 0.2, 20)
    a = _profile("a", q1, np.ones_like(q1), probe="SANS")
    b = _profile("b", q2, np.ones_like(q2), probe="SAXS")
    with pytest.raises(ValueError, match="same scattering technique"):
        merge_profiles(a, b, output_name="bad")

    b2 = _profile("b2", np.geomspace(0.02, 0.2, 20), np.ones(20), probe="SANS")
    with pytest.raises(ValueError, match="overlapping q"):
        merge_profiles(a, b2, output_name="bad", mode_a="USANS", mode_b="SANS")

    b3 = _profile("b3", q2, np.ones_like(q2), probe="SANS")
    b3.temperature_c = 30.0
    with pytest.raises(ValueError, match="temperature"):
        merge_profiles(a, b3, output_name="bad", mode_a="USANS", mode_b="SANS")


def test_manual_factor_and_export_preserve_merge_provenance(tmp_path: Path) -> None:
    q1 = np.geomspace(1e-4, 1e-2, 30)
    q2 = np.geomspace(5e-3, 0.2, 35)
    a = _profile("vsans", q1, 2.0 * np.ones_like(q1), scale="Relative")
    b = _profile("sans", q2, np.ones_like(q2), scale="Relative")
    result = merge_profiles(
        a,
        b,
        output_name="merged",
        reference="A",
        scaling_method=MANUAL_FACTOR,
        manual_factor=2.0,
        overlap_method=WEIGHTED_BLEND,
        mode_a="VSANS",
        mode_b="SANS",
    )
    assert result.diagnostics.scale_b == pytest.approx(2.0)
    assert result.profile.intensity_scale is IntensityScale.RELATIVE
    path = export_merged_profile(result.profile, tmp_path / "merged.txt")
    text = path.read_text(encoding="utf-8")
    assert "# merge_profile_a: vsans" in text
    assert "# merge_mode_a: VSANS" in text
    assert "# Q_A-1" in text


def test_export_merged_profile_supports_csv_ascii_and_xlsx(tmp_path: Path) -> None:
    q1 = np.geomspace(1e-4, 1e-2, 30)
    q2 = np.geomspace(5e-3, 0.2, 35)
    a = _profile("vsans", q1, 2.0 * np.ones_like(q1), scale="Relative")
    b = _profile("sans", q2, np.ones_like(q2), scale="Relative")
    result = merge_profiles(
        a,
        b,
        output_name="merged",
        reference="A",
        scaling_method=MANUAL_FACTOR,
        manual_factor=2.0,
        overlap_method=WEIGHTED_BLEND,
        mode_a="VSANS",
        mode_b="SANS",
    )

    csv_path = export_merged_profile(result.profile, tmp_path / "merged.csv")
    csv_text = csv_path.read_text(encoding="utf-8")
    assert "# merge_mode_a: VSANS" in csv_text
    assert "Q_A-1,I,dI,dQ_A-1" in csv_text

    ascii_path = export_merged_profile(result.profile, tmp_path / "merged.asc")
    assert "# Q_A-1\tI\tdI\tdQ_A-1" in ascii_path.read_text(encoding="utf-8")

    xlsx_path = export_merged_profile(result.profile, tmp_path / "merged.xlsx")
    import pandas as pd

    profile_frame = pd.read_excel(xlsx_path, sheet_name="Profile")
    metadata_frame = pd.read_excel(xlsx_path, sheet_name="Metadata")
    assert list(profile_frame.columns) == ["Q_A-1", "I", "dI", "dQ_A-1"]
    assert "merge_mode_a" in set(metadata_frame["key"])
