from __future__ import annotations

from pathlib import Path

import numpy as np

from gui.models import FitResult, ProfileAnalysis, SANSProfile
from gui.reports import write_profile_reports


def test_report_files_are_created(tmp_path: Path) -> None:
    profile = SANSProfile(
        name="sample one",
        q=np.array([0.01, 0.02, 0.03]),
        intensity=np.array([10.0, 5.0, 2.5]),
        d_intensity=np.array([0.1, 0.1, 0.1]),
        d_q=np.array([0.001, 0.001, 0.001]),
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
    )
    fit = FitResult(False, "not fitted")
    profile.analysis = ProfileAnalysis(
        background=0.5,
        corrected_intensity=profile.intensity - 0.5,
        q_guinier=1e-13,
        q_measured=2e-13,
        q_porod=1e-13,
        q_total=4e-13,
        guinier_fit=fit,
        fractal_fit=fit,
        porod_fit=fit,
        results={"phase1_volume_fraction": 0.8, "phase2_volume_fraction": 0.2},
    )
    txt, csv = write_profile_reports(profile, tmp_path)
    assert txt.exists()
    assert csv.exists()
    contents = txt.read_text(encoding="utf-8")
    assert "phase2_volume_fraction" in contents
    assert "invariant_total_uncertainty_A-4" in contents
    assert "guinier_fit_success" in contents


def test_profile_csv_data_header_is_immediately_above_data(tmp_path: Path) -> None:
    profile = SANSProfile(
        name="header test",
        q=np.array([0.01, 0.02, 0.03]),
        intensity=np.array([10.0, 5.0, 2.5]),
        d_intensity=np.array([0.1, 0.1, 0.1]),
        d_q=np.array([0.001, 0.001, 0.001]),
        sld1_1e6_a2=4.17,
        sld2_1e6_a2=0.0,
    )
    fit = FitResult(False, "not fitted")
    profile.analysis = ProfileAnalysis(
        background=0.5,
        corrected_intensity=profile.intensity - 0.5,
        q_guinier=1e-13,
        q_measured=2e-13,
        q_porod=1e-13,
        q_total=4e-13,
        guinier_fit=fit,
        fractal_fit=fit,
        porod_fit=fit,
        background_corrected_intensity=profile.intensity - 0.5,
        analysed_uncertainty=profile.d_intensity,
    )
    _txt, csv_path = write_profile_reports(profile, tmp_path)
    lines = csv_path.read_text(encoding="utf-8").splitlines()
    header_index = next(i for i, line in enumerate(lines) if line.startswith("Q_A-1,"))
    assert lines[header_index + 1].startswith("0.01,")
