from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from gui.analysis import analyze_profile
from gui.io import read_sas_profile_file
from gui.models import AnalysisSettings, SASProfile
from gui.pdsp import PDSPPreprocessingSettings, prepare_pdsp_data
from gui.reduced_data import CorrectionState, validate_reduced_profile


def _profile(**kwargs) -> SASProfile:
    q = np.geomspace(0.01, 0.3, 32)
    intensity = 150.0 / (1.0 + (q / 0.04) ** 4) + 0.02
    base = dict(
        name="reduced",
        q=q,
        intensity=intensity,
        d_intensity=np.full_like(q, 0.02),
        d_q=np.full_like(q, 0.0001),
        technique="SAXS",
        intensity_scale="Relative",
        sample_metadata={"thickness_mm": 1.0},
        acquisition_metadata={
            "transmission": 0.87,
            "empty_cell_subtraction": "applied_upstream",
            "solvent_background_subtraction": "not_applicable",
            "absolute_calibration": "not_applied",
            "reduction_provenance": "beamline 1-D pipeline",
        },
    )
    base.update(kwargs)
    return SASProfile(**base)


def test_saxs_reduced_metadata_is_normalized() -> None:
    validation = validate_reduced_profile(_profile())
    assert validation.valid
    assert not validation.errors
    assert validation.metadata["empty_cell_subtraction"] == CorrectionState.APPLIED_UPSTREAM.value
    assert validation.metadata["reduction_provenance"] == "beamline 1-D pipeline"


def test_absolute_scale_conflict_is_rejected() -> None:
    profile = _profile(intensity_scale="Absolute")
    validation = validate_reduced_profile(profile)
    assert not validation.valid
    with pytest.raises(ValueError, match="marked Absolute"):
        validation.require_valid()


def test_missing_saxs_reduction_metadata_warns_but_keeps_reduced_analysis_available() -> None:
    profile = _profile(sample_metadata={}, acquisition_metadata={})
    validation = validate_reduced_profile(profile)
    assert validation.valid
    assert any("thickness" in item for item in validation.warnings)
    assert any("transmission" in item for item in validation.warnings)
    result = analyze_profile(profile, AnalysisSettings(background_method="manual", manual_background=0.02))
    assert result.results["reduced_data_validation"] == "passed"
    assert result.results["matsas_preprocessing"].startswith("cut-off")


def test_raw_detector_state_is_outside_matsas_analysis_boundary() -> None:
    profile = _profile(reduction_state="raw_detector")
    with pytest.raises(ValueError, match="reduced one-dimensional"):
        analyze_profile(profile, AnalysisSettings(background_method="manual", manual_background=0.02))


def test_model_preprocessing_records_upstream_and_matsas_scopes() -> None:
    profile = _profile()
    prepared = prepare_pdsp_data(
        profile,
        PDSPPreprocessingSettings(background_enabled=False, smoothing_enabled=False),
    )
    assert prepared.details["reduced_data_validation"] == "passed"
    assert prepared.details["upstream_reduction_provenance"] == "beamline 1-D pipeline"
    assert "MATSAS" in prepared.details["processing_scope"]


def test_saxs_import_reads_reduction_correction_metadata(tmp_path: Path) -> None:
    path = tmp_path / "reduced.dat"
    path.write_text(
        "# technique: SAXS\n# intensity_scale: Relative\n# sample_thickness_mm: 1.2\n"
        "# transmission: 0.91\n# empty_cell_subtraction: applied_upstream\n"
        "# solvent_background_subtraction: not_applicable\n# absolute_calibration: not_applied\n"
        "# reduction_provenance: beamline-integrated 1-D\n"
        "0.01 4 0.1 0.0001\n0.02 2 0.08 0.0001\n0.03 1 0.05 0.0001\n",
        encoding="utf-8",
    )
    profile = read_sas_profile_file(path, technique="SAXS")
    assert profile.acquisition_metadata["empty_cell_subtraction"] == "applied_upstream"
    assert profile.acquisition_metadata["absolute_calibration"] == "not_applied"
    assert validate_reduced_profile(profile).valid


def test_invalid_thickness_and_transmission_are_rejected() -> None:
    profile = _profile(sample_metadata={"thickness_mm": -1}, acquisition_metadata={"transmission": 1.2})
    validation = validate_reduced_profile(profile)
    assert not validation.valid
    assert len(validation.errors) == 2
