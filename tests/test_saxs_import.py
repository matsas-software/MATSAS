from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from gui.io import parse_profile_metadata, read_profile_file, read_sas_profile_file, sas_profile_from_pasted_text
from gui.sas import IntensityScale, ScatteringTechnique


def test_reduced_saxs_ascii_import_with_metadata(tmp_path: Path) -> None:
    path = tmp_path / "sample.dat"
    path.write_text(
        "# technique: SAXS\n# intensity_scale: Relative\n# xray_energy_keV: 12.4\n"
        "# sample_thickness_mm: 1.5\n# transmission: 0.82\n# beamline: synthetic\n"
        "0.01 10 0.2 0.0001\n0.02 5 0.1 0.0002\n0.03 2 0.08 0.0003\n",
        encoding="utf-8",
    )
    profile = read_sas_profile_file(path, technique="SAXS")
    assert profile.technique is ScatteringTechnique.SAXS
    assert profile.intensity_scale is IntensityScale.RELATIVE
    assert profile.xray_energy_kev == pytest.approx(12.4)
    assert profile.sample_metadata["thickness_mm"] == pytest.approx(1.5)
    assert profile.acquisition_metadata["transmission"] == pytest.approx(0.82)
    assert profile.acquisition_metadata["beamline"] == "synthetic"
    np.testing.assert_allclose(profile.q, [0.01, 0.02, 0.03])


def test_probe_mismatch_is_rejected(tmp_path: Path) -> None:
    path = tmp_path / "mismatch.txt"
    path.write_text("# technique: SAXS\n0.01 1\n0.02 0.8\n0.03 0.6\n")
    with pytest.raises(ValueError, match="declares SAXS"):
        read_sas_profile_file(path, technique="SANS")


def test_missing_uncertainty_is_retained_as_nan_and_scale_is_explicit() -> None:
    profile = sas_profile_from_pasted_text(
        "0.01 1\n0.02 0.8\n0.03 0.5\n", "pasted", technique="SAXS"
    )
    assert profile.intensity_scale is IntensityScale.UNKNOWN
    assert np.all(np.isnan(profile.d_intensity))
    assert np.all(np.isnan(profile.d_q))


def test_legacy_reader_preserves_existing_sans_absolute_contract(tmp_path: Path) -> None:
    path = tmp_path / "legacy.csv"
    path.write_text("0.01,1,0.1,0.001\n0.02,0.8,0.1,0.001\n0.03,0.6,0.1,0.001\n")
    profile = read_profile_file(path)
    assert profile.technique is ScatteringTechnique.SANS
    assert profile.intensity_scale is IntensityScale.ABSOLUTE


def test_metadata_parser_normalises_keys() -> None:
    record = parse_profile_metadata("# X-ray Energy keV: 10.5\n! Reduction provenance = beamline pipeline\n")
    assert record["x_ray_energy_kev"] == "10.5"
    assert record["reduction_provenance"] == "beamline pipeline"
