from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from gui.gui import _write_complete_gui_export
from gui.models import FitResult, ProfileAnalysis, SASProfile
from gui.report_schema import REPORT_TITLE, canonical_summary_key, sas_report_metadata
from gui.reports import summary_items, write_profile_reports


def _analysed(technique: str, scale: str = "Absolute") -> SASProfile:
    q = np.array([0.01, 0.02, 0.03], dtype=float)
    profile = SASProfile(
        f"{technique.lower()}-report",
        q,
        np.array([10.0, 5.0, 2.5]),
        np.array([0.1, 0.1, 0.1]),
        q * 0.01,
        technique=technique,
        intensity_scale=scale,
        wavelength_a=5.0 if technique == "SANS" else 1.0,
        xray_energy_kev=None if technique == "SANS" else 12.4,
        source_provenance="reduced instrument profile",
        acquisition_metadata={"reduction_provenance": "qualified 1-D reduction"},
    )
    fit = FitResult(False, "not fitted")
    profile.analysis = ProfileAnalysis(
        background=0.1,
        corrected_intensity=profile.intensity - 0.1,
        q_guinier=1e-13,
        q_measured=2e-13,
        q_porod=1e-13,
        q_total=4e-13,
        guinier_fit=fit,
        fractal_fit=fit,
        porod_fit=fit,
        results={"matsas_preprocessing": "background subtraction"},
        background_corrected_intensity=profile.intensity - 0.1,
        analysed_uncertainty=profile.d_intensity,
    )
    return profile


def test_report_schema_is_probe_specific_and_neutral() -> None:
    sans = sas_report_metadata(_analysed("SANS"), "invariant")
    saxs = sas_report_metadata(_analysed("SAXS"), "invariant")
    assert sans["report_title"] == REPORT_TITLE
    assert sans["contrast_definition"] == "neutron coherent scattering-length density"
    assert "xray_energy_keV" not in sans
    assert "neutron" not in saxs["contrast_definition"].lower()
    assert saxs["xray_energy_keV"] == 12.4
    assert canonical_summary_key("invariant_measured_SANS_A-4") == "invariant_measured_A-4"


def test_new_invariant_reports_use_probe_clean_terminology(tmp_path: Path) -> None:
    sans_txt, _ = write_profile_reports(_analysed("SANS"), tmp_path / "sans")
    saxs_txt, _ = write_profile_reports(_analysed("SAXS"), tmp_path / "saxs")
    sans_text = sans_txt.read_text(encoding="utf-8")
    saxs_text = saxs_txt.read_text(encoding="utf-8")
    assert sans_text.startswith(REPORT_TITLE)
    assert saxs_text.startswith(REPORT_TITLE)
    assert "invariant_measured_A-4" in sans_text
    assert "invariant_measured_SANS_A-4" not in sans_text
    assert "X-ray" not in sans_text
    assert "neutron" not in saxs_text.lower()
    assert "X-ray scattering-length density" in saxs_text


def test_complete_export_records_schema_and_relative_units(tmp_path: Path) -> None:
    profile = _analysed("SAXS", "Relative")
    created = _write_complete_gui_export(profile, tmp_path, model=False)
    measured = next(path for path in created if path.name.endswith("complete_measured_data.csv"))
    payload_path = next(path for path in created if path.name.endswith("complete_results.json"))
    header = measured.read_text(encoding="utf-8").splitlines()[0]
    assert header == "Q_A-1,I_relative,dI_relative,dQ_A-1"
    payload = json.loads(payload_path.read_text(encoding="utf-8"))
    assert payload["report_schema"]["scattering_technique"] == "SAXS"
    assert payload["report_schema"]["intensity_units"] == "relative/arbitrary units"
    assert payload["report_schema"]["absolute_scale_status"] == "not verified"


def test_summary_items_are_technique_neutral() -> None:
    items = dict(summary_items(_analysed("SAXS")))
    assert "invariant_measured_A-4" in items
    assert "invariant_measured_SANS_A-4" not in items
    assert items["scattering_technique"] == "SAXS"
    assert items["contrast_definition"].startswith("X-ray")
