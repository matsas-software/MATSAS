from __future__ import annotations

from typing import Any

from .models import SASProfile
from .sas import IntensityScale, ScatteringTechnique

REPORT_SCHEMA_VERSION = 2
SOFTWARE_RELEASE = "3.16.0"
REPORT_TITLE = "MATSAS Small-Angle Scattering Analysis Report"

_LEGACY_SUMMARY_ALIASES = {
    "invariant_measured_SANS_A-4": "invariant_measured_A-4",
    "SLD_phase1_1e-6_A-2": "SLD_component1_1e-6_A-2",
    "SLD_phase2_1e-6_A-2": "SLD_component2_1e-6_A-2",
    "SLD_phase3_1e-6_A-2": "SLD_component3_1e-6_A-2",
}


def canonical_summary_key(key: str) -> str:
    return _LEGACY_SUMMARY_ALIASES.get(str(key), str(key))


def legacy_summary_aliases() -> dict[str, str]:
    return dict(_LEGACY_SUMMARY_ALIASES)


def _intensity_units(profile: SASProfile) -> str:
    if profile.intensity_scale is IntensityScale.ABSOLUTE:
        return "cm^-1"
    if profile.intensity_scale is IntensityScale.RELATIVE:
        return "relative/arbitrary units"
    return "unverified"


def _contrast_definition(profile: SASProfile) -> str:
    if profile.technique is ScatteringTechnique.SANS:
        return "neutron coherent scattering-length density"
    return "X-ray scattering-length density derived from electron density or supplied directly"


def _radiation(profile: SASProfile) -> str:
    return "neutron" if profile.technique is ScatteringTechnique.SANS else "X-ray"


def _analysis_preprocessing(profile: SASProfile) -> dict[str, Any]:
    upstream = "unverified"
    empty_cell = "unknown"
    solvent_background = "unknown"
    calibration = "unknown"
    matsas_processing = "not recorded"
    acquisition = profile.acquisition_metadata if isinstance(profile.acquisition_metadata, dict) else {}
    upstream = str(acquisition.get("reduction_provenance", upstream))
    empty_cell = str(acquisition.get("empty_cell_subtraction", empty_cell))
    solvent_background = str(acquisition.get("solvent_background_subtraction", solvent_background))
    calibration = str(acquisition.get("absolute_calibration", calibration))
    if profile.analysis is not None:
        result = profile.analysis.results
        upstream = str(result.get("upstream_reduction_provenance", upstream))
        empty_cell = str(result.get("upstream_empty_cell_subtraction", empty_cell))
        solvent_background = str(result.get("upstream_solvent_background_subtraction", solvent_background))
        calibration = str(result.get("upstream_absolute_calibration", calibration))
        matsas_processing = str(result.get("matsas_preprocessing", matsas_processing))
    elif profile.model_analysis is not None:
        settings = profile.model_analysis.settings
        prep = settings.get("preprocessing", {}) if isinstance(settings, dict) else {}
        if isinstance(prep, dict):
            matsas_processing = ", ".join(
                f"{key}={value}" for key, value in sorted(prep.items())
            ) or matsas_processing
        result = profile.model_analysis.results
        upstream = str(result.get("upstream_reduction_provenance", upstream))
    return {
        "upstream_reduction_provenance": upstream,
        "upstream_empty_cell_or_capillary_subtraction": empty_cell,
        "upstream_solvent_or_background_subtraction": solvent_background,
        "upstream_absolute_calibration": calibration,
        "matsas_preprocessing": matsas_processing,
    }


def sas_report_metadata(profile: SASProfile, analysis_identity: str) -> dict[str, Any]:
    metadata: dict[str, Any] = {
        "report_schema_version": REPORT_SCHEMA_VERSION,
        "report_title": REPORT_TITLE,
        "scattering_technique": profile.technique.value,
        "radiation": _radiation(profile),
        "source_profile": profile.name,
        "source_path": str(profile.source_path) if profile.source_path else None,
        "intensity_scale_status": profile.intensity_scale.value,
        "q_units": "A^-1",
        "intensity_units": _intensity_units(profile),
        "contrast_definition": _contrast_definition(profile),
        "sld_units": "10^-6 A^-2",
        "wavelength_A": profile.wavelength_a,
        "absolute_scale_status": (
            "verified"
            if profile.intensity_scale is IntensityScale.ABSOLUTE
            else "not verified"
        ),
        "analysis_identity": str(analysis_identity),
        "preprocessing_provenance": _analysis_preprocessing(profile),
        "uncertainty_provenance": "Reported uncertainties and intervals are retained with their analysis outputs and diagnostics.",
        "software": {"name": "MATSAS", "version": SOFTWARE_RELEASE},
    }
    if profile.technique is ScatteringTechnique.SAXS:
        metadata["xray_energy_keV"] = profile.xray_energy_kev
        metadata["support_scope"] = "Conventional SAXS away from absorption edges; anomalous SAXS is not claimed as a production analysis mode."
    else:
        metadata["support_scope"] = "Conventional SANS."
    return metadata


def report_header_lines(profile: SASProfile, analysis_identity: str) -> list[str]:
    meta = sas_report_metadata(profile, analysis_identity)
    lines = [
        REPORT_TITLE,
        "=" * len(REPORT_TITLE),
        "",
        f"Scattering technique: {meta['scattering_technique']}",
        f"Radiation: {meta['radiation']}",
        f"Source profile: {meta['source_profile']}",
        f"Intensity scale: {meta['intensity_scale_status']}",
        f"Q units: {meta['q_units']}",
        f"Intensity units: {meta['intensity_units']}",
        f"Contrast definition: {meta['contrast_definition']}",
        f"SLD units: {meta['sld_units']}",
        f"Wavelength (A): {meta['wavelength_A']}",
    ]
    if profile.technique is ScatteringTechnique.SAXS:
        lines.append(f"X-ray energy (keV): {meta['xray_energy_keV']}")
    lines.extend([
        f"Absolute scale: {meta['absolute_scale_status']}",
        f"Analysis: {meta['analysis_identity']}",
        "",
    ])
    return lines


def intensity_csv_suffix(profile: SASProfile) -> str:
    if profile.intensity_scale is IntensityScale.ABSOLUTE:
        return "cm-1"
    if profile.intensity_scale is IntensityScale.RELATIVE:
        return "relative"
    return "unverified"
