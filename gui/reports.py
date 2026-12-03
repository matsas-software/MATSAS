from __future__ import annotations

import csv
import json
import math
import re
from pathlib import Path
from typing import Any

from .models import FitResult, SASProfile
from .report_schema import REPORT_TITLE, canonical_summary_key, intensity_csv_suffix, sas_report_metadata
from .sas import IntensityScale


def safe_stem(name: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", name.strip())
    return cleaned.strip("._") or "sas_profile"


def _format_value(value: Any) -> str:
    if isinstance(value, float):
        if math.isnan(value):
            return "nan"
        return f"{value:.12g}"
    if isinstance(value, (list, tuple)):
        return "; ".join(_format_value(v) for v in value)
    return str(value)


def _fit_items(prefix: str, fit: FitResult) -> list[tuple[str, Any]]:
    items: list[tuple[str, Any]] = [
        (f"{prefix}_fit_success", fit.success),
        (f"{prefix}_fit_message", fit.message),
        (f"{prefix}_qmin_A-1", fit.qmin),
        (f"{prefix}_qmax_A-1", fit.qmax),
        (f"{prefix}_n_points", fit.n_points),
    ]
    for key, value in fit.values.items():
        items.append((f"{prefix}_{key}", value))
    for key, value in fit.statistics.items():
        items.append((f"{prefix}_stat_{key}", value))
    if fit.covariance:
        for row_index, row in enumerate(fit.covariance):
            for column_index, value in enumerate(row):
                items.append((f"{prefix}_covariance_{row_index}_{column_index}", value))
    return items


def summary_items(profile: SASProfile) -> list[tuple[str, Any]]:
    if profile.analysis is None:
        raise ValueError("Profile has not been analyzed.")
    analysis = profile.analysis
    meta = sas_report_metadata(profile, "scattering invariant")
    items: list[tuple[str, Any]] = [
        ("report_schema_version", meta["report_schema_version"]),
        ("report_title", meta["report_title"]),
        ("profile_name", profile.name),
        ("radiation", meta["radiation"]),
        ("q_units", meta["q_units"]),
        ("intensity_units", meta["intensity_units"]),
        ("contrast_definition", meta["contrast_definition"]),
        ("sld_units", meta["sld_units"]),
        ("absolute_scale_status", meta["absolute_scale_status"]),
        ("analysis_identity", meta["analysis_identity"]),
        ("preprocessing_provenance", json.dumps(meta["preprocessing_provenance"], sort_keys=True)),
        ("scattering_technique", profile.technique.value),
        ("intensity_scale", profile.intensity_scale.value),
        ("wavelength_A", profile.wavelength_a),
        ("source_provenance", profile.source_provenance),
        ("reduction_state", profile.reduction_state),
        ("sample_thickness_mm", profile.sample_metadata.get("thickness_mm") if isinstance(profile.sample_metadata, dict) else None),
        ("transmission", profile.acquisition_metadata.get("transmission") if isinstance(profile.acquisition_metadata, dict) else None),
        ("empty_cell_subtraction", profile.acquisition_metadata.get("empty_cell_subtraction", "unknown") if isinstance(profile.acquisition_metadata, dict) else "unknown"),
        ("solvent_background_subtraction", profile.acquisition_metadata.get("solvent_background_subtraction", "unknown") if isinstance(profile.acquisition_metadata, dict) else "unknown"),
        ("absolute_calibration", profile.acquisition_metadata.get("absolute_calibration", "unknown") if isinstance(profile.acquisition_metadata, dict) else "unknown"),
        ("reduction_provenance", profile.acquisition_metadata.get("reduction_provenance", "unverified") if isinstance(profile.acquisition_metadata, dict) else "unverified"),
        (
            "source_path",
            str(profile.source_path) if profile.source_path else "pasted data",
        ),
        ("pressure_MPa", profile.pressure_mpa),
        ("temperature_C", profile.temperature_c),
        ("SLD_component1_1e-6_A-2", profile.sld1_1e6_a2),
        ("SLD_component2_1e-6_A-2", profile.sld2_1e6_a2),
        ("SLD_component3_1e-6_A-2", profile.sld3_1e6_a2),
        ("background_cm-1", analysis.background),
        ("background_uncertainty_cm-1", analysis.background_uncertainty),
        ("invariant_Guinier_A-4", analysis.q_guinier),
        ("invariant_Guinier_uncertainty_A-4", analysis.q_guinier_uncertainty),
        ("invariant_measured_A-4", analysis.q_measured),
        ("invariant_measured_uncertainty_A-4", analysis.q_measured_uncertainty),
        ("invariant_Porod_A-4", analysis.q_porod),
        ("invariant_Porod_uncertainty_A-4", analysis.q_porod_uncertainty),
        ("invariant_total_A-4", analysis.q_total),
        ("invariant_total_uncertainty_A-4", analysis.q_total_uncertainty),
    ]
    if profile.technique.value == "SAXS":
        items.append(("xray_energy_keV", profile.xray_energy_kev))
    if profile.intensity_scale is not IntensityScale.ABSOLUTE:
        items.append((
            "absolute_scale_notice",
            "Absolute physical quantities requiring calibrated intensity are unavailable for this profile.",
        ))
    items.extend(sorted(analysis.results.items(), key=lambda pair: pair[0]))
    items.extend(_fit_items("guinier", analysis.guinier_fit))
    items.extend(_fit_items("fractal", analysis.fractal_fit))
    items.extend(_fit_items("porod", analysis.porod_fit))
    for index, warning in enumerate(analysis.warnings, start=1):
        items.append((f"warning_{index}", warning))
    return items



def migrate_summary_record(record: dict[str, Any]) -> dict[str, Any]:
    return {canonical_summary_key(key): value for key, value in record.items()}

def write_profile_reports(
    profile: SASProfile, output_directory: str | Path
) -> tuple[Path, Path]:
    if profile.analysis is None:
        raise ValueError("Profile has not been analyzed.")
    output_dir = Path(output_directory)
    output_dir.mkdir(parents=True, exist_ok=True)
    stem = safe_stem(profile.name)
    txt_path = output_dir / f"{stem}_analysis.txt"
    csv_path = output_dir / f"{stem}_analysis.csv"
    items = summary_items(profile)
    analysis = profile.analysis
    background_corrected = (
        analysis.background_corrected_intensity
        if analysis.background_corrected_intensity is not None
        else analysis.corrected_intensity
    )
    analysed_uncertainty = (
        analysis.analysed_uncertainty
        if analysis.analysed_uncertainty is not None
        else profile.d_intensity
    )

    intensity_suffix = intensity_csv_suffix(profile)
    data_header = [
        "Q_A-1",
        f"I_measured_{intensity_suffix}",
        f"dI_measured_{intensity_suffix}",
        "dQ_A-1",
        f"I_background_corrected_{intensity_suffix}",
        f"I_analysed_{intensity_suffix}",
        f"dI_analysed_{intensity_suffix}",
    ]

    with txt_path.open("w", encoding="utf-8") as handle:
        handle.write(REPORT_TITLE + "\n")
        handle.write("=" * len(REPORT_TITLE) + "\n\n")
        for key, value in items:
            handle.write(f"{key}: {_format_value(value)}\n")
        handle.write("\nData columns\n")
        handle.write(", ".join(data_header) + "\n")
        for row in zip(
            profile.q,
            profile.intensity,
            profile.d_intensity,
            profile.d_q,
            background_corrected,
            analysis.corrected_intensity,
            analysed_uncertainty,
            strict=True,
        ):
            handle.write(", ".join(f"{float(value):.12g}" for value in row) + "\n")

    # The profile CSV contains a compact summary section followed by a separate
    # numerical data table.  The numerical header is written immediately above
    # the first data row rather than being separated from it by summary records.
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["summary_key", "summary_value"])
        for key, value in items:
            writer.writerow([key, _format_value(value)])
        writer.writerow([])
        writer.writerow(data_header)
        for row in zip(
            profile.q,
            profile.intensity,
            profile.d_intensity,
            profile.d_q,
            background_corrected,
            analysis.corrected_intensity,
            analysed_uncertainty,
            strict=True,
        ):
            writer.writerow([_format_value(float(value)) for value in row])
    return txt_path, csv_path


def write_batch_summary(
    profiles: list[SASProfile], output_directory: str | Path, filename: str
) -> Path:
    analyzed = [profile for profile in profiles if profile.analysis is not None]
    if not analyzed:
        raise ValueError("No analyzed profiles are available.")
    output_dir = Path(output_directory)
    output_dir.mkdir(parents=True, exist_ok=True)
    path = output_dir / filename

    keys: list[str] = []
    rows: list[dict[str, str]] = []
    for profile in analyzed:
        row = {key: _format_value(value) for key, value in summary_items(profile)}
        rows.append(row)
        for key in row:
            if key not in keys:
                keys.append(key)

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)
    return path
